// Part D: a small stand-in odometry (ours) to run the authors' update step on the paper's public tunnel bag.
// The paper uses CompSLAM/LOAM with a GTSAM smoother, which is not public. Here: prior from gyro and radar velocity,
// planar scan-to-map ICP, update of Algorithm 1.
// usage: tunnel_odometry <folder of read_tunnel.py> <mode> <output csv>
//   mode: drpm | drpm_exchanged | plain | prior | zhang:<lambda_min>
// optional: DRPM_MAP=thin, DRPM_SNR=<s>, DRPM_SIGMA_I=<m> in the environment (defaults: loam, 10, 0.015)
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <unordered_map>

#include "common.h"

using Clock = std::chrono::steady_clock;
using Table = std::vector<std::vector<double>>;

static Table ReadCsv(const std::string& name) {
  std::ifstream f(name);
  Table t;
  std::string line;
  while (std::getline(f, line)) {
    std::vector<double> v;
    size_t a = 0;
    while (a <= line.size()) {
      const size_t b = std::min(line.find(',', a), line.size());
      v.push_back(std::stod(line.substr(a, b - a)));
      a = b + 1;
    }
    t.push_back(v);
  }
  return t;
}

static double Env(const char* name, double fallback) {
  const char* v = std::getenv(name);
  return v ? std::stod(v) : fallback;
}

static M3 Exp(const V3& w) {
  const double a = w.norm();
  return a < 1e-12 ? M3::Identity() : M3(Eigen::AngleAxisd(a, w / a).toRotationMatrix());
}

// Integrated gyro and radar velocity: pose of the body with respect to the first sample.
struct Prior {
  std::vector<double> t;
  std::vector<M3> R;
  Points p;
  Prior(const Table& imu, const Table& radar) {
    V3 bias = V3::Zero();
    int n = 0;
    for (const auto& m : imu)
      if (m[0] - imu[0][0] < 5) bias += V3(m[1], m[2], m[3]), n++;
    bias /= n;
    M3 r = M3::Identity();
    V3 x = V3::Zero();
    size_t k = 0;
    for (size_t i = 0; i < imu.size(); i++) {
      if (i) {
        const double dt = imu[i][0] - imu[i - 1][0], tm = imu[i][0];
        while (k + 2 < radar.size() && radar[k + 1][0] < tm) k++;
        const double s = std::min(1., std::max(0., (tm - radar[k][0]) / (radar[k + 1][0] - radar[k][0])));
        const V3 v0(radar[k][1], radar[k][2], radar[k][3]), v1(radar[k + 1][1], radar[k + 1][2], radar[k + 1][3]);
        const V3 w = V3(imu[i][1], imu[i][2], imu[i][3]) - bias;
        x += dt * (r * ((1 - s) * v0 + s * v1 - w.cross(V3(0.07771, 0.02141, -0.03631))));
        r = r * Exp(w * dt);
      }
      t.push_back(imu[i][0]);
      R.push_back(r);
      p.push_back(x);
    }
  }
  void At(double tm, M3& r, V3& x) const {
    const size_t i = std::min<size_t>(t.size() - 2, std::max<long>(0, std::upper_bound(t.begin(), t.end(), tm) - t.begin() - 1));
    const double s = std::min(1., std::max(0., (tm - t[i]) / (t[i + 1] - t[i])));
    const Eigen::AngleAxisd d(R[i].transpose() * R[i + 1]);
    r = R[i] * Eigen::AngleAxisd(s * d.angle(), d.axis()).toRotationMatrix();
    x = (1 - s) * p[i] + s * p[i + 1];
  }
};

// Map of planar points. Two variants:
//  loam: running centroid of every 0.4 m voxel, as LOAM's PCL VoxelGrid with its surface leaf size
//  thin: raw points that are at least 0.25 m apart
struct Map {
  static constexpr double kLeaf = 0.4, kMinDist = 0.25;
  const bool loam;
  std::unordered_map<int64_t, Points> cells;  // 1.2 m cells of three voxels
  std::unordered_map<int64_t, std::pair<int, int>> voxels;  // index in the cell, number of points
  explicit Map(bool l) : loam(l) {}
  static int64_t Key(const Eigen::Vector3i& c) {
    return ((c.x() + 1048576LL) << 42) | ((c.y() + 1048576LL) << 21) | (c.z() + 1048576LL);
  }
  static Eigen::Vector3i Cell(const V3& p, double size) { return (p / size).array().floor().cast<int>(); }
  void Add(const V3& p) {
    const Eigen::Vector3i v = Cell(p, kLeaf);
    Points& cell = cells[Key((v.cast<double>() / 3).array().floor().cast<int>())];
    if (loam) {
      const auto it = voxels.find(Key(v));
      if (it == voxels.end()) {
        voxels[Key(v)] = {int(cell.size()), 1};
        cell.push_back(p);
      } else {
        V3& c = cell[it->second.first];
        c += (p - c) / ++it->second.second;
      }
      return;
    }
    for (const V3& q : cell)
      if ((p - q).squaredNorm() < kMinDist * kMinDist) return;
    cell.push_back(p);
  }
  // five nearest points within 1 m, as in LOAM
  bool Nearest(const V3& p, Eigen::Matrix<double, 3, 5>& out) const {
    std::array<std::pair<double, const V3*>, 5> best;
    best.fill({1.0, nullptr});
    const Eigen::Vector3i c = (Cell(p, kLeaf).cast<double>() / 3).array().floor().cast<int>();
    for (int k = 0; k < 27; k++) {
      const auto it = cells.find(Key(c + Eigen::Vector3i(k % 3 - 1, k / 3 % 3 - 1, k / 9 - 1)));
      if (it == cells.end()) continue;
      for (const V3& q : it->second) {
        const double d = (p - q).squaredNorm();
        if (d >= best[4].first) continue;
        int i = 4;
        for (; i > 0 && best[i - 1].first > d; i--) best[i] = best[i - 1];
        best[i] = {d, &q};
      }
    }
    if (!best[4].second) return false;
    for (int i = 0; i < 5; i++) out.col(i) = *best[i].second;
    return true;
  }
};

// One point per voxel of the scan: the centroid (loam) or the first point (thin).
static Points Downsample(const Points& in, bool loam) {
  std::unordered_map<int64_t, std::pair<int, int>> seen;
  Points out;
  for (const V3& q : in) {
    auto& s = seen[Map::Key(Map::Cell(q, loam ? Map::kLeaf : 0.5))];
    if (!s.second) {
      s = {int(out.size()), 1};
      out.push_back(q);
    } else if (loam) {
      V3& c = out[s.first];
      c += (q - c) / ++s.second;
    }
  }
  return out;
}

int main(int argc, char** argv) {
  if (argc < 4) return 2;
  const std::string dir = argv[1], mode = argv[2];
  const double lambda_min = mode.rfind("zhang:", 0) == 0 ? std::stod(mode.substr(6)) : -1;
  const bool drpm = mode.rfind("drpm", 0) == 0, exchange = mode == "drpm_exchanged";
  const double sigma_p = 0.015, sigma_i = Env("DRPM_SIGMA_I", 0.015), sigma_n_max = 0.10, snr = Env("DRPM_SNR", 10);  // paper, Exp. 3 and 4
  const char* map_kind = std::getenv("DRPM_MAP");
  const bool loam = !map_kind || std::string(map_kind) != "thin";
  const Prior prior(ReadCsv(dir + "/imu.csv"), ReadCsv(dir + "/radar.csv"));
  std::ifstream f(dir + "/scans.bin", std::ios::binary);
  std::ofstream out(argv[3]);
  out.precision(10);
  out << "t,x,y,z,qx,qy,qz,qw,iterations,points,ms_total,ms_detection";
  for (const char* n : {"l", "p", "mu"})
    for (int i = 0; i < 6; i++) out << "," << n << i;
  for (int i = 0; i < 6; i++) out << ",ut" << i << "x,ut" << i << "y,ut" << i << "z";  // world frame, translational part
  out << "\n";

  Map map(loam);
  M3 R = M3::Identity(), Rp0;
  V3 x = V3::Zero(), xp0;
  double t0;
  uint32_t count;
  int scan = 0;
  std::vector<float> buf;
  std::vector<double> ms_all, ms_det;
  while (f.read(reinterpret_cast<char*>(&t0), 8) && f.read(reinterpret_cast<char*>(&count), 4)) {
    buf.resize(4 * count);
    f.read(reinterpret_cast<char*>(buf.data()), 4 * sizeof(float) * count);
    const auto start = Clock::now();
    // motion compensation to the end of the scan with the prior
    const double t1 = t0 + 0.1;
    M3 Re, Rc;
    V3 xe, xc;
    prior.At(t1, Re, xe);
    std::array<std::pair<M3, V3>, 101> pose;
    for (int i = 0; i <= 100; i++) {
      prior.At(t0 + 0.001 * i, Rc, xc);
      pose[i] = {Re.transpose() * Rc, Re.transpose() * (xc - xe)};
    }
    Points raw;
    raw.reserve(count);
    for (uint32_t i = 0; i < count; i++) {
      const auto& T = pose[std::min(100, std::max(0, int(buf[4 * i + 3] * 1000 + 0.5)))];
      raw.push_back(T.first * V3(buf[4 * i], buf[4 * i + 1], buf[4 * i + 2]) + T.second);
    }
    const Points pts = Downsample(raw, loam);
    if (scan) {
      x = x + R * Rp0.transpose() * (xe - xp0);
      R = R * Rp0.transpose() * Re;
    }
    Rp0 = Re;
    xp0 = xe;

    Drpm d;
    d.lambda.setZero(), d.prob.setZero(), d.mu.setZero(), d.U.setIdentity();
    int it = 0;
    size_t used = 0;
    double detection = 0;
    if (scan && mode != "prior") {
      for (it = 1; it <= 10; it++) {
        Points p, n;
        std::vector<double> w2, res;
        Covs cov;
        for (const V3& q : pts) {
          Eigen::Matrix<double, 3, 5> Q;
          const V3 pw = R * q + x;
          if (!map.Nearest(pw, Q)) continue;
          const auto e = degeneracy::EstimateNormal<5, double>(Q, sigma_i, false);
          const V3 nw = std::get<0>(e);
          const double dist = std::get<2>(e);
          if (std::get<1>(e) > sigma_n_max * sigma_n_max) continue;
          if (((nw.transpose() * Q).array() - dist).abs().maxCoeff() > 0.2) continue;  // LOAM plane test
          const double r = nw.dot(pw) - dist;
          const double s = 1 - 0.9 * std::abs(r) / std::sqrt(q.norm());  // LOAM weight
          if (s <= 0.1) continue;
          p.push_back(q);  // everything in the local frame, as the paper does
          n.push_back(R.transpose() * nw);
          M3 C = R.transpose() * std::get<3>(e) * R;
          if (exchange) {
            const M3 S = degeneracy::VectorToSkew<double>(n.back());
            C = (S * C * S.transpose()).eval();
          }
          cov.push_back(C);
          w2.push_back(s * s);
          res.push_back(r);
        }
        used = p.size();
        if (used < 50) break;
        const M6 H = Hessian(p, n, w2);
        V6 rhs = V6::Zero();
        for (size_t i = 0; i < used; i++) rhs -= std::sqrt(w2[i]) * RowVector(p[i], n[i], std::sqrt(w2[i])) * res[i];
        const auto a = Clock::now();
        d = RunDrpm(H, p, n, w2, cov, sigma_p, snr);
        detection += std::chrono::duration<double, std::milli>(Clock::now() - a).count();
        V6 prob = V6::Ones();
        if (drpm) prob = d.prob;
        if (lambda_min >= 0) prob = (d.lambda.array() > lambda_min).cast<double>();
        const V6 dx = degeneracy::SolveWithSnrProbabilities<double>(d.U, d.lambda, rhs, prob);
        x += R * dx.tail<3>();
        R = R * Exp(dx.head<3>());
        R = Eigen::Quaterniond(R).normalized().toRotationMatrix();
        if (dx.head<3>().norm() < 1e-4 && dx.tail<3>().norm() < 1e-3) break;
      }
    }
    if (mode != "prior")
      for (const V3& q : pts) map.Add(R * q + x);
    const double ms = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
    ms_all.push_back(ms);
    ms_det.push_back(detection);
    const Eigen::Quaterniond q(R);
    out << t1 << "," << x.x() << "," << x.y() << "," << x.z() << "," << q.x() << "," << q.y() << "," << q.z() << "," << q.w()
        << "," << it << "," << used << "," << ms << "," << detection;
    for (int i = 0; i < 6; i++) out << "," << d.lambda[i];
    for (int i = 0; i < 6; i++) out << "," << d.prob[i];
    for (int i = 0; i < 6; i++) out << "," << d.mu[i];
    for (int i = 0; i < 6; i++) {
      const V3 u = R * d.U.col(i).tail<3>();
      out << "," << u.x() << "," << u.y() << "," << u.z();
    }
    out << "\n";
    scan++;
  }
  double sum = 0, det = 0;
  for (double v : ms_all) sum += v;
  for (double v : ms_det) det += v;
  std::nth_element(ms_all.begin(), ms_all.begin() + ms_all.size() / 2, ms_all.end());
  std::printf("[D] %-15s %d scans, start-end %.2f m, median %.1f ms per scan, detection %.1f %% of the time\n", mode.c_str(),
              scan, x.norm(), ms_all[ms_all.size() / 2], 100 * det / sum);
  return 0;
}
