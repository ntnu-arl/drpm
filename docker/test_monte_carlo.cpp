// Parts B and C: an independent Monte Carlo check of the noise model (ours, not an experiment of the paper).
// Usage: test_monte_carlo <output folder>. Raw per-trial values are written as CSV.
#include "common.h"

using Rng = std::mt19937_64;

struct Scene {
  std::string name;
  int nulls;
  Points p, n;
};

static double U(Rng& g, double a, double b) { return std::uniform_real_distribution<double>(a, b)(g); }
static V3 G(Rng& g) {
  static thread_local std::normal_distribution<double> d;
  const double x = d(g), y = d(g), z = d(g);
  return V3(x, y, z);
}

// The sensor is at the origin, off the centre of the scene.
static Scene MakeScene(const std::string& name, int N, double scale, Rng& g, int end_wall = 0) {
  Scene s;
  s.name = name;
  s.nulls = name == "room" ? 0 : name == "ground" ? 3 : 1;
  if (end_wall > 0) s.nulls = 0;
  const auto add = [&](const V3& p, const V3& n) {
    s.p.push_back(scale * p);
    s.n.push_back(n);
  };
  for (int i = 0; i < N; i++) {
    const double x = U(g, -8, 8), y = U(g, -3, 4), z = U(g, -1, 3);
    if (name == "room") {
      const int f = i % 6;
      if (f == 0) add(V3(8, y, z), V3(-1, 0, 0));
      if (f == 1) add(V3(-7, y, z), V3(1, 0, 0));
      if (f == 2) add(V3(x, 4, z), V3(0, -1, 0));
      if (f == 3) add(V3(x, -3, z), V3(0, 1, 0));
      if (f == 4) add(V3(x, y, 3), V3(0, 0, -1));
      if (f == 5) add(V3(x, y, -1), V3(0, 0, 1));
    } else if (name == "tunnel") {
      if (i < end_wall) {
        add(V3(8, y, z), V3(-1, 0, 0));
        continue;
      }
      const int f = i % 4;
      if (f == 0) add(V3(x, 4, z), V3(0, -1, 0));
      if (f == 1) add(V3(x, -3, z), V3(0, 1, 0));
      if (f == 2) add(V3(x, y, 3), V3(0, 0, -1));
      if (f == 3) add(V3(x, y, -1), V3(0, 0, 1));
    } else if (name == "ground") {
      add(V3(x, U(g, -8, 8), -1), V3(0, 0, 1));
    } else {  // cylinder: radius 8 m, axis at (2,-1), with floor
      const double a = U(g, -M_PI, M_PI);
      if (i % 4 != 3) {
        add(V3(2 + 8 * std::cos(a), -1 + 8 * std::sin(a), U(g, -5, 5)), V3(-std::cos(a), -std::sin(a), 0));
      } else {
        const double r = 8 * std::sqrt(U(g, 0, 1));
        add(V3(2 + r * std::cos(a), -1 + r * std::sin(a), -5), V3(0, 0, 1));
      }
    }
  }
  return s;
}

// Noise models (7) and (8).
static void Perturb(const Scene& s, double sp, double sn, Rng& g, Points& p, Points& n) {
  p.resize(s.p.size());
  n.resize(s.p.size());
  for (size_t i = 0; i < s.p.size(); i++) {
    p[i] = s.p[i] + sp * G(g);
    const V3 eta = sn * G(g);
    n[i] = s.n[i] + s.n[i].cross(eta);
  }
}

static double Phi(double x) { return 0.5 * std::erfc(-x / std::sqrt(2.0)); }

static int failures = 0;
static void Verdict(const char* id, bool ok, const std::string& text) {
  std::printf("[%s] %s: %s\n", id, ok ? "PASS" : "FAIL", text.c_str());
  std::fflush(stdout);
  failures += !ok;
}
static std::string Fmt(const char* f, double a, double b = 0, double c = 0, double d = 0) {
  char buf[400];
  std::snprintf(buf, sizeof buf, f, a, b, c, d);
  return buf;
}

int main(int argc, char** argv) {
  const std::string out = argc > 1 ? argv[1] : ".";
  const std::vector<std::string> names{"room", "tunnel", "ground", "cylinder"};
  const double sp = 0.01, sn = 0.05, s10 = 10;
  const int N = 1000;
  const std::vector<double> ones(N, 1.0);
  const Covs cov(N, M3::Identity() * sn * sn);
  Points p, n;

  // B1-B3
  {
    std::ofstream raw(out + "/b1_trials.csv");
    raw << "scene,trial,xi0,xi1,xi2,xi3,xi4,xi5\n";
    int bad1 = 0, bad2 = 0, bad3 = 0;
    double w1 = 0, w2 = 0, w3 = 0;
    for (size_t c = 0; c < names.size(); c++) {
      Rng g(100 + c);
      const Scene s = MakeScene(names[c], N, 1, g);
      const M6 H = Hessian(s.p, s.n, ones);
      const Drpm t = RunDrpm(H, s.p, s.n, ones, cov, sp, s10);
      const int T = 20000;
      std::vector<std::vector<double>> xi(6);
      V6 plug_mu = V6::Zero(), plug_var = V6::Zero();
      for (int k = 0; k < T; k++) {
        Perturb(s, sp, sn, g, p, n);
        const V6 x = (t.U.transpose() * (Hessian(p, n, ones) - H) * t.U).diagonal();
        raw << names[c] << "," << k;
        for (int j = 0; j < 6; j++) {
          xi[j].push_back(x[j]);
          raw << "," << x[j];
        }
        raw << "\n";
        if (k < 500) {  // what the header estimates from noisy inputs
          M6 m;
          V6 v;
          std::tie(m, v) = degeneracy::ComputeNoiseEstimate<double, double>(p, n, ones, cov, t.U, sp);
          plug_mu += (t.U.transpose() * m * t.U).diagonal() / 500;
          plug_var += v / 500;
        }
      }
      for (int j = 0; j < 6; j++) {
        double m = 0, v = 0, ks = 0;
        for (double x : xi[j]) m += x / T;
        for (double x : xi[j]) v += (x - m) * (x - m) / (T - 1);
        std::sort(xi[j].begin(), xi[j].end());
        for (int k = 0; k < T; k++) {
          const double f = Phi((xi[j][k] - t.mu[j]) / std::sqrt(t.var[j]));
          ks = std::max(ks, std::max(std::abs((k + 1.0) / T - f), std::abs(double(k) / T - f)));
        }
        const double e1 = std::abs(m / t.mu[j] - 1), e2 = std::abs(v / t.var[j] - 1);
        const double z = std::abs(m - t.mu[j]) / std::sqrt(v / T);
        bad1 += e1 > 0.02 && z > 4;
        bad2 += e2 > 0.05;
        bad3 += ks > 0.05;
        if (z > 4) w1 = std::max(w1, e1);
        w2 = std::max(w2, e2);
        w3 = std::max(w3, ks);
        std::printf("[B1-3] %-8s k=%d lambda %11.4f  mean MC %.5g header %.5g (%.1f se)  var MC %.5g header %.5g  KS %.3f"
                    "  | from noisy inputs: mean x%.3f var x%.3f\n", names[c].c_str(), j, t.lambda[j], m, t.mu[j], z, v,
                    t.var[j], ks, plug_mu[j] / t.mu[j], plug_var[j] / t.var[j]);
      }
    }
    Verdict("B1", !bad1, Fmt("noise mean, %.0f of 24 outside; largest significant error %.3f", bad1, w1));
    Verdict("B2", !bad2, Fmt("noise variance, %.0f of 24 outside; largest error %.3f (limit 0.05)", bad2, w2));
    Verdict("B3", !bad3, Fmt("Gaussian fit, %.0f of 24 outside; largest cdf difference %.3f (limit 0.05)", bad3, w3));
  }

  // B4 and B6
  {
    std::ofstream raw(out + "/b4_trials.csv");
    raw << "end_wall,trial,ratio,xi,a,p_s10\n";
    std::vector<double> r, f, pm;
    bool monotone = true;
    for (int k = 0; k <= 75; k += 3) {
      Rng g(200);
      const Scene s = MakeScene("tunnel", N, 1, g, k);
      const M6 H = Hessian(s.p, s.n, ones);
      // direction under test: tunnel axis
      V6 u = V6::Zero();
      u[3] = 1;
      M6 Ux = M6::Identity();
      M6 m0;
      V6 v0;
      std::tie(m0, v0) = degeneracy::ComputeNoiseEstimate<double, double>(s.p, s.n, ones, cov, Ux, sp);
      const double a = u.dot(H * u), ratio = a / (s10 * m0(3, 3));
      double freq = 0, mean_p = 0;
      const int T = 1000;
      for (int t = 0; t < T; t++) {
        Perturb(s, sp, sn, g, p, n);
        const M6 Hn = Hessian(p, n, ones);
        const double xi = u.dot(Hn * u) - a;
        M6 m;
        V6 v;
        std::tie(m, v) = degeneracy::ComputeNoiseEstimate<double, double>(p, n, ones, cov, Ux, sp);
        double last = 2, p10 = 0;
        for (double ss : {1., 3., 10., 30., 100.}) {
          const V6 q = degeneracy::ComputeSignalToNoiseProbabilities<double>(Hn, m, v, Ux, ss);
          monotone = monotone && q[3] <= last + 1e-15;
          last = q[3];
          if (ss == s10) p10 = q[3];
        }
        freq += (a >= s10 * xi) / double(T);
        mean_p += p10 / T;
        raw << k << "," << t << "," << ratio << "," << xi << "," << a << "," << p10 << "\n";
      }
      r.push_back(ratio);
      f.push_back(freq);
      pm.push_back(mean_p);
      std::printf("[B4] end-wall points %2d  a/(s mu) %.3f  MC P(a>=s xi) %.3f  mean p %.3f\n", k, ratio, freq, mean_p);
    }
    const auto cross = [&](const std::vector<double>& y) {
      for (size_t i = 1; i < y.size(); i++)
        if (y[i - 1] < 0.5 && y[i] >= 0.5) return r[i - 1] + (r[i] - r[i - 1]) * (0.5 - y[i - 1]) / (y[i] - y[i - 1]);
      return -1.0;
    };
    double d = 0;
    for (size_t i = 0; i < r.size(); i++) d = std::max(d, std::abs(f[i] - pm[i]));
    const double cf = cross(f), cp = cross(pm);
    Verdict("B4", cf > 0 && cp > 0 && std::abs(cp / cf - 1) <= 0.1,
            Fmt("p=0.5 at a/(s mu) = %.3f, MC frequency 0.5 at %.3f; largest |p-f| %.3f", cp, cf, d));
    Verdict("B6", monotone, "p never increases with s in 26000 trials, s = 1,3,10,30,100");
  }

  // B5
  {
    double null_max = 0, good_min = 1e300;
    for (size_t c = 0; c < 4; c++) {
      Rng g(300 + c);
      const Scene s = MakeScene(names[c], N, 1, g);
      for (int t = 0; t < 100; t++) {
        Perturb(s, sp, sn, g, p, n);
        const V6 l = Eig6(Hessian(p, n, ones)).eigenvalues();
        if (s.nulls) null_max = std::max(null_max, l[s.nulls - 1]);
        good_min = std::min(good_min, l[s.nulls]);
      }
    }
    const double lmin = std::sqrt(null_max * good_min);
    std::printf("[B5] fixed threshold tuned at the reference configuration: lambda_min %.3f (null <= %.3f, others >= %.3f)\n",
                lmin, null_max, good_min);
    std::ofstream raw(out + "/b5_trials.csv");
    raw << "scene,N,scale,w,trial,true_nulls,drpm,fixed,l0,l1,l2,l3,l4,l5,p0,p1,p2,p3,p4,p5\n";
    long trials = 0, miss = 0, fa = 0, zmiss = 0, zfa = 0;
    unsigned seed = 1000;
    for (const auto& name : names)
      for (int M : {100, 300, 1000, 3000})
        for (double scale : {0.5, 1., 3.})
          for (double w : {0.1, 1., 10.}) {
            Rng g(seed++);
            const std::vector<double> w2(M, w * w);
            const Covs cv(M, M3::Identity() * sn * sn);
            int cm = 0, cf = 0, zm = 0, zf = 0;
            for (int t = 0; t < 200; t++) {
              const Scene s = MakeScene(name, M, scale, g);
              Perturb(s, sp, sn, g, p, n);
              const Drpm d = RunDrpm(Hessian(p, n, w2), p, n, w2, cv, sp, s10);
              const int a = (d.prob.array() < 0.5).count(), b = (d.lambda.array() < lmin).count();
              cm += a < s.nulls;
              cf += a > s.nulls;
              zm += b < s.nulls;
              zf += b > s.nulls;
              raw << name << "," << M << "," << scale << "," << w << "," << t << "," << s.nulls << "," << a << "," << b;
              for (int j = 0; j < 6; j++) raw << "," << d.lambda[j];
              for (int j = 0; j < 6; j++) raw << "," << d.prob[j];
              raw << "\n";
            }
            trials += 200;
            miss += cm, fa += cf, zmiss += zm, zfa += zf;
            if (cm + cf)
              std::printf("[B5] DRPM errors: %-8s N %4d scale %.1f w %4.1f: missed %d, false alarms %d of 200\n",
                          name.c_str(), M, scale, w, cm, cf);
          }
    const double T = trials, e = (miss + fa) / T, z = (zmiss + zfa) / T;
    Verdict("B5", miss / T <= 0.01 && fa / T <= 0.01,
            Fmt("DRPM missed %.4f, false alarms %.4f of %.0f trials", miss / T, fa / T, T));
    Verdict("B5-fixed", z >= 0.05 && z >= 10 * e,
            Fmt("fixed threshold does not generalise: missed %.4f, false alarms %.4f (DRPM total %.4f)", zmiss / T, zfa / T, e));
  }

  // B7 and B8
  {
    Rng g(400);
    const Scene s = MakeScene("tunnel", N, 1, g);
    V6 xt;
    xt << V3(0.005, -0.005, 0.005), V3(0.03, -0.03, 0.025);  // 0.5 deg, 5 cm
    // q_i: a point of plane i up to 1 m away from the matched one. The true step moves p_i onto the plane.
    Points q(N);
    std::vector<V6> J(N);
    for (int i = 0; i < N; i++) {
      const V3 r(U(g, -1, 1), U(g, -1, 1), U(g, -1, 1));
      const V3 on = s.p[i] + xt.head<3>().cross(s.p[i]) + xt.tail<3>();
      q[i] = on + r - r.dot(s.n[i]) * s.n[i];
    }
    std::ofstream raw(out + "/b7_trials.csv");
    raw << "trial,axis_plain,axis_drpm,axis_fraction,err5_plain,err5_drpm\n";
    double a0 = 0, a1 = 0, e0 = 0, e1 = 0;
    const int T = 2000;
    const V6 axis = V6::Unit(3);
    for (int t = 0; t < T; t++) {
      Perturb(s, sp, sn, g, p, n);
      V6 rhs = V6::Zero();
      for (int i = 0; i < N; i++) rhs -= RowVector(p[i], n[i], 1) * n[i].dot(p[i] - q[i]);
      const M6 H = Hessian(p, n, ones);
      const Drpm d = RunDrpm(H, p, n, ones, cov, sp, s10);
      const V6 x0 = H.ldlt().solve(rhs), x1 = degeneracy::SolveWithSnrProbabilities<double>(d.U, d.lambda, rhs, d.prob);
      const V6 u0 = d.U.col(0);  // detected degenerate direction
      const double p0 = u0.dot(x0), p1 = u0.dot(x1);
      const auto rest = [&](const V6& x) { V6 v = x - xt; v -= axis * axis.dot(v); return v.squaredNorm(); };
      a0 += p0 * p0, a1 += p1 * p1, e0 += rest(x0), e1 += rest(x1);
      raw << t << "," << p0 << "," << p1 << "," << p1 / p0 << "," << std::sqrt(rest(x0)) << "," << std::sqrt(rest(x1)) << "\n";
    }
    a0 = std::sqrt(a0 / T), a1 = std::sqrt(a1 / T), e0 = std::sqrt(e0 / T), e1 = std::sqrt(e1 / T);
    Verdict("B7", a1 <= 0.01 * a0 && std::abs(e1 / e0 - 1) <= 0.05,
            Fmt("null direction RMS update %.3g m plain, %.3g m DRPM; error elsewhere %.5f plain, %.5f DRPM", a0, a1, e0, e1));

    // B8: normals noise only
    M6 H0 = M6::Zero(), HN = M6::Zero();
    V6 r0 = V6::Zero(), rN = V6::Zero(), mc = V6::Zero();
    for (int i = 0; i < N; i++) {
      Eigen::Matrix<double, 6, 3> F;
      F << degeneracy::VectorToSkew<double>(s.p[i]), M3::Identity();
      const M3 nn = s.n[i] * s.n[i].transpose(), tt = sn * sn * (M3::Identity() - nn);
      H0 += F * nn * F.transpose();
      HN += F * tt * F.transpose();
      r0 -= F * nn * (s.p[i] - q[i]);
      rN -= F * tt * (s.p[i] - q[i]);
    }
    for (int t = 0; t < T; t++) {
      Perturb(s, 0, sn, g, p, n);
      V6 rhs = V6::Zero();
      for (int i = 0; i < N; i++) rhs -= RowVector(p[i], n[i], 1) * n[i].dot(p[i] - q[i]);
      mc += Hessian(p, n, ones).ldlt().solve(rhs) / T;
    }
    const V6 pred = (H0 + HN).ldlt().solve(r0 + rN);
    std::cout << "[B8] true step   " << xt.transpose() << "\n[B8] eq. (11)    " << pred.transpose() << "\n[B8] MC mean     "
              << mc.transpose() << std::endl;
    Verdict("B8", (mc - pred).norm() <= 0.05 * pred.norm(),
            Fmt("relative norm error %.4f (limit 0.05)", (mc - pred).norm() / pred.norm()));
  }

  // C: EstimateNormal
  {
    std::ofstream raw(out + "/c_trials.csv");
    raw << "patch,trial,dn_x,dn_y\n";
    bool c1 = true, c2 = true, c3 = true;
    for (int shape = 0; shape < 2; shape++) {
      Rng g(500 + shape);
      const double lx = shape ? 0.8 : 0.4, ly = shape ? 0.2 : 0.4, si = 0.01;
      const int T = 20000;
      Eigen::Matrix<double, 3, 20> Q0, Q;
      for (int i = 0; i < 20; i++) Q0.col(i) = V3(U(g, -lx / 2, lx / 2), U(g, -ly / 2, ly / 2), 2);
      // rotate in the plane so that the main axes of this sample are x and y
      const Eigen::Matrix<double, 3, 20> C = Q0.colwise() - Q0.rowwise().mean();
      const double ang = 0.5 * std::atan2(2 * C.row(0).dot(C.row(1)), C.row(0).squaredNorm() - C.row(1).squaredNorm());
      Q0 = (Eigen::AngleAxisd(-ang, V3::UnitZ()).toRotationMatrix() * C).eval();
      Q0.row(2).array() += 2;
      M3 est = M3::Zero();
      double vx = 0, vy = 0;
      for (int t = 0; t < T; t++) {
        for (int i = 0; i < 20; i++) Q.col(i) = Q0.col(i) + si * G(g);
        const auto r = degeneracy::EstimateNormal<20, double>(Q, si, false);
        V3 nn = std::get<0>(r);
        if (nn.z() < 0) nn = -nn;
        vx += nn.x() * nn.x() / T;
        vy += nn.y() * nn.y() / T;
        est += std::get<3>(r) / T;
        raw << (shape ? "4:1" : "1:1") << "," << t << "," << nn.x() << "," << nn.y() << "\n";
      }
      // n^ = n + [n]x eta with n = z: dn_x = -eta_y, dn_y = eta_x
      const double tr = est.trace() / (vx + vy);
      const double ex = est(0, 0) / vy, ey = est(1, 1) / vx, nx = est(0, 0) / vx, ny = est(1, 1) / vy;
      std::printf("[C] patch %s: MC cov(n) x %.4g y %.4g; header x %.4g y %.4g; trace ratio %.3f; as cov(eta) x %.3f y %.3f;"
                  " as cov(n) x %.3f y %.3f\n", shape ? "4:1" : "1:1", vx, vy, est(0, 0), est(1, 1), tr, ex, ey, nx, ny);
      const auto ok = [](double v) { return std::abs(v - 1) <= 0.15; };
      c1 = c1 && ok(tr);
      c2 = c2 && ok(ex) && ok(ey);
      c3 = c3 && ok(nx) && ok(ny);
    }
    Verdict("C1", c1, "trace of the covariance of the normal within 15 %");
    Verdict("C2", c2, "per axis, as cov(eta) of eq. (35), the way ComputeNoiseEstimate uses it");
    Verdict("C3", c3, "per axis, as the covariance of the normal itself");
  }
  std::printf("[BC] %d checks failed\n", failures);
  return failures;
}
