// Parts B5b and C4 (ours): two situations in which the detection result changes. See test_monte_carlo.cpp.
#include "common.h"

using Rng = std::mt19937_64;
static double U(Rng& g, double a, double b) { return std::uniform_real_distribution<double>(a, b)(g); }
static V3 G(Rng& g) {
  static std::normal_distribution<double> d;
  const double x = d(g), y = d(g), z = d(g);
  return V3(x, y, z);
}

int main(int argc, char** argv) {
  const std::string out = argc > 1 ? argv[1] : ".";
  const int N = 1000;
  const std::vector<double> w(N, 1.0);
  const M6 I = M6::Identity();
  Points p(N), n(N);
  int fails = 0;
  {  // B5b: ground plane 3 m below the sensor
    Rng g(600);
    const Covs cov(N, M3::Identity() * 0.0025);
    std::ofstream raw(out + "/b5b_trials.csv");
    raw << "trial,p_yaw,p_height,count,lambda2,lambda3\n";
    int fixed_ok = 0, wrong = 0;
    for (int t = 0; t < 1000; t++) {
      for (int i = 0; i < N; i++) {
        p[i] = V3(U(g, -24, 24), U(g, -24, 24), -3) + 0.01 * G(g);
        n[i] = V3(0, 0, 1) + V3(0, 0, 1).cross(V3(0.05 * G(g)));
      }
      const M6 H = Hessian(p, n, w);
      const Drpm d = RunDrpm(H, p, n, w, cov, 0.01, 10);
      M6 m;
      V6 v;
      std::tie(m, v) = degeneracy::ComputeNoiseEstimate<double, double>(p, n, w, cov, I, 0.01);
      const V6 q = degeneracy::ComputeSignalToNoiseProbabilities<double>(H, m, v, I, 10.0);
      const int c = (d.prob.array() < 0.5).count();
      fixed_ok += q[5] > 0.99 && q[2] < 0.01;
      wrong += c != 3;
      raw << t << "," << q[2] << "," << q[5] << "," << c << "," << d.lambda[2] << "," << d.lambda[3] << "\n";
    }
    std::printf("[B5b] fixed yaw and height directions classified correctly in %d of 1000; eigenvector count wrong in %d: "
                "hypothesis %s\n", fixed_ok, wrong, fixed_ok >= 990 && wrong >= 200 ? "SUPPORTED" : "NOT SUPPORTED");
  }
  std::ofstream raw(out + "/c4_trials.csv");
  raw << "long_side,trial,p_returned,p_exchanged,info_axis,mu_returned,mu_exchanged\n";
  for (int along = 0; along < 2; along++) {
    Rng g(700 + along);
    double mp = 0, mx = 0, a = 0, mu0 = 0, mu1 = 0;
    int good = 0, goodx = 0;
    Covs c0(N), c1(N);
    for (int t = 0; t < 200; t++) {
      for (int i = 0; i < N; i++) {
        const V3 nt = i % 2 ? V3(0, 1, 0) : V3(0, 0, 1), ax(1, 0, 0), cr = ax.cross(nt);
        const V3 c = U(g, -8, 8) * ax + U(g, -3, 3) * cr - 3 * nt;
        const double la = along ? 0.4 : 0.1, lc = along ? 0.1 : 0.4;
        Eigen::Matrix<double, 3, 20> Q;
        for (int k = 0; k < 20; k++) Q.col(k) = c + U(g, -la, la) * ax + U(g, -lc, lc) * cr + 0.01 * G(g);
        const auto r = degeneracy::EstimateNormal<20, double>(Q, 0.01, false);
        n[i] = std::get<0>(r);
        p[i] = c + 0.01 * G(g);
        c0[i] = std::get<3>(r);
        const M3 S = degeneracy::VectorToSkew<double>(n[i]);
        c1[i] = S * c0[i] * S.transpose();
      }
      const M6 H = Hessian(p, n, w);
      double q[2], mu[2];
      for (int k = 0; k < 2; k++) {
        M6 m;
        V6 v;
        std::tie(m, v) = degeneracy::ComputeNoiseEstimate<double, double>(p, n, w, k ? c1 : c0, I, 0.01);
        q[k] = degeneracy::ComputeSignalToNoiseProbabilities<double>(H, m, v, I, 10.0)[3];
        mu[k] = m(3, 3);
      }
      good += q[0] < 0.5, goodx += q[1] < 0.5;
      mp += q[0] / 200, mx += q[1] / 200, a += H(3, 3) / 200, mu0 += mu[0] / 200, mu1 += mu[1] / 200;
      raw << (along ? "along" : "across") << "," << t << "," << q[0] << "," << q[1] << "," << H(3, 3) << "," << mu[0] << ","
          << mu[1] << "\n";
    }
    fails += good < 198;
    std::printf("[C4] long side %s the axis: spurious information %.4f, expected noise as returned %.4f, axes exchanged %.4f; "
                "mean p %.3f / %.3f; degeneracy found in %d / %d of 200\n", along ? "along" : "across", a, mu0, mu1, mp, mx,
                good, goodx);
  }
  std::printf("[C4] %s: degeneracy of the tunnel axis with the covariance as returned\n", fails ? "FAIL" : "PASS");
  return fails;
}
