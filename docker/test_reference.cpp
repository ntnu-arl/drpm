// Part A: compare degeneracy.h with the authors' reference numbers in src/data.h.
#include "common.h"
#include "data.h"

int main() {
  const Covs cov(data::normals.size(), M3::Identity() * data::stdev_normals * data::stdev_normals);
  const M6 H = Hessian(data::points, data::normals, data::weights_squared);
  const M6 I = M6::Identity();
  M6 mean;
  V6 var;
  std::tie(mean, var) = degeneracy::ComputeNoiseEstimate<double, double>(data::points, data::normals,
                                                                        data::weights_squared, cov, I, data::stdev_points);
  const V6 p = degeneracy::ComputeSignalToNoiseProbabilities<double>(H, mean, var, I, 10.0);
  int bad = 0, total = 0;
  double worst = 0, worst_p = 0;
  const auto check = [&](double got, double ref) {
    const double e = std::abs(got - ref);
    worst = std::max(worst, std::min(e / 1e-9, e / (1e-6 * std::abs(ref))));
    bad += e > std::max(1e-6 * std::abs(ref), 1e-9);
    total++;
  };
  for (int i = 0; i < 6; i++) {
    check(var[i], data::variances[i]);
    const double e = std::abs(p[i] - data::probabilities[i]);
    worst_p = std::max(worst_p, e);
    bad += e > 1e-9;
    total++;
    std::printf("[A2] k=%d variance %.12f (ref %.12f)  p %.12f (ref %.12f)\n", i, var[i], data::variances[i], p[i],
                data::probabilities[i]);
    for (int j = 0; j < 6; j++) {
      check(mean(i, j), data::noise_expectation_matrix_entries[6 * i + j]);
      check(H(i, j), data::measured_info_matrix_entries[6 * i + j]);
    }
  }
  std::printf("[A2] %d of %d numbers agree; largest error / limit %.3f; largest |dp| %.2e: %s\n", total - bad, total,
              worst, worst_p, bad ? "FAIL" : "PASS");
  return bad != 0;
}
