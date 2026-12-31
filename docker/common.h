// Helpers shared by the replication tests (not part of the original work).
#pragma once
// degeneracy.h uses std::vector, std::cout and std::tuple without including them.
#include <Eigen/Dense>
#include <cmath>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <tuple>
#include <vector>

#include "degeneracy.h"

using V3 = Eigen::Vector3d;
using M3 = Eigen::Matrix3d;
using V6 = Eigen::Matrix<double, 6, 1>;
using M6 = Eigen::Matrix<double, 6, 6>;
using Points = degeneracy::VectorVector3<double>;
using Covs = degeneracy::VectorMatrix3<double>;
using Eig6 = Eigen::SelfAdjointEigenSolver<M6>;

// v = w [p x n; n], eq. (12)
inline V6 RowVector(const V3& p, const V3& n, double w) {
  V6 v;
  v << p.cross(n), n;
  return w * v;
}

inline M6 Hessian(const Points& p, const Points& n, const std::vector<double>& w2) {
  M6 H = M6::Zero();
  for (size_t i = 0; i < p.size(); i++) {
    const V6 v = RowVector(p[i], n[i], std::sqrt(w2[i]));
    H.noalias() += v * v.transpose();
  }
  return H;
}

struct Drpm {
  V6 lambda, mu, var, prob;
  M6 U;
};

// Algorithm 1, steps 2 and 3, with the authors' functions.
inline Drpm RunDrpm(const M6& H, const Points& p, const Points& n, const std::vector<double>& w2, const Covs& cov,
                    double sigma_p, double s) {
  Drpm r;
  const Eig6 es(H);
  r.U = es.eigenvectors();
  r.lambda = es.eigenvalues();
  M6 mean;
  std::tie(mean, r.var) = degeneracy::ComputeNoiseEstimate<double, double>(p, n, w2, cov, r.U, sigma_p);
  r.mu = (r.U.transpose() * mean * r.U).diagonal();
  r.prob = degeneracy::ComputeSignalToNoiseProbabilities<double>(H, mean, r.var, r.U, s);
  return r;
}
