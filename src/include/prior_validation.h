#pragma once

#include <cmath>
#include <stdexcept>

#ifdef R_COMPILATION
#  include <RcppEigen.h>
#else
#  include <Eigen/Dense>
#endif

#include "cmodeldefs.h"

namespace bmds {
inline void validate_prior(const Eigen::MatrixXd &prior) {
  if (prior.rows() == 0 || prior.cols() != 5) {
    throw std::invalid_argument("Expected a nonempty prior matrix with five columns");
  }
  for (Eigen::Index i = 0; i < prior.rows(); ++i) {
    const double type = prior(i, 0);
    if (!std::isfinite(type) || !std::isfinite(prior(i, 1))) {
      throw std::invalid_argument("Prior type and initial value must be finite");
    }
    if ((type == iid_normal || type == iid_lognormal) &&
        (!std::isfinite(prior(i, 2)) || prior(i, 2) <= 0)) {
      throw std::invalid_argument("Normal and lognormal priors require a finite positive SD");
    }
    // LOUD Student-t stores scale and a constraint in the last two columns.
    if (type != 5 && !(prior(i, 3) <= prior(i, 4))) {
      throw std::invalid_argument("Prior bounds must be ordered and cannot be NaN");
    }
  }
}
}  // namespace bmds
