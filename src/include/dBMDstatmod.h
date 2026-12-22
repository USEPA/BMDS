// File: dBMDstatmod.h
// Purpose: Creates a basic statistical model class
//          that is a BMD statistical model. This class provides
//          all of the information necessary to compute a benchmark dose
//          for dichotomous data.
// Creator: Matt Wheeler
// Date   : 12/21/2017
// Changes:
//        Date: 11/06/2018 - Added code in the profile function to stop
//							the upper bound calculation when it is 5
// times greater 					        than the maximum administered dose.
//

#pragma once

#ifndef dBMDstatmodH
#  define dBMDstatmodH

#  include <cmath>

#  include "gradient.h"
#  include "statmod.h"
#  ifdef R_COMPILATION
// necessary things to run in R
#    include <R.h>
#    include <RcppEigen.h>
#    include <RcppGSL.h>
#    include <Rinternals.h>
#    include <Rmath.h>
#  else
#    include <Eigen/Dense>
#  endif

#  include <list>
// #include <cmath>
#  include <iostream>
#  include <limits>
#  include <nlopt.hpp>

using namespace std;
// using namespace Rcpp; // Only needed for debugging in R

class dich_hillModelNC;
class dich_multistageNC;

template <class LL, class PR>
class dBMDModel : public statModel<LL, PR> {
 public:
  dBMDModel(LL t_L, PR t_PR, std::vector<bool> b_fixed, std::vector<double> d_fixed)
      : statModel<LL, PR>(t_L, t_PR, b_fixed, d_fixed) {};

  std::vector<double> fixConstraintLB(
      Eigen::MatrixXd theta, double BMD, double BMR, bool isExtra, double lb
  ) {
    // set all the fixed parameters to their value
    for (int i = 0; i < this->isFixed.size(); i++) {
      if (this->isFixed[i]) {
        theta(i, 0) = this->fixedV[i];
      }
    }
    return statModel<LL, PR>::log_likelihood.fixConstraintLB(theta, BMD, BMR, isExtra, lb);
  }

  std::vector<double> fixConstraintUB(
      Eigen::MatrixXd theta, double BMD, double BMR, bool isExtra, double ub
  ) {
    // set all the fixed parameters to their value
    for (int i = 0; i < this->isFixed.size(); i++) {
      if (this->isFixed[i]) {
        theta(i, 0) = this->fixedV[i];
      }
    }
    return statModel<LL, PR>::log_likelihood.fixConstraintUB(theta, BMD, BMR, isExtra, ub);
  }

  double BMR_CONSTRAINT(Eigen::MatrixXd theta, double *grad, double BMR, bool isExtra) {
    // set all the fixed parameters to their value
    for (int i = 0; i < this->isFixed.size(); i++) {
      if (this->isFixed[i]) {
        theta(i, 0) = this->fixedV[i];
      }
    }
    return statModel<LL, PR>::log_likelihood.BMR_CONSTRAINT(theta, grad, BMR, isExtra);
  }

  bool hasEstimate() {
    return this->theta.rows() == this->nParms() && this->theta.cols() == 1 &&
           this->theta.allFinite();
  }

  // Added and extra risk without covariates.
  double added_riskBMDNC(double BMR) {
    if (!hasEstimate()) return std::numeric_limits<double>::quiet_NaN();
    return this->log_likelihood.compute_BMD_ADDED_NC(this->getEST(), BMR);
  };

  double extra_riskBMDNC(double BMR) {
    if (!hasEstimate()) return std::numeric_limits<double>::quiet_NaN();
    return this->log_likelihood.compute_BMD_EXTRA_NC(this->getEST(), BMR);
  };

  Eigen::MatrixXd start_equalityOptim(Eigen::MatrixXd theta, double BMD, double BMR, bool isExtra) {
    // set all the fixed parameters to their value
    for (int i = 0; i < this->isFixed.size(); i++) {
      if (this->isFixed[i]) {
        theta(i, 0) = this->fixedV[i];
      }
    }

    if (isExtra) {
      return statModel<LL, PR>::log_likelihood.beta_BMD_ExtraNC(theta, BMD, BMR);
    } else {
      return statModel<LL, PR>::log_likelihood.beta_BMD_AddedNC(theta, BMD, BMR);
    }
  }

  Eigen::MatrixXd bmdAddedNC_equals(Eigen::MatrixXd theta, double BMD, double BMR) {
    return statModel<LL, PR>::log_likelihood.beta_BMD_AddedNC(theta, BMD, BMR);
  }

  Eigen::MatrixXd bmdExtraNC_equals(Eigen::MatrixXd theta, double BMD, double BMR) {
    return statModel<LL, PR>::log_likelihood.beta_BMD_ExtraNC(theta, BMD, BMR);
  }

  bool fixedNC_BMDformula() { return statModel<LL, PR>::log_likelihood.fixedNC_BMDformula(); }

  int removedParameter() { return statModel<LL, PR>::log_likelihood.parameterRemoved(); }

  double equality_extra(Eigen::MatrixXd theta, double *grad, double BMD, double BMR) {
    // set all the fixed parameters to their value
    for (int i = 0; i < this->isFixed.size(); i++) {
      if (this->isFixed[i]) {
        theta(i, 0) = this->fixedV[i];
      }
    }
    return statModel<LL, PR>::log_likelihood.compute_BMD_EXTRA_NC_EQUALITY(theta, grad, BMD, BMR);
  }
  double equality_added(Eigen::MatrixXd theta, double *grad, double BMD, double BMR) {
    // set all the fixed parameters to their value
    for (int i = 0; i < this->isFixed.size(); i++) {
      if (this->isFixed[i]) {
        theta(i, 0) = this->fixedV[i];
      }
    }
    return statModel<LL, PR>::log_likelihood.compute_BMD_ADDED_NC_EQUALITY(theta, grad, BMD, BMR);
  }

  virtual double inequality_extra(
      Eigen::MatrixXd theta, double BMD, double BMR, double inequality, bool geq, double *grad
  ) {
    // set all the fixed parameters to their value
    for (int i = 0; i < this->isFixed.size(); i++) {
      if (this->isFixed[i]) {
        theta(i, 0) = this->fixedV[i];
      }
    }
    return statModel<LL, PR>::log_likelihood.compute_BMD_EXTRA_NC_INEQUALITY(
        theta, BMD, BMR, inequality, geq, grad
    );
  }

  virtual double inequality_added(
      Eigen::MatrixXd theta, double BMD, double BMR, double inequality, bool geq, double *grad
  ) {
    // set all the fixed parameters to their value
    for (int i = 0; i < this->isFixed.size(); i++) {
      if (this->isFixed[i]) {
        theta(i, 0) = this->fixedV[i];
      }
    }
    return statModel<LL, PR>::log_likelihood.compute_BMD_ADDED_NC_INEQUALITY(
        theta, BMD, BMR, inequality, geq, grad
    );
  }
};

template <class A, class B>
struct optimInfo {
  dBMDModel<A, B> *sm;
  double cBMD;
  double BMR;
  bool isExtra;
};

template <class A, class B>
struct inequalityInfo : public optimInfo<A, B> {
  double inequality;
  bool geq;
};

/////////////////////////////////////////////////////////////////
// Function: DICHOTOMOUS_BMD_neg_pen_likelihood(unsigned n,
//								const double *b,
//								double *grad,
//								void *data)
// Purpose: Used to estimate the negative penalized likelihood from the statMod class
//          in the proper NLOPT format
// Input:
//          unsigned n: The length of the vector of parameters to the optimizer
//          const double *b   : A pointer to the place in memory the vector resides
//          double *gradient  : The gradient of the function at b, NULL if unused.
//                              It is currently unused.
//          void    *data     : Extra data needed. In this case, it is a statModel<LL,PR> object,
//							   which is used to compute the negative
// penalized likelihood
//////////////////////////////////////////////////////////////////
template <class LL, class PR>
double DICHOTOMOUS_BMD_neg_pen_likelihood(unsigned n, const double *b, double *grad, void *data) {
  optimInfo<LL, PR> *model = (optimInfo<LL, PR> *)data;
  Eigen::MatrixXd theta(n, 1);
  for (int i = 0; i < n; i++) theta(i, 0) = b[i];

  // Differentiate the profile objective, including the dependence of the
  // eliminated parameter on the remaining parameters at this dose.
  auto objective = [&](Eigen::MatrixXd reduced, void *) {
    Eigen::MatrixXd full = model->isExtra
                               ? model->sm->bmdExtraNC_equals(reduced, model->cBMD, model->BMR)
                               : model->sm->bmdAddedNC_equals(reduced, model->cBMD, model->BMR);
    return model->sm->negPenLike(full);
  };
  if (grad) gradient(theta, grad, nullptr, objective);
  return objective(theta, nullptr);
}

/////////////////////////////////////////////////////////////////
// Function: equality_constraint(unsigned n,
//								const double *b,
//								double *grad,
//								void *data)
// Purpose: Used to estimate the negative penalized likelihood from the statMod class
//          in the proper NLOPT format
// Input:
//          unsigned n: The length of the vector of parameters to the optimizer
//          const double *b   : A pointer to the place in memory the vector resides
//          double *gradient  : The gradient of the function at b, NULL if unused.
//                              It is currently unused.
//          void    *data     : Extra data needed. In this case, it is a statModel<LL,PR> object,
//							   which is used to compute the negative
// penalized likelihood
//////////////////////////////////////////////////////////////////
template <class LL, class PR>
double equality_constraint(unsigned n, const double *b, double *grad, void *data) {
  optimInfo<LL, PR> *model = (optimInfo<LL, PR> *)data;
  Eigen::MatrixXd theta(n, 1);
  for (int i = 0; i < n; i++) theta(i, 0) = b[i];  // simple addition

  if (model->isExtra) {
    return model->sm->equality_extra(theta, grad, model->cBMD, model->BMR);
  } else {
    return model->sm->equality_added(theta, grad, model->cBMD, model->BMR);
  }
}

template <class LL, class PR>
double inequality_constraint(unsigned n, const double *b, double *grad, void *data) {
  inequalityInfo<LL, PR> *model = (inequalityInfo<LL, PR> *)data;
  Eigen::MatrixXd theta(n, 1);
  for (int i = 0; i < n; i++) theta(i, 0) = b[i];

  if (model->isExtra) {
    return model->sm->inequality_extra(
        theta, model->cBMD, model->BMR, model->inequality, model->geq, grad
    );
  } else {
    return model->sm->inequality_added(
        theta, model->cBMD, model->BMR, model->inequality, model->geq, grad
    );
  }
}

////////////////////////////////////////////////////////////
// Function: inequality_constraint_general(unsigned n,
//											const double
//*b, 											double
//*grad, 										    void
//*data) Purpose: Many BMR calculations require functions of parameters to be
// greater than zero
//         this sets up this requirement (e.g. log(f(k)) where f(k) is a function of a vector
//         of k parameters).
// Input  : unsigned n: Number of parameters
//         const double *b : pointer to the parameter values
//		   double *grad    : gradient
//         void * data     : additional data needed for the inequality
// Output : Calls the function M->BMR_CONSTRAINT
template <class LL, class PR>
double inequality_constraint_general(unsigned n, const double *b, double *grad, void *data) {
  inequalityInfo<LL, PR> *model = (inequalityInfo<LL, PR> *)data;
  Eigen::MatrixXd theta(n, 1);
  for (int i = 0; i < n; i++) theta(i, 0) = b[i];  // simple addition

  if (model->isExtra) {
    theta = model->sm->bmdExtraNC_equals(theta, model->cBMD, model->BMR);
  } else {
    theta = model->sm->bmdAddedNC_equals(theta, model->cBMD, model->BMR);
  }

  return model->sm->BMR_CONSTRAINT(theta, grad, model->BMR, model->isExtra);
}

// Only unrestricted multistage MLEs can have negative hazards at observed doses.
template <class LL, class PR>
bool needs_multistage_constraints(dBMDModel<LL, PR> *model) {
  if constexpr (std::is_same_v<LL, dich_multistageNC>) {
    return (model->prior_model.prior_spec.col(0).array() == iid_mle).all() &&
           (model->parmLB().bottomRows(model->nParms() - 1).array() < 0).any();
  }
  return false;
}

template <class LL, class PR>
optimizationResult fit_multistage_mle(
    dBMDModel<LL, PR> *model, Eigen::MatrixXd start, bool extra, double dose, double bmr
) {
  const int n = model->nParms();
  auto X = model->returnX();
  // P = 1 - exp(-H). Constrain H, not the signs of the individual coefficients.
  auto hazards = [](unsigned m, double *out, unsigned n, const double *b, double *grad,
                    void *data) {
    const auto &X = *static_cast<const Eigen::MatrixXd *>(data);
    Eigen::Map<Eigen::VectorXd> residual(out, m);
    residual = -(X * Eigen::Map<const Eigen::VectorXd>(b + 1, n - 1));
    residual.array() += 1e-10 - std::log1p(std::exp(b[0]));
    if (grad) {
      Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> J(
          grad, m, n
      );
      J.col(0).setConstant(-1.0 / (1.0 + std::exp(-b[0])));
      J.rightCols(n - 1) = -X;
    }
  };
  auto lb = model->parmLB(), ub = model->parmUB();
  if (dose > 0) start = model->start_equalityOptim(start, dose, bmr, extra);
  start = start.cwiseMax(lb).cwiseMin(ub);
  std::vector<double> x(start.data(), start.data() + n);
  nlopt::opt opt(nlopt::LD_SLSQP, n);
  opt.set_lower_bounds(std::vector<double>(lb.data(), lb.data() + n));
  opt.set_upper_bounds(std::vector<double>(ub.data(), ub.data() + n));
  opt.add_inequality_mconstraint(hazards, &X, std::vector<double>(X.rows(), 1e-12));
  optimInfo<LL, PR> info{model, dose, bmr, extra};
  if (dose > 0) opt.add_equality_constraint(equality_constraint<LL, PR>, &info, 1e-9);
  if constexpr (std::is_same_v<LL, dich_multistageNC>) {
    opt.set_min_objective(LL::mle_objective, &model->log_likelihood);
  }
  opt.set_ftol_abs(1e-11);
  opt.set_xtol_rel(1e-10);
  opt.set_maxeval(1000);
  double value = INFINITY;
  nlopt::result status = nlopt::FAILURE;
  try {
    status = opt.optimize(x, value);
  } catch (const nlopt::roundoff_limited &) {
    status = nlopt::ROUNDOFF_LIMITED;
  } catch (const std::runtime_error &) {
    return {nlopt::FAILURE, INFINITY, Eigen::MatrixXd::Constant(n, 1, NAN)};
  }
  Eigen::MatrixXd fit = Eigen::Map<Eigen::VectorXd>(x.data(), n);
  const auto p = model->log_likelihood.mean(fit);
  if (!p.allFinite() || p.minCoeff() < 0 || p.maxCoeff() > 1 ||
      (dose > 0 && !(std::abs(equality_constraint<LL, PR>(n, x.data(), nullptr, &info)) <= 1e-7))) {
    return {nlopt::FAILURE, INFINITY, Eigen::MatrixXd::Constant(n, 1, NAN)};
  }
  return {status, model->negPenLike(fit), fit};
}

template <class LL, class PR>
optimizationResult findMAX_W_EQUALITY(
    dBMDModel<LL, PR> *M, Eigen::MatrixXd start,
    const bool isExtra,  // true if it is false if it is added
    double BMD, double BMR
) {
  if (needs_multistage_constraints(M)) return fit_multistage_mle(M, start, isExtra, BMD, BMR);
  optimizationResult oR;
  std::vector<double> vec_start(start.rows());
  for (int i = 0; i < vec_start.size(); i++) {
    vec_start[i] = start(i, 0);
  }

  Eigen::MatrixXd temp_data = M->parmLB();
  std::vector<double> lb(M->nParms());
  for (int i = 0; i < M->nParms(); i++) lb[i] = temp_data(i, 0);
  temp_data = M->parmUB();
  std::vector<double> ub(M->nParms());
  for (int i = 0; i < M->nParms(); i++) ub[i] = temp_data(i, 0);

  // you have to start on the equality constraint
  std::vector<double> x(M->nParms());

  start = M->start_equalityOptim(start, BMD, BMR, isExtra);
  for (int i = 0; i < M->nParms(); i++) x[i] = start(i, 0);

  /// check the box-bounds satisfy the equality constraint

  // This is all very specific to the multistage
  // which makes this code not generalizable to models requiring equality constraints
  //  however, the multistage model is the only code that runs
  //  this code... fix this in the future for generalizability
  //	for (double g:x){cout << g << endl; }
  bool lbsatisfied = true;
  bool ubsatisfied = true;
  for (int i = 0; i < x.size(); i++) {
    if (x[i] < lb[i]) {
      lbsatisfied = false;
    }
    if (x[i] > ub[i]) {
      ubsatisfied = false;
    }
  }
  double g = 1.0 / (1.0 + exp(-x[0]));
  if (!lbsatisfied || !ubsatisfied) {
    x = vec_start;  // don't worry about the gamma parameter

    double t_sum = 0.0;
    if (isExtra) {
      // worry about the
      for (int j = 1; j < x.size() - 1; j++) {
        t_sum += x[j] * pow(BMD, j);
      }
      x[x.size() - 1] = ((-log(1.0 - BMR) - t_sum) / pow(BMD, x.size() - 1));
    } else {
      for (int j = 1; j < x.size() - 1; j++) {
        t_sum += x[j] * pow(BMD, j);
      }
      x[x.size() - 1] = ((-log(1.0 - BMR / (1 - g)) - t_sum) / pow(BMD, x.size() - 1));
    }
  }

  lbsatisfied = true;
  ubsatisfied = true;
  for (int i = 0; i < x.size(); i++) {
    if (x[i] < lb[i]) {
      lbsatisfied = false;
    }
    if (x[i] > ub[i]) {
      ubsatisfied = false;
    }
  }

  if (!lbsatisfied || !ubsatisfied) {
    for (int i = 1; i < x.size(); i++) {
      x[i] = 0.0;
    }
    if (isExtra) {
      x[1] = (-log(1.0 - BMR)) / BMD;
    } else {
      x[1] = (-log(1.0 - BMR / (1 - g))) / BMD;
    }
  }

  double minf;

  nlopt::opt opt(nlopt::LN_AUGLAG, M->nParms());

  nlopt::opt local_opt(nlopt::LD_LBFGS, M->nParms());  // set up the local optimizer
  nlopt::opt local_opt2(nlopt::LN_SBPLX, M->nParms());

  local_opt.set_xtol_abs(1e-3);
  local_opt.set_initial_step(1e-4);
  local_opt.set_maxeval(10000);

  local_opt2.set_xtol_abs(1e-3);
  local_opt2.set_initial_step(1e-4);
  local_opt2.set_maxeval(10000);

  local_opt.set_lower_bounds(lb);
  local_opt2.set_lower_bounds(lb);
  local_opt.set_upper_bounds(ub);
  local_opt2.set_upper_bounds(ub);

  bool good_opt = false;
  int opt_iter = 0;
  ///////////////////////////////////
  ///////////////////////////////////////////////////////////////
  // create the information for the local equality constraint
  optimInfo<LL, PR> info;
  info.BMR = BMR;
  info.cBMD = BMD;
  info.sm = M;
  info.isExtra = isExtra;

  ////////////////////////////////////////////////
  //////////////////////////////////////////////
  // set the start distance to a size
  // nlopt's default options suck
  std::vector<double> init(x.size());
  for (int i = 0; i < x.size(); i++) init[i] = 1e-4;
  opt.set_initial_step(init);
  local_opt.set_initial_step(init);

  ///////////////////////////////////////////////
  nlopt::result result = nlopt::FAILURE;
  opt.add_equality_constraint(equality_constraint<LL, PR>, &info, 1e-4);
  opt.set_min_objective(neg_pen_likelihood<LL, PR>, M);
  // ofstream file;
  // file.open("bmds.log", fstream::app);
  // file << __FUNCTION__ << " at line: " << __LINE__ << " Before optimize"<< endl;
  while (opt_iter < 2 && !good_opt) {
    opt_iter++;
    if (opt_iter == 1)
      opt.set_local_optimizer((const nlopt::opt)local_opt);
    else
      opt.set_local_optimizer((const nlopt::opt)local_opt2);

    opt.set_lower_bounds(lb);
    opt.set_upper_bounds(ub);
    opt.set_xtol_abs(1e-4);
    opt.set_maxeval(20000);
    // Ensure that starting values are within bounds
    for (int i = 0; i < x.size(); i++) {
      double temp = x[i];
      if (temp < lb[i])
        temp = lb[i];
      else if (temp > ub[i])
        temp = ub[i];
      x[i] = temp;
    }  // end for

    try {
      result = opt.optimize(x, minf);
      good_opt = true;  // optimization succeded
    } catch (nlopt::roundoff_limited &exec) {
      good_opt = false;
      // cerr << "Round Off Limited" << endl;
    } catch (nlopt::forced_stop &exec) {
      good_opt = false;
      // cerr << "Forced Stop" << endl;
    } catch (const std::invalid_argument &exc) {
      // file << "\tline " << __LINE__ << ": invalid arg, opt_iter= " << opt_iter << endl;
      // flush(file);
      // cerr << "Invalid Argument" << endl;
      good_opt = false;
    } catch (const std::exception &exc) {
      good_opt = false;
      // cerr << "Std Exeption" << endl;
    } catch (...) {
      good_opt = false;
      // cerr << "default exception" << endl;
    }

    if (result > 5) {  // Either 5 =
      good_opt = false;
    }

    // file.close();
  }

  Eigen::Map<Eigen::MatrixXd> d(x.data(), M->nParms(), 1);  // return values
  oR.result = result;
  oR.functionV = minf;
  oR.max_parms = d;
  return oR;
}

////////////////////////////////////////////////////////////////////
// Function: DICHOTOMOUS_findMAX(statModel<LL, PR>  *M,
//						Eigen::MatrixXd start,
//						double BMD,
//						double BMR)
// Find the maximum a posteriori estimate given a statistical
// model
// Input : statMod<LL,PR> *M - A given dichotomous statistical model
//                           - start: A starting value
//                           - BMD  : The BMD target
//                           - BMR  : The BMR
// Output: statMod<LL,PR> *M - The model with it's MAP parameter set.

////////////////////////////////////////////////////////////////////
// Function: DICHOTOMOUS_findMAX(statModel<LL, PR>  *M,
//						Eigen::MatrixXd start,
//						double BMD,
//						double BMR)
// Find the maximum a posteriori estimate given a statistical
// model
// Input : statMod<LL,PR> *M - A given dichotomous statistical model
//                           - start: A starting value
//                           - BMD  : The BMD target
//                           - BMR  : The BMR
// Output: statMod<LL,PR> *M - The model with it's MAP parameter set.
template <class LL, class PR>
optimizationResult findMAX(
    dBMDModel<LL, PR> *M, Eigen::MatrixXd start,
    const bool isExtra,  // true if it is false if it is added
    double BMD, double BMR, const int iter, nlopt::algorithm algorithm
) {
  optimizationResult oR;
  if (!M->fixedNC_BMDformula()) {
    // there is no way to express one of the parameters as a function of the others
    // thus we have to do this using equality constraints
    return findMAX_W_EQUALITY<LL, PR>(M, start, isExtra, BMD, BMR);
  }

  optimInfo<LL, PR> info;
  info.BMR = BMR;
  info.cBMD = BMD;
  info.sm = M;
  info.isExtra = isExtra;
  inequalityInfo<LL, PR> ineqinfoLB, ineqinfoUB;
  ineqinfoLB.BMR = BMR;
  ineqinfoLB.cBMD = BMD;
  ineqinfoLB.sm = M;
  ineqinfoLB.isExtra = isExtra;

  ineqinfoUB.BMR = BMR;
  ineqinfoUB.cBMD = BMD;
  ineqinfoUB.sm = M;
  ineqinfoUB.isExtra = isExtra;

  Eigen::MatrixXd temp_data = M->parmLB();
  int rp = M->removedParameter();
  std::vector<double> lb(M->nParms() - 1);

  nlopt::opt opt(algorithm, M->nParms() - 1);

  // Copy over the bounds minus the "extra parameter"
  int j = 0;
  for (int i = 0; i < M->nParms(); i++) {
    if (i != rp) {
      lb[j] = temp_data(i, 0);
      j++;
    } else {
      ineqinfoLB.geq = true;
      ineqinfoLB.inequality = temp_data(i, 0);
      opt.add_inequality_constraint(inequality_constraint<LL, PR>, &ineqinfoLB);
    }
  }

  temp_data = M->parmUB();
  std::vector<double> ub(M->nParms() - 1);

  // Copy over the bounds minus the "extra parameter"
  j = 0;

  for (int i = 0; i < M->nParms(); i++) {
    if (i != rp) {
      ub[j] = temp_data(i, 0);
      j++;
    } else {
      ineqinfoUB.geq = false;
      ineqinfoUB.inequality = temp_data(i, 0);
      opt.add_inequality_constraint(inequality_constraint<LL, PR>, &ineqinfoUB);
    }
  }
  // check inequality constraints

  std::vector<double> x(M->nParms() - 1);
  if (start.rows() == M->nParms()) {  // we need to remove the extra parameter
    int j = 0;
    for (int i = 0; i < M->nParms(); i++) {
      if (i != rp) {
        x[j] = start(i, 0);
        j++;
      }
    }
  } else {  // our starting values are assumed to have the extra parameter removed
    for (int i = 0; i < start.rows(); i++) {
      x[i] = start(i, 0);
    }
  }

  Eigen::MatrixXd temp(x.size(), 1);
  for (int i = 0; i < temp.rows(); i++) temp(i, 0) = x[i];

  ////////////////////////////////////////////////////////////////////////////
  // Check to see if our starting value has the inequality constraints violated
  double t1, t2;
  if (isExtra) {
    t1 = M->inequality_extra(temp, BMD, BMR, ineqinfoLB.inequality, true, NULL);
    t2 = M->inequality_extra(temp, BMD, BMR, ineqinfoUB.inequality, false, NULL);
  } else {
    t1 = M->inequality_added(temp, BMD, BMR, ineqinfoLB.inequality, true, NULL);
    t2 = M->inequality_added(temp, BMD, BMR, ineqinfoUB.inequality, false, NULL);
  }
  // for (double g:x){ cout << g << endl; }

  if (t1 > 0.0 || t2 > 0.0) {
    // constraints are violated need to do something
    if (t1 > 0.0) {
      x = M->fixConstraintLB(temp, BMD, BMR, isExtra, ineqinfoLB.inequality);
    } else {
      x = M->fixConstraintUB(temp, BMD, BMR, isExtra, ineqinfoUB.inequality);
    }
  }
  //////////////////////////////////////////////////////////////////
  // for (double g:x){ cout << g << endl; }
  // cout << BMD << endl;

  opt.add_inequality_constraint(inequality_constraint_general<LL, PR>, &ineqinfoUB);

  double minf;

  opt.set_lower_bounds(lb);
  opt.set_upper_bounds(ub);
  // The cutoff depends on a small difference between two log likelihoods.
  // Resolve the profile even when a slope is at its restriction.
  opt.set_ftol_rel(1e-10);
  opt.set_xtol_rel(1e-8);

  opt.set_maxeval(iter);

  opt.set_min_objective(DICHOTOMOUS_BMD_neg_pen_likelihood<LL, PR>, &info);

  //////////////////////////////////////////////
  // set the start distance to a size
  // nlopt's default options suck
  std::vector<double> init(x.size());
  for (int i = 0; i < x.size(); i++) init[i] = 1e-4;
  opt.set_initial_step(init);
  ///////////////////////////////////////////////

  nlopt::result result = nlopt::FAILURE;
  result = opt.optimize(x, minf);

  Eigen::Map<Eigen::MatrixXd> d(x.data(), M->nParms() - 1, 1);
  oR.result = result;
  oR.functionV = minf;
  oR.max_parms = d;
  return oR;
}

///////////////////////////////////////////////////////////////////////////////
// Function fit_profileLogic(dBMDModel<LL, PR>  *M,
//						 bool isExtra,		// true if it is false if it
// is added 						 double BMR, double BMDchange,
// double totalChange) Purpose: This function fits a the
// profile likelihood using standard logic Input  : dBMDModel<LL, PR>  *M - Dichotomous BMD model
//		   bool isExtra          - true if it is extra risk
//          double BMD			 - current BMD at the MAP
//		   double BMR            - BMR [0,1]
//	       double BMDchange      - %Change in the BMD to increment each time
//		   double totalChange    - totalChange in penalized likelihood before one stops
//  Output: Returns a list of vectors.  The first item is the fit information.
//                                      The second item is the parameter optimization values.
//									   The third item is the
// list of parameter optimization values including the
//                                      fixed parameter value.
//                                      On an error there is only one item in the list indicating
//                                      the return code.
////////////////////////////////////////////////////////////////////////////////////
template <class LL, class PR>
std::list<Eigen::MatrixXd> fit_profileLogic(
    dBMDModel<LL, PR> *M, Eigen::MatrixXd start,
    const bool isExtra,  // true if it is false if it is added
    double BMD, double BMR, const int iter, nlopt::algorithm algorithm
) {
  optimizationResult oR;
  std::list<Eigen::MatrixXd> rV;
  Eigen::MatrixXd result(3, 1);
  Eigen::MatrixXd mParms, cParms;  // mParms - Maximized parms in the restricted model
                                   // cParms - Complete  model parameters including the fixed value
  bool bad_result = false;

  // try to fit the model
  try {
    //	cout << start << endl << "BMD:" << BMD << endl;
    oR = findMAX<LL, PR>(M, start, isExtra, BMD, BMR, iter, algorithm);

  } catch (nlopt::roundoff_limited &exec) {
    result(0, 0) = DBL_MAX;
    result(1, 0) = BMD;
    result(2, 0) = NLOPT_ROUNDOFF_LIMITED;
    bad_result = true;
    rV.push_front(result);
    //	cout << "AB" << endl;
    return rV;
  } catch (nlopt::forced_stop &exec) {
    result(0, 0) = DBL_MAX;
    result(1, 0) = BMD;
    result(2, 0) = NLOPT_FORCED_STOP;
    bad_result = true;
    rV.push_front(result);
    //	cout << "BB" << endl;
    return rV;
  } catch (const std::invalid_argument &exc) {
    result(0, 0) = DBL_MAX;
    result(1, 0) = BMD;
    result(2, 0) = NLOPT_FAILURE;
    bad_result = true;
    rV.push_front(result);
    //	cout <<"CB" << endl;
    return rV;
  } catch (const std::exception &exc) {
    result(0, 0) = DBL_MAX;
    result(1, 0) = BMD;
    result(2, 0) = NLOPT_FAILURE;
    bad_result = true;
    rV.push_front(result);
    //	cout <<"DB" << endl;
    return rV;
  } catch (...) {
    result(0, 0) = DBL_MAX;
    result(1, 0) = BMD;
    result(2, 0) = NLOPT_FAILURE;
    bad_result = true;
    rV.push_front(result);
    //	cout <<"CC" << endl;
    return rV;
  }

  // if there was no problem in the optimization
  if (!bad_result) {
    result(0, 0) = oR.functionV;
    result(1, 0) = BMD;
    result(2, 0) = oR.result;
    mParms = oR.max_parms;
    if (isExtra) {
      cParms = M->bmdExtraNC_equals(mParms, BMD, BMR);
    } else {
      cParms = M->bmdAddedNC_equals(mParms, BMD, BMR);
    }
    rV.push_front(cParms);
    rV.push_front(mParms);
  }

  rV.push_front(result);
  return rV;
}

///////////////////////////////////////////////////////////////////////////////
// Function profile_BMDNC(dBMDModel<LL, PR>  *M,
//						 bool isExtra,		// true if it is false if it
// is added 						 double BMR, double BMDchange,
// double totalChange, 						 bool robust) Purpose: This function
// iteratively changes the BMD by a BMDchange%
//          until a total change in the penalized likelihood is found.
// Input  : dBMDModel<LL, PR>  *M - Dichotomous BMD model
//		   bool isExtra          - true if it is extra risk
//          double BMD			 - current BMD at the MAP
//		   double BMR            - BMR [0,1]
//	       double BMDchange      - %Change in the BMD to increment each time
//		   double totalChange    - totalChange in penalized likelihood before one stops
//          bool   robust         - true if we do a robust search of the optimization space, false
//          otherwise
////////////////////////////////////////////////////////////////////////////////
template <class LL, class PR>
Eigen::MatrixXd profile_BMDNC(
    dBMDModel<LL, PR> *M,
    const bool isExtra,  // true if it is false if it is added
    const double BMD, const double BMR, const double BMDchange, const double totalChange,
    bool robust
)

{
  // double mapBMD = BMD; // current BMD evaluated at estimate M->getEST
  Eigen::MatrixXd parms = M->getEST();
  Eigen::MatrixXd X = M->returnX();
  const Eigen::MatrixXd lb = M->parmLB();
  const Eigen::MatrixXd ub = M->parmUB();
  const int rp = M->removedParameter();

  // Only the dose column determines the search limit. Multistage stores
  // dose in its first column, followed by powers of dose.
  const double max_dose = X.col(M->fixedNC_BMDformula() ? X.cols() - 1 : 0).maxCoeff();

  double MAP_LIKE = M->negPenLike(parms);
  Eigen::MatrixXd ret1(3, 1), fParms;
  std::list<Eigen::MatrixXd> CL;

  // Build multi-start candidates so the walk can escape flat logit(g) tails
  auto build_candidates = [&](const Eigen::MatrixXd &warm) {
    std::vector<Eigen::MatrixXd> cands;
    cands.push_back(warm);

    Eigen::MatrixXd mid = warm;
    for (int p = 0; p < M->nParms(); ++p) {
      if (p == rp || M->isFixed[p]) continue;
      double lo = std::isfinite(lb(p, 0)) ? (std::max)(lb(p, 0), -10.0) : -5.0;
      double hi = std::isfinite(ub(p, 0)) ? (std::min)(ub(p, 0), 10.0) : 5.0;
      if (lo < hi) mid(p, 0) = 0.5 * (lo + hi);
    }
    cands.push_back(mid);

    if (rp != 0 && !M->isFixed[0]) {
      for (double eta_g : {-8.0, -5.0, -3.0, -1.5}) {
        if (eta_g >= lb(0, 0) && eta_g <= ub(0, 0)) {
          Eigen::MatrixXd cand = warm;
          cand(0, 0) = eta_g;
          cands.push_back(cand);
        }
      }
    }
    return cands;
  };

  // Evaluate a single profile step at target_bmd across warm-start and multi-start candidates.
  // Returns true on success and updates `best_ret`, `cur_parms`, and `cur_fParms`.
  auto solve_profile_step = [&](Eigen::MatrixXd &cur_parms, Eigen::MatrixXd &cur_fParms,
                                double target_bmd, bool use_second_opinion,
                                Eigen::MatrixXd &best_ret) -> bool {
    bool found_valid = false;
    best_ret(0, 0) = DBL_MAX;
    best_ret(1, 0) = target_bmd;
    best_ret(2, 0) = NLOPT_FAILURE;

    auto accept_if_better = [&](const std::list<Eigen::MatrixXd> &res_list) {
      if (res_list.size() <= 1) return;
      auto it = res_list.begin();
      Eigen::MatrixXd r_info = *it++;
      Eigen::MatrixXd r_mParms = *it++;
      Eigen::MatrixXd r_cParms = *it;
      if (M->fixedNC_BMDformula() &&
          (!r_cParms.allFinite() || (r_cParms.array() < lb.array() - 1e-7).any() ||
           (r_cParms.array() > ub.array() + 1e-7).any() ||
           M->BMR_CONSTRAINT(r_cParms, nullptr, BMR, isExtra) > 1e-7)) {
        return;
      }
      if (std::isfinite(r_info(0, 0)) && r_info(0, 0) < best_ret(0, 0)) {
        best_ret = r_info;
        cur_parms = r_mParms;
        cur_fParms = r_cParms;
        found_valid = true;
      }
    };

    auto cands = build_candidates(cur_parms);
    if constexpr (std::is_same_v<LL, dich_hillModelNC>) {
      // Move off the saturated asymptote. For steep curves also try the fitted slope.
      if ((M->prior_model.prior_spec.col(0).array() == iid_mle).all()) {
        Eigen::MatrixXd alt = M->getEST();
        if (!isExtra && BMR * (1 + std::exp(alt(0, 0))) >= 1)
          alt(0, 0) = std::log((1 - BMR) / (1 + BMR));
        const double risk = BMR * (isExtra ? 1.0 : 1 + std::exp(alt(0, 0)));
        if (risk > 0 && risk < 1) {
          const double v = (std::min)(2 * risk, (1 + risk) / 2);
          alt(1, 0) = std::log(v / (1 - v));
          const double intercept = std::log(risk / (v - risk));
          alt(2, 0) = intercept - std::log(target_bmd);
          cands.push_back(alt);
          if (alt(3, 0) >= 2) {
            alt(2, 0) = intercept - alt(3, 0) * std::log(target_bmd);
            cands.push_back(alt);
          }
        }
      }
    }
    for (const auto &cand : cands) {
      std::list<Eigen::MatrixXd> t1 =
          fit_profileLogic<LL, PR>(M, cand, isExtra, target_bmd, BMR, 10000, nlopt::LN_COBYLA);
      accept_if_better(t1);
    }

    if (use_second_opinion) {
      // Polish from the best COBYLA point (or warm-start if COBYLA failed) with SLSQP
      Eigen::MatrixXd retry_start = found_valid ? cur_parms : cands.front();
      std::list<Eigen::MatrixXd> t2 =
          fit_profileLogic<LL, PR>(M, retry_start, isExtra, target_bmd, BMR, 250, nlopt::LD_SLSQP);
      accept_if_better(t2);
    }

    return found_valid;
  };

  ret1 << MAP_LIKE, BMD, 666;
  CL.push_front(ret1);

  for (int direction : {-1, 1}) {
    const bool lower = direction < 0;
    parms = M->getEST();
    double dose = BMD;
    double last = round(1e4 * MAP_LIKE);
    for (int i = 0; i < (lower ? 500 : 200); ++i) {
      dose *= 1.0 + direction * BMDchange;
      if (lower ? dose <= 1e-8 : dose >= 2.5 * max_dose) break;
      if (!solve_profile_step(parms, fParms, dose, lower || robust, ret1)) break;

      // A better fit than the reference is not a likelihood cutoff. Keep
      // only increasing drops at the precision used by the CDF below.
      const double value = round(1e4 * ret1(0, 0));
      if (value < round(1e4 * MAP_LIKE)) break;
      if (value <= last) continue;
      last = value;
      if (lower)
        CL.push_front(ret1);
      else
        CL.push_back(ret1);
      if (ret1(0, 0) - MAP_LIKE >= totalChange) break;
    }
  }

  // Take the lists and put them in one big
  // matrix to return.
  Eigen::MatrixXd returnMat(CL.size(), 3);
  int ii = 0;
  for (Eigen::MatrixXd it : CL) {
    returnMat.row(ii) = it.transpose();
    ii++;
  }
  // Rcpp::Rcout << returnMat << endl;
  returnMat.col(0).array() = round(round(1e4 * returnMat.col(0).array()) - round(1e4 * MAP_LIKE)) /
                             1e4;  // round it to be within the optimizers tol

  return returnMat;
}

#endif
