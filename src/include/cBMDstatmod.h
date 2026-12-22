// File: cBMDstatmod.h
// Purpose: Creates a basic statistical model class
//          that is a BMD statistical model. This class provides
//          all of the information necessary to compute a benchmark dose
//          for continuous data
// Creator: Matt Wheeler
// Date   : 4/19/2018
// Changes:
//

#include "cmodeldefs.h"
#include "statmod.h"

#pragma once
#ifndef cBMDstatmodH
#  define cBMDstatmodH

#  include <cmath>
#  ifdef R_COMPILATION
// necessary things to run in R
#    include <RcppEigen.h>
#    include <RcppGSL.h>
#  else
#    include <Eigen/Dense>
#  endif

#  include <iostream>
#  include <limits>
#  include <list>
#  include <nlopt.hpp>

using namespace std;

template <class LL, class PR>
class cBMDModel : public statModel<LL, PR> {
 public:
  cBMDModel(LL t_L, PR t_PR, std::vector<bool> b_fixed, std::vector<double> d_fixed, bool I)
      : statModel<LL, PR>(t_L, t_PR, b_fixed, d_fixed), isInc(I) {};

  bool isIncreasing() { return isInc; }

  bool hasWideVarianceParam() const override { return true; }

  int type_of_profile(contbmd TYPE) { return this->log_likelihood.type_of_profile(TYPE); };

  int parameter_to_remove(contbmd TYPE) { return this->log_likelihood.parameter_to_remove(TYPE); };

  ////////////////////////////////////////////////////////////////////
  // BASIC BMD MANIPULATIONS
  double returnBMD(contbmd BMDType, double BMRF, double advP) {
    return returnBMD(this->theta, BMDType, BMRF, advP);
  };
  double returnBMD(Eigen::MatrixXd theta, contbmd BMDType, double BMRF, double advP);
  ////////////////////////////////////////////////////////////////////

  ////////////////////////////////////////////////////////////////////
  double equality_constraint(
      Eigen::MatrixXd theta, double *grad, contbmd BMDType, double BMD, double BMRF, double advP
  );

  ////////////////////////////////////////////////////////////////////
  //
  //
  //
  ////////////////////////////////////////////////////////////////////
  Eigen::MatrixXd starting_value(
      Eigen::MatrixXd theta, contbmd BMDType, double BMD, double BMRF, bool isInc, double tail_prob,
      std::vector<double> lb, std::vector<double> ub
  ) {
    return this->log_likelihood.starting_value(theta, BMDType, BMD, BMRF, isInc, tail_prob, lb, ub);
  };

  std::vector<double> bound_fix(
      std::vector<double> x, contbmd BMDType, double BMRF, double tail_prob, double BMD, bool isInc
  );

 private:
  bool isInc;
};
//////////////////////////
template <class A, class B>
struct c_optimInfo {
  cBMDModel<A, B> *sm;
  double cBMD;
  double BMR;
  contbmd BMDType;
  double add_info;
  bool isExtra;
  bool isInc;
};
////////////////////

////////////////////
template <class LL, class PR>
std::vector<double> cBMDModel<LL, PR>::bound_fix(
    std::vector<double> x, contbmd BMDType, double BMRF, double tail_prob, double BMD, bool isInc
) {
  switch (BMDType) {
    case CONTINUOUS_BMD_ABSOLUTE:
      return this->log_likelihood.bmd_start_absolute_clean(x, BMRF, BMD, isInc);
      break;
    case CONTINUOUS_BMD_STD_DEV:

      return this->log_likelihood.bmd_start_stddev_clean(x, BMRF, BMD, isInc);
      break;
    case CONTINUOUS_BMD_REL_DEV:
      return this->log_likelihood.bmd_start_reldev_clean(x, BMRF, BMD, isInc);
      break;
    case CONTINUOUS_BMD_POINT:
      return this->log_likelihood.bmd_start_point_clean(x, BMRF, BMD, isInc);
      break;
    case CONTINUOUS_BMD_EXTRA:
      return this->log_likelihood.bmd_start_extra_clean(x, BMRF, BMD, isInc);
      break;
    case CONTINUOUS_BMD_HYBRID_EXTRA:
      return this->log_likelihood.bmd_start_hybrid_extra_clean(x, BMRF, BMD, isInc, tail_prob);
      break;
    default:
      return x;
      break;
  }
}
/*
 *Function: double equality_constraint(Eigen::MatrixXd theta, double *grad, double BMD, double BMRF,
 *double advP); Purpose : Give the current value of the inequality constraint Output: Double that
 *describes the current value of the inequality
 */
template <class LL, class PR>
double cBMDModel<LL, PR>::equality_constraint(
    Eigen::MatrixXd theta, double *grad, contbmd BMDType, double BMD, double BMRF, double advP
) {
  // set all the fixed parameters to their value
  for (int i = 0; i < this->isFixed.size(); i++) {
    if (this->isFixed[i]) {
      theta(i, 0) = this->fixedV[i];
    }
  }

  if (grad != NULL) {
    Eigen::MatrixXd GRAD =
        this->log_likelihood.eqConst_gradient(theta, BMDType, BMD, BMRF, isInc, advP);
    for (int i = 0; i < theta.rows(); i++) grad[i] = GRAD(i, 0);
  }
  double returnV = 0.0;
  switch (BMDType) {
    case CONTINUOUS_BMD_ABSOLUTE:
      returnV = this->log_likelihood.bmd_absolute_bound(theta, BMD, BMRF, isInc);
      break;
    case CONTINUOUS_BMD_STD_DEV:
      returnV = this->log_likelihood.bmd_stdev_bound(theta, BMD, BMRF, isInc);
      break;
    case CONTINUOUS_BMD_REL_DEV:
      returnV = this->log_likelihood.bmd_reldev_bound(theta, BMD, BMRF, isInc);
      break;
    case CONTINUOUS_BMD_POINT:
      returnV = this->log_likelihood.bmd_point_bound(theta, BMD, BMRF, isInc);
      break;
    case CONTINUOUS_BMD_EXTRA:
      returnV = this->log_likelihood.bmd_extra_bound(theta, BMD, BMRF, isInc);
      break;
    case CONTINUOUS_BMD_HYBRID_EXTRA:
      returnV = this->log_likelihood.bmd_hybrid_extra_bound(theta, BMD, BMRF, isInc, advP);
      break;
    default:
      break;
  }

  return returnV;
}

/*
 * Function: double returnBMD(Eigen::MatrixXd theta, contbmd BMDType, double BMRF);
 * Purpose: Depending on the type of BMD needed BMDType, the
 * appropriate BMD calculation algorithm is called given the parameters theta.
 *
 * Output: Returns the BMD of the given BMDtype. Returns a -1.0 BMD if the
 * BMDType is not defined
 */
template <class LL, class PR>
double cBMDModel<LL, PR>::returnBMD(
    Eigen::MatrixXd theta, contbmd BMDType, double BMRF, double advP
) {
  // set all the fixed parameters to their value
  for (int i = 0; i < this->isFixed.size(); i++) {
    if (this->isFixed[i]) {
      theta(i, 0) = this->fixedV[i];
    }
  }

  double returnV = 0.0;

  switch (BMDType) {
    case CONTINUOUS_BMD_ABSOLUTE:
      returnV = this->log_likelihood.bmd_absolute(theta, BMRF, isInc);
      break;
    case CONTINUOUS_BMD_STD_DEV:
      returnV = this->log_likelihood.bmd_stdev(theta, BMRF, isInc);
      break;
    case CONTINUOUS_BMD_REL_DEV:
      returnV = this->log_likelihood.bmd_reldev(theta, BMRF, isInc);
      break;
    case CONTINUOUS_BMD_POINT:
      returnV = this->log_likelihood.bmd_point(theta, BMRF, isInc);
      break;
    case CONTINUOUS_BMD_EXTRA:
      returnV = this->log_likelihood.bmd_extra(theta, BMRF, isInc);
      break;
    case CONTINUOUS_BMD_HYBRID_EXTRA:
      returnV = this->log_likelihood.bmd_hybrid_extra(theta, BMRF, isInc, advP);
      break;
    default:
      break;
  }

  return returnV;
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
double cequality_constraint(unsigned n, const double *b, double *grad, void *data) {
  c_optimInfo<LL, PR> *model = (c_optimInfo<LL, PR> *)data;
  Eigen::MatrixXd theta(n, 1);
  ////
  for (int i = 0; i < n; i++) theta(i, 0) = b[i];  // matrix copy
  ////

  // for the continuous models they are all equality constraints
  // thus we call equality and let the class cBMDstatmod figure out
  // what the equality constraint is
  return model->sm->equality_constraint(
      theta, grad, model->BMDType, model->cBMD, model->BMR, model->add_info
  );
}

/***************************************************************************************
cfindMAX_W_EQUALITY
Purpose: Does the necessary compuation to find the constraints
of the model given some set of equality constraints.
Input:
cBMDModel<LL, PR> *M - Pointer to a continous BMD model with likelihood LL, and Prior PR
Eigen::MatrixXd      - Starting values that will be fed into an aditional starting value
                       algorithm to start the optimizer.
BMDType              - The BMD calculation type.
BMD		     - Current BMD necessary for the equality constraint
BMRF                 - BMRF that is defined by the type of BMD (i.e., BMDType)
isInc                - true if the curve is increasing, false otherwise.
tail_prob            - Used by the Hybrid approach only to define "adverse" response.
*************************************************************************************/
// findMaxW_EQUALITY <- for continuous bmd models
template <class LL, class PR>
optimizationResult cfindMAX_W_EQUALITY(
    cBMDModel<LL, PR> *M, Eigen::MatrixXd start, contbmd BMDType, double BMD, double BMRF,
    bool isInc, double tail_prob, bool allow_slsqp
) {
  // cout << start << endl << endl;
  int opt_iter = 0;  // try several different optimization methods
                     // opt_iter starts of
  bool good_opt = false;
  bool good_opt2 = true;
  optimizationResult oR;
  double minf, minf2;
  nlopt::result result, result2;
  std::vector<double> x(start.rows());
  ///////////////////////////////////////////////////////////
  Eigen::MatrixXd temp_data = M->parmLB();
  std::vector<double> lb(M->nParms());
  for (int i = 0; i < M->nParms(); i++) lb[i] = temp_data(i, 0);
  temp_data = M->parmUB();
  std::vector<double> ub(M->nParms());
  for (int i = 0; i < M->nParms(); i++) ub[i] = temp_data(i, 0);

  ///////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////
  start = M->starting_value(start, BMDType, BMD, BMRF, isInc, tail_prob, lb, ub);
  ///////////////////////////////////////////////////////////
  // cout << "equality start" << start << endl;

  for (int i = 0; i < x.size(); i++) {
    x[i] = start(i, 0);
  }

  ///////////////////////////////////////////////////////////////////////////////
  c_optimInfo<LL, PR> info;
  info.BMR = BMRF;
  info.cBMD = BMD;
  info.sm = M;
  info.BMDType = BMDType;
  info.add_info = tail_prob;
  ///////////////////////////////////////////////////////////////////////////////

  while (opt_iter < (allow_slsqp ? 3 : 2) && !good_opt) {
    const bool slsqp = opt_iter == 2;
    if (slsqp) x.assign(start.data(), start.data() + start.size());
    nlopt::opt opt(slsqp ? nlopt::LD_SLSQP : nlopt::LD_AUGLAG, M->nParms());
    nlopt::opt local_opt(nlopt::LD_LBFGS, M->nParms());  // BOBYQA
    nlopt::opt local_opt2(nlopt::LN_SBPLX, M->nParms());
    /////////////////////////////////////////////////////////
    local_opt.set_xtol_abs(5e-5);
    local_opt2.set_xtol_abs(5e-5);
    local_opt.set_initial_step(5e-5);
    local_opt2.set_initial_step(5e-5);
    local_opt.set_maxeval(10000);
    local_opt2.set_maxeval(10000);
    /////////////////////////////////////////////////////////
    local_opt.set_lower_bounds(lb);
    local_opt.set_upper_bounds(ub);
    local_opt2.set_lower_bounds(lb);
    local_opt2.set_upper_bounds(ub);

    if (opt_iter == 0)
      opt.set_local_optimizer((const nlopt::opt)local_opt);
    else if (!slsqp)
      opt.set_local_optimizer((const nlopt::opt)local_opt2);
    /////////////////////////////////////////////////////////
    opt.add_equality_constraint(cequality_constraint<LL, PR>, &info, 1e-4);
    opt.set_min_objective(neg_pen_likelihood<LL, PR>, M);
    opt.set_lower_bounds(lb);
    opt.set_upper_bounds(ub);
    opt.set_xtol_abs(slsqp ? 1e-9 : 5e-5);
    opt.set_maxeval(20000);
    ///////////////////////////////////////////////

    opt_iter++;               // iterate the optimization try counter
    result = nlopt::FAILURE;  // Avoid uninit var exception checking result after NLOPT exception
    try {
      result = opt.optimize(x, minf);
      good_opt = true;
    } catch (nlopt::roundoff_limited &exc) {
      good_opt = false;
      // cout << "Error Round off" << endl;
    } catch (nlopt::forced_stop &exc) {
      good_opt = false;
      // cout << "Error Forced stop" << endl;
    } catch (const std::invalid_argument &exc) {
      good_opt = false;
      //	cout << "SHIT!!" << endl;
    } catch (const std::exception &exc) {
      good_opt = false;
      // cout << "Exception!!" << endl;
    }
    if (result <= 0 || result >= nlopt::MAXEVAL_REACHED) good_opt = false;
  }
  /*
  Eigen::Map<Eigen::MatrixXd> z(x.data(), M->nParms(), 1);
  Eigen::Map<Eigen::MatrixXd> zz(x2.data(), M->nParms(), 1);

  if (minf2 <= minf) {

          x = x2;
          minf = minf2;
          result = result2;
          good_opt = good_opt2;
  }
  */
  if (good_opt) {                                             // if the opimization criteria worked
    Eigen::Map<Eigen::MatrixXd> d(x.data(), M->nParms(), 1);  // return values
    oR.result = result;
    oR.functionV = minf;
    oR.max_parms = d;
  } else {
    oR.result = result;
    oR.functionV = std::numeric_limits<double>::quiet_NaN();
    oR.max_parms = Eigen::MatrixXd::Zero(M->nParms(), 1);
  }

  return oR;
}

/////////////////////////////////////////////////////////////////
// Function: neg_pen_likelihood(unsigned n,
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
double neg_pen_likelihood_contbound(unsigned n, const double *b, double *grad, void *data) {
  c_optimInfo<LL, PR> *model = (c_optimInfo<LL, PR> *)data;
  //  model->sm->parameter_to_remove(model->BMDType);
  int p_remove = model->sm->parameter_to_remove(model->BMDType);
  //  int count = 0;
  //  //	double *tempgrad = new double[n + 1];
  //  std::vector<double> x(n + 1);  // add one to the number of parameters
  //                                 // LCO DEBUG ofstream file;
  //                                 // file.open("bmds.log", fstream::app);
  //  // file << " ***HELLO" __FUNCTION__ << " at line: " << __LINE__ << endl;
  //  // file.close();
  //  // copy over the extra
  //  for (int i = 0; i < n + 1; i++) {
  //    if (i != p_remove) {
  //      x[i] = b[count];
  //      count++;
  auto eval_reduced = [&](const std::vector<double> &b_vec) -> double {
    std::vector<double> x(n + 1, 0.0);
    int count = 0;
    for (int i = 0; i < static_cast<int>(n) + 1; i++) {
      if (i != p_remove) {
        x[i] = b_vec[count++];
      }
    }
    //  }
    //  count = 0;
    //
    //  x = model->sm->bound_fix(
    //      x, model->BMDType, model->BMR, model->add_info, model->cBMD, model->isInc
    //  );
    //  // cout << endl;
    //  // for (double b : x) cout << b << endl;
    //  // cout << endl;
    x = model->sm->bound_fix(
        x, model->BMDType, model->BMR, model->add_info, model->cBMD, model->isInc
    );

    //  Eigen::MatrixXd theta(x.size(), 1);
    Eigen::MatrixXd theta(n + 1, 1);
    for (int i = 0; i < static_cast<int>(n) + 1; i++) {
      theta(i, 0) = x[i];
    }
    return model->sm->negPenLike(theta);
  };

  std::vector<double> b_curr(b, b + n);
  double f0 = eval_reduced(b_curr);

  //  for (int i = 0; i < n + 1; i++) {
  //    theta(i, 0) = x[i];
  //  }
  //  // cout << model->sm->negPenLike(theta) << endl;
  if (grad) {  // if there is a gradient
               //    Eigen::MatrixXd mgrad = model->sm->gradient(theta);
    Eigen::MatrixXd lb_full = model->sm->parmLB();
    Eigen::MatrixXd ub_full = model->sm->parmUB();
    std::vector<double> lb(n), ub(n);
    int count = 0;
    for (int i = 0; i < static_cast<int>(n) + 1; i++) {
      if (i != p_remove) {
        lb[count] = lb_full(i, 0);
        ub[count] = ub_full(i, 0);
        count++;
      }
    }

    double mpres = std::pow(1.0e-16, 0.5);
    std::vector<double> b_pert = b_curr;

    //    for (int i = 0; i < n + 1; i++) {
    //      if (i != p_remove) {
    //        grad[count] = mgrad(i, 0);  // remove the
    //        count++;
    for (unsigned i = 0; i < n; i++) {
      double xi = b_curr[i];
      double h = (std::fabs(xi) > DBL_EPSILON) ? mpres * std::fabs(xi) : mpres;
      double temp = xi + h;
      h = temp - xi;

      bool can_plus = (xi + h <= ub[i]);
      bool can_minus = (xi - h >= lb[i]);

      if (can_plus && can_minus) {
        b_pert[i] = xi + h;
        double f1 = eval_reduced(b_pert);
        b_pert[i] = xi - h;
        double f2 = eval_reduced(b_pert);
        grad[i] = (f1 - f2) / (2.0 * h);
      } else if (can_plus) {
        b_pert[i] = xi + h;
        double f1 = eval_reduced(b_pert);
        grad[i] = (f1 - f0) / h;
      } else if (can_minus) {
        b_pert[i] = xi - h;
        double f2 = eval_reduced(b_pert);
        grad[i] = (f0 - f2) / h;
      } else {
        grad[i] = 0.0;
      }
      b_pert[i] = xi;
    }
  }
  //	delete tempgrad;

  //  return model->sm->negPenLike(theta);
  return f0;
}

/***************************************************************************************
cfindMAX_W_BOUND
Purpose: Does the necessary compuation to find the constraints
of the model given that the BMD is computed based upon the bound of the BMD
Input:
cBMDModel<LL, PR> *M - Pointer to a continous BMD model with likelihood LL, and Prior PR
Eigen::MatrixXd      - Starting values that will be fed into an aditional starting value
algorithm to start the optimizer.
BMDType              - The BMD calculation type.
BMD		     - Current BMD necessary for the equality constraint
BMRF                 - BMRF that is defined by the type of BMD (i.e., BMDType)
isInc                - true if the curve is increasing, false otherwise.
tail_prob            - Used by the Hybrid approach only to define "adverse" response.
*************************************************************************************/
// findMaxW_EQUALITY <- for continuous bmd models
template <class LL, class PR>
optimizationResult cfindMAX_W_BOUND(
    cBMDModel<LL, PR> *M, Eigen::MatrixXd start, contbmd BMDType, double BMD, double BMRF,
    bool isInc, double tail_prob
) {
  optimizationResult oR;
  double minf = 0;
  nlopt::result result = nlopt::FAILURE;
  int vecSize = start.rows() - 1;
  std::vector<double> x(vecSize);  // drop the number of parameters by 1
  std::vector<double> lb(vecSize);
  std::vector<double> ub(vecSize);
  Eigen::MatrixXd datal = M->parmLB();
  Eigen::MatrixXd datau = M->parmUB();
  int count = 0;
  ///////////////////////////////////////////////////////////////////////////////
  // remove the extra parameter from the list
  ///////////////////////////////////////////////////////////////////////////////
  int p_remove = M->parameter_to_remove(BMDType);
  for (int i = 0; i < M->nParms(); i++) {
    if (i != p_remove) {
      lb[count] = datal(i, 0);
      ub[count] = datau(i, 0);
      double temp = start(i, 0);
      if (temp < lb[count])
        temp = lb[count];
      else if (temp > ub[count])
        temp = ub[count];
      x[count] = temp;
      count++;
    }  // end if
  }  // end for

  ///////////////////////////////////////////////////////////////////////////////
  c_optimInfo<LL, PR> info;
  info.BMR = BMRF;
  info.cBMD = BMD;
  info.isInc = isInc;
  info.sm = M;
  info.BMDType = BMDType;
  info.add_info = tail_prob;

  bool good_opt = false;
  int opt_iter = 0;
  //////////////////////////////////////////////////////////////////////////////
  nlopt::opt opt2(nlopt::LD_LBFGS, vecSize);
  opt2.set_initial_step(1e-5);
  opt2.set_min_objective(neg_pen_likelihood_contbound<LL, PR>, &info);
  opt2.set_lower_bounds(lb);
  opt2.set_upper_bounds(ub);
  opt2.set_xtol_abs(1e-7);
  opt2.set_xtol_rel(1e-7);
  opt2.set_maxeval(20000);
  //////////////////////////////////////////////////////////////////////////////
  nlopt::opt opt(nlopt::LN_BOBYQA, vecSize);
  opt.set_initial_step(1e-5);
  opt.set_min_objective(neg_pen_likelihood_contbound<LL, PR>, &info);
  opt.set_lower_bounds(lb);
  opt.set_upper_bounds(ub);
  opt.set_xtol_abs(1e-7);
  opt.set_xtol_rel(1e-7);
  opt.set_maxeval(20000);

  nlopt::opt opt3(nlopt::LN_SBPLX, vecSize);
  opt3.set_initial_step(1e-5);
  opt3.set_min_objective(neg_pen_likelihood_contbound<LL, PR>, &info);
  opt3.set_lower_bounds(lb);
  opt3.set_upper_bounds(ub);
  opt3.set_xtol_abs(1e-7);
  opt3.set_xtol_rel(1e-7);
  opt3.set_maxeval(20000);
  ///////////////////////////////////////////////////////////////////////////////

  while (!good_opt && opt_iter <= 2) {
    try {
      switch (opt_iter) {
        case 0:
          opt_iter++;
          result = opt2.optimize(x, minf);  // fastest algorithm first
          break;
        case 1:
          opt_iter++;
          result = opt3.optimize(x, minf);  // second fastest algorithm next
          break;
        default:
          opt_iter++;
          result = opt.optimize(x, minf);  // most stable one third -- but slower
      }
      // file << "result= " << result << ", minf= " << minf << endl;
      // flush(file);
      good_opt = true;
      // opt_iter++;
    } catch (nlopt::roundoff_limited &exc) {
      good_opt = false;
      DEBUG_LOG(file, "opt_iter= " << opt_iter << ", error: roundoff_limited");
      //	cout << "Error Round off" << endl;
    } catch (nlopt::forced_stop &exc) {
      good_opt = false;
      DEBUG_LOG(file, "opt_iter= " << opt_iter << ", error: roundoff_limited");
      //	cout << "Error Forced stop" << endl;
    } catch (const std::invalid_argument &exc) {
      good_opt = false;
      DEBUG_LOG(file, "opt_iter= " << opt_iter << ", error: invalid arg: " << exc.what());
    } catch (const std::exception &exc) {
      good_opt = false;
      DEBUG_LOG(file, "opt_iter= " << opt_iter << ", general error: " << exc.what());
      // cout << "Exception!!" << endl;
    }
    if (result >= 5) {  // Either 5 =
      good_opt = false;
    }
    DEBUG_LOG(
        file, "\topt_iter= " << opt_iter << ", result= " << result << ", minf= " << minf
                             << ", good_opt= " << good_opt
    );
  }
  std::vector<double> xxx(x.size() + 1);
  count = 0;
  for (int i = 0; i < M->nParms(); i++) {
    if (i != p_remove) {
      xxx[i] = x[count];
      count++;
    }
  }

  if (good_opt) {  // if the opimization criteria worked
    x = M->bound_fix(xxx, BMDType, BMRF, tail_prob, BMD, isInc);
    Eigen::Map<Eigen::MatrixXd> d(x.data(), M->nParms(), 1);  // return values
    oR.result = result;
    oR.functionV = minf;
    oR.max_parms = d;
  } else {
    oR.result = result;
    oR.functionV = std::numeric_limits<double>::quiet_NaN();
    oR.max_parms = Eigen::MatrixXd::Zero(M->nParms(), 1);
  }

  DEBUG_CLOSE_LOG(file);

  return oR;
}

///////////////////////////////////////////////////////////////////////////////
// Follow both sides of the continuous profile. Return an improved starting
// point in better if a constrained fit beats the unconstrained estimate.
template <class LL, class PR>
Eigen::MatrixXd profile_cBMDNC(
    cBMDModel<LL, PR> *M, contbmd BMDType, const double BMD, const double BMRF,
    const double tail_prob, const double BMDchange, const double target, bool isIncreasing,
    bool refine_profile, Eigen::MatrixXd &better, int max_steps
) {
  const double totalChange = target + 0.05;  // continue slightly past the requested limit
  Eigen::MatrixXd parms = M->getEST();
  Eigen::MatrixXd result(3, 1);
  optimizationResult oR;

  double MAP_LIKE = M->negPenLike(parms);
  double best_like = MAP_LIKE;
  std::list<Eigen::MatrixXd> CL;

  // Helper lambda to run a profile step from the current warm-start plus
  // boundary/interior multi-start candidates so the optimizer does not remain
  // trapped on a suboptimal local branch (e.g., power parameter d = 1 vs 18).
  auto solve_profile_step = [&](const Eigen::MatrixXd &warm_start,
                                double cand_bmd) -> optimizationResult {
    std::vector<Eigen::MatrixXd> candidates;
    candidates.push_back(warm_start);
    candidates.push_back(M->getEST());

    Eigen::MatrixXd lb = M->parmLB();
    Eigen::MatrixXd ub = M->parmUB();
    int p_remove = M->parameter_to_remove(BMDType);

    for (int j = 0; j < M->nParms(); j++) {
      if (j == p_remove || M->isFixed[j]) continue;
      // if (std::isfinite(lb(j, 0)) && std::isfinite(ub(j, 0)) && ub(j, 0) > lb(j, 0)) {
      if (lb(j, 0) == 1.0 && ub(j, 0) == 18.0) {
        Eigen::MatrixXd cand_lo = warm_start;
        cand_lo(j, 0) = lb(j, 0);
        candidates.push_back(cand_lo);

        Eigen::MatrixXd cand_hi = warm_start;
        cand_hi(j, 0) = ub(j, 0);
        candidates.push_back(cand_hi);
      }
    }

    optimizationResult best_res;
    best_res.result = nlopt::FAILURE;
    best_res.functionV = std::numeric_limits<double>::quiet_NaN();
    best_res.max_parms = Eigen::MatrixXd::Zero(M->nParms(), 1);

    for (const auto &cand : candidates) {
      optimizationResult cur =
          (M->type_of_profile(BMDType) == PROFILE_EQUALITY)
              ? cfindMAX_W_EQUALITY<LL, PR>(
                    M, cand, BMDType, cand_bmd, BMRF, isIncreasing, tail_prob, refine_profile
                )
              : cfindMAX_W_BOUND<LL, PR>(M, cand, BMDType, cand_bmd, BMRF, isIncreasing, tail_prob);
      if (cur.result <= 0 || cur.result >= nlopt::MAXEVAL_REACHED ||
          !std::isfinite(cur.functionV) || !cur.max_parms.allFinite() ||
          (cur.max_parms.array() < lb.array()).any() ||
          (cur.max_parms.array() > ub.array()).any()) {
        continue;
      }
      // Check the reconstructed parameters against the same tolerance as NLopt.
      const double residual =
          M->equality_constraint(cur.max_parms, nullptr, BMDType, cand_bmd, BMRF, tail_prob);
      if (!std::isfinite(residual) || std::abs(residual) > 1e-4) continue;
      cur.functionV = M->negPenLike(cur.max_parms);
      if (std::isfinite(cur.functionV) &&
          (!std::isfinite(best_res.functionV) || cur.functionV < best_res.functionV)) {
        best_res = cur;
      }
    }
    // Keep the best feasible restart point from either side of the profile.
    if (refine_profile && best_res.functionV < best_like - 1e-6) {
      best_like = best_res.functionV;
      better = best_res.max_parms;
    }
    return best_res;
  };

  result << MAP_LIKE, BMD, 666;
  CL.push_back(result);
  const auto center = CL.begin();
  auto walk = [&](int direction, double step, int steps) {
    parms = M->getEST();
    double dose = BMD;
    double drop = 0;
    auto append = [&](const Eigen::MatrixXd &point) {
      if (direction < 0)
        CL.push_front(point);
      else
        CL.push_back(point);
    };

    for (int i = 0; i < steps && std::abs(drop) < totalChange; ++i) {
      const double next = dose * (1 + direction * step);
      if (!std::isfinite(next) || next == dose) break;
      oR = solve_profile_step(parms, next);
      const double next_drop = oR.functionV - MAP_LIKE;
      if (!std::isfinite(next_drop)) break;

      // Refine the bracket using the nearby fit before converting to probabilities.
      if (refine_profile && !better.size() && drop < target && next_drop > target) {
        double inside = dose, outside = next;
        bool refined = false;
        for (int j = 0; j < 24; ++j) {
          const double mid = (inside + outside) / 2;
          if (mid == inside || mid == outside) break;
          auto trial = solve_profile_step(parms, mid);
          const double error = trial.functionV - MAP_LIKE - target;
          if (better.size()) return false;
          if (!std::isfinite(error)) break;
          if (std::abs(error) < 1e-5 || j == 23) {
            if (std::abs(error) > 1e-3) break;
            result << trial.functionV, mid, trial.result;
            append(result);
            refined = true;
            break;
          }
          parms = trial.max_parms;
          if (error < 0)
            inside = mid;
          else
            outside = mid;
        }
        if (!refined) return false;
      }

      result << oR.functionV, next, oR.result;
      append(result);
      dose = next;
      drop = next_drop;
      parms = oR.max_parms;
    }
    return true;
  };

  if (!walk(-1, BMDchange, max_steps)) return Eigen::MatrixXd(0, 3);
  // Retry upper refinement without discarding a completed lower profile.
  double upper_step = BMDchange;
  while (!walk(1, upper_step, max_steps)) {
    if (better.size() || CL.front()(0, 0) - MAP_LIKE < target) return Eigen::MatrixXd(0, 3);
    if (max_steps >= 1200) break;
    CL.erase(std::next(center), CL.end());
    upper_step *= 0.5;
    max_steps *= 2;
  }

  // Take the lists and put them in one big
  // matrix to return.
  Eigen::MatrixXd returnMat(CL.size(), 3);
  int ii = 0;
  for (Eigen::MatrixXd it : CL) {
    returnMat.row(ii) = it.transpose();
    ii++;
  }

  returnMat.col(0).array() = round(round(1e4 * returnMat.col(0).array()) - round(1e4 * MAP_LIKE)) /
                             1e4;  // round it to be within the optimizers tol

  if (refine_profile) {
    // Never turn a negative drop into an extreme tail probability.
    if (returnMat.col(0).minCoeff() < -1e-4) return Eigen::MatrixXd(0, 3);
    returnMat.col(0) = returnMat.col(0).cwiseMax(0.0);
  }
  return returnMat;
}

#endif
