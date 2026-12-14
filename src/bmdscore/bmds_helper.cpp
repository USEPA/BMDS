#ifdef WIN32
#  include "pch.h"
#else
#  include "stdafx.h"
#endif
#include <math.h>
#include <stdio.h>

#include <algorithm>
#include <ctime>
#include <iomanip>
#include <numeric>
// #include <cmath>
#include <chrono>
#include <limits>
#include <map>
#include <nlopt.hpp>
#include <set>
#include <stdexcept>

#include "analysis_of_deviance.h"
#include "bmds_helper.h"
#include "functional_generalized.h"

// calendar versioning; see https://peps.python.org/pep-0440/#pre-releases
std::string BMDS_VERSION = "26.1";

long stableLoudSeed(long baseSeed, int model, int dist, int chain) {
  // Keep model-specific LOUD draws stable when the model-average set changes.
  unsigned long long x = static_cast<unsigned long long>(baseSeed);
  x += 0x9e3779b97f4a7c15ULL;
  x ^= (static_cast<unsigned long long>(model) + 0x9e3779b97f4a7c15ULL + (x << 6) + (x >> 2));
  x ^= (static_cast<unsigned long long>(dist) + 0xbf58476d1ce4e5b9ULL + (x << 6) + (x >> 2));
  x ^= (static_cast<unsigned long long>(chain) + 0x94d049bb133111ebULL + (x << 6) + (x >> 2));
  x ^= x >> 30;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 27;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 31;
  return static_cast<long>((x % 2147483646ULL) + 1ULL);
}

long stableContinuousLoudSeed(long baseSeed, int model, int dist, int chain) {
  return stableLoudSeed(baseSeed, model, dist, chain);
}

double python_dichotomous_model_result::getSRAtDose(double targetDose, std::vector<double> doses) {
  std::vector<double> diff;
  double absDiff = DBL_MAX;
  double srVal = BMDS_MISSING;
  if (!bmdsRes.validResult || doses.size() != gof.residual.size()) {
    return BMDS_MISSING;
  }
  for (int i = 0; i < doses.size(); i++) {
    diff.push_back(abs(targetDose - doses[i]));
  }
  int minIndex =
      std::distance(std::begin(diff), std::min_element(std::begin(diff), std::end(diff)));

  return gof.residual[minIndex];
}

int checkForBoundedParms(
    int nparms, double *parms, double *lowerBound, double *upperBound, struct BMDS_results *BMDSres
) {
  // First find number of bounded parms
  int bounded = 0;
  BMDSres->bounded.clear();
  for (int i = 0; i < nparms; i++) {
    BMDSres->bounded.push_back(false);
    // 5*i+4 is location of min in prior array
    // 5*i+5 is location of max in prior array
    if (fabs(parms[i] - lowerBound[i]) < BMDS_EPS || fabs(parms[i] - upperBound[i]) < BMDS_EPS) {
      bounded++;
      BMDSres->bounded[i] = true;
    }
  }
  return bounded;
}

void calcDichoAIC(
    struct dichotomous_analysis *anal, struct dichotomous_model_result *res,
    struct BMDS_results *BMDSres, bool countAllParmsOnBoundary
) {
  bool freqModel = anal->prior[0] == 0;

  //  // First find number of bounded parms
  // int bounded = checkForBoundedParms(anal->parms, res->parms, anal->prior, BMDSres);

  double *lowerBound = (double *)malloc(anal->parms * sizeof(double));
  double *upperBound = (double *)malloc(anal->parms * sizeof(double));

  // copy prior values
  for (int i = 0; i < anal->parms; i++) {
    lowerBound[i] = anal->prior[3 * anal->parms + i];
    upperBound[i] = anal->prior[4 * anal->parms + i];
  }

  // scale priors as needed
  rescale_dichoParms(anal->model, lowerBound);
  rescale_dichoParms(anal->model, upperBound);

  int bounded = checkForBoundedParms(anal->parms, res->parms, lowerBound, upperBound, BMDSres);

  double estParmCount = anal->parms;

  if (!countAllParmsOnBoundary) {
    estParmCount -= bounded;
  }

  // if freq then model_df should be rounded to nearest whole number
  if (freqModel) estParmCount = round(estParmCount);
  BMDSres->AIC = 2 * (res->max + estParmCount);

  free(lowerBound);
  free(upperBound);
}

void calcContAIC(
    struct continuous_analysis *anal, struct continuous_model_result *res,
    struct BMDS_results *BMDSres, bool countAllParmsOnBoundary
) {
  bool freqModel = anal->prior[0] == 0;

  // First find number of bounded parms
  double *lowerBound = (double *)malloc(anal->parms * sizeof(double));
  double *upperBound = (double *)malloc(anal->parms * sizeof(double));

  // copy prior values
  for (int i = 0; i < anal->parms; i++) {
    lowerBound[i] = anal->prior[3 * anal->parms + i];
    upperBound[i] = anal->prior[4 * anal->parms + i];
  }
  // scale priors as needed
  rescale_contParms(anal->model, anal->parms, lowerBound);
  rescale_contParms(anal->model, anal->parms, upperBound);
  // rescale_contParms(anal, lowerBound);
  // rescale_contParms(anal, upperBound);

  if (anal->model == cont_model::exp_3) {
    for (int i = 2; i < anal->parms - 1; i++) {
      lowerBound[i] = lowerBound[i + 1];
      upperBound[i] = upperBound[i + 1];
    }
  }
  int bounded = checkForBoundedParms(res->nparms, res->parms, lowerBound, upperBound, BMDSres);

  double estParmCount = res->model_df;
  if (!countAllParmsOnBoundary) {
    estParmCount -= bounded;
  }
  // if freq then model_df should be rounded to nearest whole number
  if (freqModel) estParmCount = round(estParmCount);

  BMDSres->AIC = 2 * (res->max + estParmCount);

  free(lowerBound);
  free(upperBound);
}

double calcNestedAIC(double fitted_LL, double fitted_df, double red_df) {
  double AIC;
  AIC = -2 * fitted_LL + 2 * (1.0 + red_df - fitted_df);

  return AIC;
}

// This finds quantile values from cdf
double findQuantileVals(double *quant, double *val, int arrSize, double target) {
  double retVal = BMDS_MISSING;

  for (int i = 0; i < arrSize; i++) {
    if (fabs(quant[i] - target) < BMDS_EPS && std::isfinite(val[i])) {
      // exact match
      retVal = val[i];
      break;
    } else if (quant[i] > target && i > 0) {
      // linear interpolation
      retVal = val[i - 1] +
               ((val[i] - val[i - 1]) / (quant[i] - quant[i - 1])) * (target - quant[i - 1]);
      break;
    }
  }
  return retVal;
}

// This finds quantile values from dataset. It assumes data has already been sorted.
double findQuantileVals(std::vector<double> data, double q) {
  // quantile q must be between 0 and 1
  if (q < 0.0 || q > 1.0) {
    std::cout << "invalid quantile" << std::endl;
    return BMDS_MISSING;
  }

  int n = data.size();
  if (n == 0) {
    return BMDS_MISSING;
  }
  // use linear interpolation if needed
  double index = q * (n - 1);
  int lower = static_cast<int>(std::floor(index));
  int upper = static_cast<int>(std::ceil(index));
  double weight = index - lower;

  if (lower == upper) {
    return data[lower];
  } else {
    return data[lower] * (1.0 - weight) + data[upper] * weight;
  }
}

bool isValidBmdscoreValue(double value) { return std::isfinite(value) && value != BMDS_MISSING; }

void filterFiniteAndSort(std::vector<double> *data) {
  data->erase(
      std::remove_if(
          data->begin(), data->end(),
          [](const double &value) { return !isValidBmdscoreValue(value); }
      ),
      data->end()
  );
  std::sort(data->begin(), data->end());
}

bool hasFiniteBmdAndParms(const fitResult *fitRes, int row) {
  if (!isValidBmdscoreValue(fitRes->BMD(row))) {
    return false;
  }
  for (int col = 0; col < fitRes->parms.cols(); col++) {
    if (!isValidBmdscoreValue(fitRes->parms(row, col))) {
      return false;
    }
  }
  return true;
}

Eigen::Index countInvalidBmdParmRows(const fitResult *fitRes) {
  Eigen::Index invalid_count = 0;
  for (int row = 0; row < fitRes->BMD.size(); row++) {
    if (!hasFiniteBmdAndParms(fitRes, row)) {
      invalid_count++;
    }
  }
  return invalid_count;
}

bool hasEnoughAlignedBmdParmDraws(const fitResult *fitRes, int samples, int chains) {
  if (chains <= 1) {
    return true;
  }
  if (samples <= 0 || fitRes->BMD.size() != samples * chains) {
    return false;
  }
  int aligned_draws = 0;
  for (int draw = 0; draw < samples; draw++) {
    bool valid = true;
    for (int chain = 0; chain < chains; chain++) {
      if (!hasFiniteBmdAndParms(fitRes, chain * samples + draw)) {
        valid = false;
        break;
      }
    }
    if (valid && ++aligned_draws >= 4) {
      return true;
    }
  }
  return false;
}

void markBmdRowsInvalidWhenParmsInvalid(fitResult *fitRes) {
  for (int row = 0; row < fitRes->BMD.size(); row++) {
    if (!hasFiniteBmdAndParms(fitRes, row)) {
      fitRes->BMD(row) = BMDS_MISSING;
    }
  }
}

void rescaleBmdDraws(Eigen::VectorXd *bmd, double scale) {
  for (int row = 0; row < bmd->size(); row++) {
    if (isValidBmdscoreValue((*bmd)(row))) {
      (*bmd)(row) *= scale;
    } else {
      (*bmd)(row) = BMDS_MISSING;
    }
  }
}

void collect_dicho_bmd_values(
    struct dichotomous_analysis *anal, struct dichotomous_model_result *res,
    struct BMDS_results *BMDSres, bool countAllParmsOnBoundary
) {
  int distSize = res->dist_numE * 2;

  double *quant = (double *)malloc(distSize / 2 * sizeof(double));
  double *val = (double *)malloc(distSize / 2 * sizeof(double));

  for (int i = 0; i < distSize / 2; i++) {
    val[i] = res->bmd_dist[i];
  }
  for (int i = distSize / 2; i < distSize; i++) {
    quant[i - distSize / 2] = res->bmd_dist[i];
  }

  // calcDichoAIC(anal, res, BMDSres, countAllParmsOnBoundary);
  BMDSres->BMD = findQuantileVals(quant, val, distSize / 2, 0.50);
  BMDSres->BMDL = findQuantileVals(quant, val, distSize / 2, anal->alpha);
  BMDSres->BMDU = findQuantileVals(quant, val, distSize / 2, 1.0 - anal->alpha);

  free(quant);
  free(val);
}

void collect_dichoMA_bmd_values(
    struct dichotomousMA_analysis *anal, struct dichotomousMA_result *res,
    struct BMDSMA_results *BMDSres, double alpha
) {
  int distSize = res->dist_numE * 2;

  double *quantMA = (double *)malloc(distSize / 2 * sizeof(double));
  double *valMA = (double *)malloc(distSize / 2 * sizeof(double));

  for (int i = 0; i < distSize / 2; i++) {
    valMA[i] = res->bmd_dist[i];
  }
  for (int i = distSize / 2; i < distSize; i++) {
    quantMA[i - distSize / 2] = res->bmd_dist[i];
  }

  //  calculate MA quantiles
  BMDSres->BMD_MA = findQuantileVals(quantMA, valMA, distSize / 2, 0.50);
  BMDSres->BMDL_MA = findQuantileVals(quantMA, valMA, distSize / 2, alpha);
  BMDSres->BMDU_MA = findQuantileVals(quantMA, valMA, distSize / 2, 1.0 - alpha);

  // calculate individual model quantiles
  for (int j = 0; j < anal->nmodels; j++) {
    for (int i = 0; i < distSize / 2; i++) {
      valMA[i] = res->models[j]->bmd_dist[i];
    }
    for (int i = distSize / 2; i < distSize; i++) {
      quantMA[i - distSize / 2] = res->models[j]->bmd_dist[i];
    }
    BMDSres->BMD[j] = findQuantileVals(quantMA, valMA, distSize / 2, 0.50);
    BMDSres->BMDL[j] = findQuantileVals(quantMA, valMA, distSize / 2, alpha);
    BMDSres->BMDU[j] = findQuantileVals(quantMA, valMA, distSize / 2, 1.0 - alpha);
  }
  free(quantMA);
  free(valMA);
}

void collect_cont_bmd_values(
    struct continuous_analysis *anal, struct continuous_model_result *res,
    struct BMDS_results *BMDSres, bool countAllParmsOnBoundary
) {
  int distSize = res->dist_numE * 2;

  double *contVal = (double *)malloc(distSize / 2 * sizeof(double));
  double *contQuant = (double *)malloc(distSize / 2 * sizeof(double));

  for (int i = 0; i < distSize / 2; i++) {
    contVal[i] = res->bmd_dist[i];
  }

  for (int i = distSize / 2; i < distSize; i++) {
    contQuant[i - distSize / 2] = res->bmd_dist[i];
  }

  //  calcContAIC(anal, res, BMDSres, countAllParmsOnBoundary);
  BMDSres->BMD = findQuantileVals(contQuant, contVal, distSize / 2, 0.50);
  BMDSres->BMDL = findQuantileVals(contQuant, contVal, distSize / 2, anal->alpha);
  BMDSres->BMDU = findQuantileVals(contQuant, contVal, distSize / 2, 1.0 - anal->alpha);

  free(contVal);
  free(contQuant);
}

/*****************************************************************
 * DLgama - double log gamma
 *  input:
 *   X - double value
 *  Returns log(z-1)!
 *************************/
double DLgamma(double x) {
  double r, az, z, y, dl;
  if (x == 0) return 1;
  z = x;
  r = 12.0;
  az = 1.0;
  for (; z - r < 0; z++) az = az * z;
  y = z * z;
  dl = 0.91893853320467274 - z + (z - 0.5) * log(z) +
       z * (0.08333333333333333 * y + 0.0648322851140734) /
           (y * (y + 0.811320754825416) + 0.01752021563249146);
  dl = dl - log(az);
  return dl;
}

// calculate dichotomous log likelihood constant
double LogLik_Constant(std::vector<double> Y, std::vector<double> n_group) {
  double X, N, NX, con, xf, nf, nxf, val;

  con = 0;
  for (int i = 0; i < Y.size(); i++) {
    X = Y[i] + 1;
    N = n_group[i] + 1;
    NX = n_group[i] - Y[i] + 1;
    xf = exp(DLgamma(X));
    nf = exp(DLgamma(N));
    nxf = exp(DLgamma(NX));
    val = log(nf / (xf * nxf));
    con += val;
  }

  return con;
}

/*
 *  ************************************************************************
 *	    		    C math library
 * function ZEROIN - obtain a function zero within the given range
 *
 * Input
 *	double zeroin(ax,bx,tol, f,nparm, parm, gtol)
 *	double ax; 			Root will be sought for within
 *	double bx;  			a range [ax,bx]
 *	double (*f)(nparm, parm, double x, double gtol); Name of the function whose zero
 *					will be sought
 *	double tol;			Acceptable tolerance for the root value.
 *					May be specified as 0.0 to cause
 *					the program to find the root as
 *					accurate as possible
 *     int nparm                        length of parameter vector to f
 *     double parm[]                    vector of parameters to f
 *     double gtol                      additional scaler parameter to f
 *
 * Output
 *	Zeroin returns an estimate for the root with accuracy
 *	4*EPSILON*abs(x) + tol
 *
 * Algorithm
 *	G.Forsythe, M.Malcolm, C.Moler, Computer methods for mathematical
 *	computations. M., Mir, 1980, p.180 of the Russian edition
 *
 *	The function makes use of the bissection procedure combined with
 *	the linear or quadric inverse interpolation.
 *	At every step program operates on three abscissae - a, b, and c.
 *	b - the last and the best approximation to the root
 *	a - the last but one approximation
 *	c - the last but one or even earlier approximation than a that
 *		1) |f(b)| <= |f(c)|
 *		2) f(b) and f(c) have opposite signs, i.e. b and c confine the root
 *	At every step Zeroin selects one of the two new approximations, the
 *	former being obtained by the bissection procedure and the latter
 *	resulting in the interpolation (if a,b, and c are all different
 *	the quadric interpolation is utilized, otherwise the linear one).
 *	If the latter (i.e. obtained by the interpolation) point is
 *	reasonable (i.e. lies within the current interval [b,c] not being
 *	too close to the boundaries) it is accepted. The bissection result
 *	is used in the other case. Therefore, the range of uncertainty is
 *	ensured to be reduced at least by the factor 1.6
 *
 ************************************************************************
 */

double zeroin(
    double ax, double bx, double tol, double (*f)(int, double[], double, double), int nparm,
    double Parms[], double ck
)
/* ax        Left border | of the range */
/* bx        Right border | the root is sought*/
/* f	  Function under investigation */
/* nparm     number of parameters in Parms */
/* Parms     vector of parameters to pass to f */
/* tol       Acceptable tolerance for the root */
/* gtol      tolerance to pass to f */
// TODO: clean up comments after debugging is complete
{
  double a, b, c; /* Abscissae, descr. see above	*/
  double fa;      /* f(a)				*/
  double fb;      /* f(b)				*/
  double fc;      /* f(c)				*/

  std::cout << std::fixed << std::showpoint;
  std::cout << std::setprecision(15);

  a = ax;
  b = bx;
  fa = (*f)(nparm - 1, Parms, a, ck);
  fb = (*f)(nparm - 1, Parms, b, ck);
  c = a;
  fc = fa;

  for (;;) /* Main iteration loop	*/
  {
    double prev_step = b - a; /* Distance from the last but one*/
                              /* to the last approximation	*/
    double tol_act;           /* Actual tolerance		*/
    double p;                 /* Interpolation step is calcu- */
    double q;                 /* lated in the form p/q; divi- */
                              /* sion operations is delayed   */
    /* until the last moment	*/
    double new_step;           /* Step at this iteration       */
    if (fabs(fc) < fabs(fb)) { /* Swap data for b to be the 	*/
      a = b;
      b = c;
      c = a; /* best approximation		*/
      fa = fb;
      fb = fc;
      fc = fa;
    }
    tol_act = 2 * DBL_EPSILON * fabs(b) + tol / 2;
    new_step = (c - b) / 2;

    if (fabs(new_step) <= tol_act || fb == (double)0) {
      return b; /* Acceptable approx. is found	*/
    }

    /* Decide if the interpolation can be tried	*/
    if (fabs(prev_step) >= tol_act /* If prev_step was large enough*/
        && fabs(fa) > fabs(fb))    /* and was in true direction,	*/
    {                              /* Interpolatiom may be tried	*/
      double t1, cb, t2;
      cb = c - b;
      if (a == c)     /* If we have only two distinct	*/
      {               /* points linear interpolation 	*/
        t1 = fb / fa; /* can only be applied		*/
        p = cb * t1;
        q = 1.0 - t1;
      } else /* Quadric inverse interpolation*/
      {
        q = fa / fc;
        t1 = fb / fc;
        t2 = fb / fa;
        p = t2 * (cb * q * (q - t1) - (b - a) * (t1 - 1.0));
        q = (q - 1.0) * (t1 - 1.0) * (t2 - 1.0);
      }
      if (p > (double)0) /* p was calculated with the op-*/
        q = -q;          /* posite sign; make p positive	*/
      else               /* and assign possible minus to	*/
        p = -p;          /* q				*/

      if (p < (0.75 * cb * q - fabs(tol_act * q) / 2) /* If b+p/q falls in [b,c]*/
          && p < fabs(prev_step * q / 2))             /* and isn't too large	*/
        new_step = p / q;                             /* it is accepted	*/
                                                      /* If p/q is too large then the	*/
                                                      /* bissection procedure can 	*/
                                                      /* reduce [b,c] range to more	*/
                                                      /* extent			*/
    }

    if (fabs(new_step) < tol_act) /* Adjust the step to be not less*/
    {
      if (new_step > (double)0) /* than tolerance		*/
        new_step = tol_act;
      else
        new_step = -tol_act;
    }

    a = b;
    fa = fb; /* Save the previous approx.	*/
    b += new_step;
    fb = (*f)(nparm - 1, Parms, b, ck);             /* Do step to a new approxim.	*/
    if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) { /* Adjust c for it to have a sign*/
      c = a;
      fc = fa; /* opposite to that of b	*/
    }
  }
}

/*****************************************************************
 * BMD_func -- used to compute the values of functions BMD_f at
 *            the point x, given the parm p[] and number of parm.
 *            (ck is another parameter).
 *            This routine is called by Binary_root().
 *  input: n is the number of parameters
 *         p[] is a vector of parameters
 *         x is the natural log of a  dose level
 *         ck
 *  output: value of the function
 *****************************************************************/
double BMD_func(int n, double p[], double x, double ck) {
  double poly, fx, D;
  int j;
  D = exp(x);
  poly = p[n];
  for (j = n - 1; j > 0; j--) {
    poly = poly * D + p[j];
  }
  poly = poly * D;
  fx = poly - ck; /* ck = log(1-A) */
  return fx;
}

double getclmt(
    python_multitumor_analysis *pyAnal, python_multitumor_result *pyRes, double Dose, double target,
    double maxDose, std::vector<double> xParms, bool isBMDL
) {
  int nT = pyRes->selectedModelIndex.size();
  double bmr = pyAnal->BMR;
  std::vector<int> degree;
  degree.reserve(nT);
  for (int j = 0; j < nT; j++) {
    int modDeg = pyAnal->models[j][pyRes->selectedModelIndex[j]].degree;
    degree.push_back(modDeg);
  }

  // Use layout expected by myEqualityConstraint and myInequalityConstraint
  //  x[0] = log(scaled_BMD)
  //  x[1...] = [dataset 0: gamma, beta_1..betad_0, dataset 1:gamma, beta1..betad_1, ...]
  std::vector<double> x(xParms.size() + 1);
  x[0] = log(Dose);  // scaled_BMD
  for (size_t i = 0; i < xParms.size(); i++) {
    x[i + 1] = xParms[i];
  }

  //  // get max degree for loop
  //  int maxDegree = *max_element(degree.begin(), degree.end());
  //
  //  std::vector<std::vector<double>> tmp2;
  //  // restructure to group like terms together
  //  int count = 0;
  //  for (int i = 0; i < nT; i++) {
  //    std::vector<double> theParms;
  //    for (int j = 0; j <= degree[i]; j++) {
  //      theParms.push_back(xParms[count]);
  //      count++;
  //    }
  //    tmp2.push_back(theParms);
  //  }
  //
  //  count = 1;
  //  for (int j = 0; j <= maxDegree; j++) {
  //    for (int i = 0; i < nT; i++) {
  //      if (j < tmp2[i].size()) {
  //        x[count] = tmp2[i][j];
  //        count++;
  //      }
  //    }
  //  }
  //
  //  // need to round to roughly single-precision for convergence?????
  //  for (int j = 1; j < x.size(); j++) {
  //    x[j] = round_to(x[j], 0.00001);
  //  }

  std::vector<double> lb(x.size());
  std::vector<double> ub(x.size());

  // calculate the values that will correspond to '0' and 'infinity' in BMD calcs
  double lminbmd = log(DBL_MIN) - log(maxDose);
  lb[0] = lminbmd;  // BMD lower limit
  for (int i = 1; i < x.size(); i++) {
    lb[i] = 0.0;  // beta min value
  }

  ub[0] = log(maxDose);
  for (size_t i = 1; i < x.size(); i++) {
    ub[i] = 1e8;  // beta max value
  }

  if (isBMDL) {
    ub[0] = log(Dose);
  } else {
    lb[0] = log(Dose);
  }

  //   //constraint data
  struct msComboEq eq1;
  eq1.bmr = bmr;
  eq1.nT = nT;
  eq1.degree = degree;

  struct msComboInEq ineq1;
  ineq1.nT = nT;
  ineq1.target = target;

  // for (int i = 0; i < pyRes->selectedModelIndex.size(); i++) {
  for (int i = 0; i < nT; i++) {
    int selIndex = pyRes->selectedModelIndex[i];
    std::vector<double> scaledDose = pyAnal->models[i][selIndex].doses;
    for (size_t j = 0; j < scaledDose.size(); j++) {
      scaledDose[j] /= maxDose;
    }
    ineq1.doses.push_back(scaledDose);
    ineq1.Y.push_back(pyAnal->models[i][selIndex].Y);
    ineq1.n_group.push_back(pyAnal->models[i][selIndex].n_group);
  }
  ineq1.nObs = pyAnal->n;
  ineq1.degree = degree;

  nlopt::opt opt(nlopt::LD_SLSQP, x.size());
  if (isBMDL) {
    opt.set_min_objective(objfunc_bmdl, NULL);
  } else {
    opt.set_min_objective(objfunc_bmdu, NULL);
  }
  opt.add_equality_constraint(myEqualityConstraint, &eq1, 1e-8);
  opt.add_inequality_constraint(myInequalityConstraint1, &ineq1, 1e-8);
  opt.set_xtol_rel(1e-8);
  opt.set_maxeval(100000);
  opt.set_lower_bounds(lb);
  opt.set_upper_bounds(ub);

  double minf = 0.0;
  nlopt::result result = nlopt::FAILURE;
  try {
    result = opt.optimize(x, minf);
  } catch (nlopt::roundoff_limited &) {
    std::vector<double> dummy_grad;
    double eq_err = std::fabs(myEqualityConstraint(x, dummy_grad, &eq1));
    double ineq_err = myInequalityConstraint1(x, dummy_grad, &ineq1);
    if (std::isfinite(x[0]) && eq_err <= 1e-5 && ineq_err <= 1e-5) {
      result = nlopt::ROUNDOFF_LIMITED;  // accept feasible point
    } else {
      return std::numeric_limits<double>::quiet_NaN();
    }
  } catch (std::exception &e) {
    std::cout << "nlopt failed: " << e.what() << std::endl;
    return std::numeric_limits<double>::quiet_NaN();
  }

  if (result < 0) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  return x[0];
}

/*****************************************************************
 * multitumorCLs -- returns the lower & upper confidence limits (BMDL & BMDU).
 *****************************************************************/
// TODO: combine with BMDU_combofunc
void multitumorCLs(
    struct python_multitumor_analysis *pyAnal, struct python_multitumor_result *pyRes, double Dose,
    double D, double LR, double gtol, int *is_zero
) { /* ck and LR are calculated in Multistage_ComboBMD() */

  //  int lnParmMax;
  //  double bmdl, bmdu, target, xmax;
  //  int i, j, nCall, k, nParmMax, ii = 0;
  //  double scale;

  std::vector<double> adxmax(pyRes->ndatasets, 0.0);
  int nParms = 0;

  //  bmdl = bmdu = target = xmax = 0.0;

  //  lnParmMax = 0;
  //  nParms = 0;
  for (int i = 0; i < pyRes->ndatasets; i++) {
    int selModelIndex = pyRes->selectedModelIndex[i];
    const struct python_dichotomous_analysis &mod = pyAnal->models[i][selModelIndex];
    const struct python_dichotomous_model_result &modRes = pyRes->models[i][selModelIndex];
    double xmax_i = mod.doses[0];
    nParms += modRes.nparms;

    for (int j = 0; j < mod.n; j++) {
      if (mod.doses[j] > xmax_i) {
        xmax_i = mod.doses[j];
      }
    }
    adxmax[i] = xmax_i;
  }

  // rescale all doses to [0,1]
  double scale = adxmax[0];
  for (int i = 0; i < pyRes->ndatasets; i++) {
    if (adxmax[i] > scale) scale = adxmax[i];
  }

  // pack initial parameters sequentially by dataset (i=0..ndatasets-1)
  // and degree (j=0..nparms-1) to match getclmt and NLopt constraint functions
  std::vector<double> pdParms;
  pdParms.reserve(nParms);
  for (int i = 0; i < pyRes->ndatasets; i++) {
    int selIndex = pyRes->selectedModelIndex[i];
    const struct python_dichotomous_model_result &modRes = pyRes->models[i][selIndex];

    // Transform background probability p0 to gamma_0 = -log(1-p0)
    double p0 = modRes.parms[0];
    if (p0 >= 1.0) p0 = 1.0 - 1e-12;
    if (p0 < 0.0) p0 = 0.0;
    pdParms.push_back(-log(1.0 - p0));

    // scale polynomial slope coefficients by scale^j
    for (int j = 1; j < modRes.nparms; j++) {
      pdParms.push_back(modRes.parms[j] * pow(scale, j));
    }
  }

  // std::vector<double> pdParmsBak(nParms, 0.0);
  // std::vector<double> pdParms2(nParms, 0.0);
  // std::vector<double> pdVals(nParms, 0.0);
  // std::vector<int> piSpec2(nParms, 0.0);

  // k = -1;
  // for (j = 0; j < nParmMax; j++) {
  //   for (i = pyAnal->ndatasets - 1; i >= 0; i--) {
  //     if (j < pyRes->models[i][0].nparms) {
  //       k++;
  //       pdParms[k] = pyRes->models[i][0].parms[j];
  //     }
  //   }
  // }

  // i = 0;
  // j = 0;

  // Dose = Dose / scale;

  double scaledDose = Dose / scale;

  double target = (pyRes->combined_LL - LR); /* The value we want the likelihood */

  // k = -1;

  // for (j = 0; j < nParmMax; j++) {
  //   for (i = pyRes->ndatasets - 1; i >= 0; i--) {
  //     int iParms = pyRes->models[i][0].nparms;

  //    if (j < iParms) {
  //      k++;
  //      pdParmsBak[k] = pyRes->models[i][0].parms[j];
  //      pdParms[k] = pyRes->models[i][0].parms[j] * (pow(scale, (j)));
  //    }
  //  }
  //}
  ////  /* One more step for the background terms */
  // for (i = 0; i < pyRes->ndatasets; i++) {
  //   pdParms[i] = -log(1.0 - pdParms[i]);
  // }
  // i = 0;

  double log_bmdl = getclmt(pyAnal, pyRes, scaledDose, target, scale, pdParms, true);
  double log_bmdu = getclmt(pyAnal, pyRes, scaledDose, target, scale, pdParms, false);

  // pdParms2 = pdParms;
  // int nT = 0;
  // for (int i = 0; i < pyRes->ndatasets; i++) {
  //   nT++;
  // }
  // std::vector<std::vector<double>> ppdParms(nT, std::vector<double>(nParmMax, BMDS_MISSING));

  // k = -1;
  // for (int j = 0; j < nParmMax; j++) {
  //   for (int i = 0; i < pyRes->ndatasets; i++) {
  //     if (j < pyRes->models[i][0].nparms) {
  //       k++;
  //       ppdParms[i][j] = pdParms2[k];
  //       if (k < pyAnal->ndatasets) {
  //         ppdParms[i][j] = 1 - exp(-pdParms2[k]);
  //       }
  //     }
  //   }
  // }
  // int flag = 1;
  // bmdl = exp(bmdl) * scale;
  // bmdu = exp(bmdu) * scale;

  pyRes->BMDL = std::isfinite(log_bmdl) ? exp(log_bmdl) * scale : BMDS_MISSING;
  pyRes->BMDU = std::isfinite(log_bmdu) ? exp(log_bmdu) * scale : BMDS_MISSING;
  // xlk3 = ComboMaxLike2(flag,bmdl,&crisk, ppdParms, pyAnal, pyRes);
}

double ComboMaxLike2(
    int flag, double dose, double *crisk, std::vector<std::vector<double>> p,
    python_multitumor_analysis *pyAnal, python_multitumor_result *pyRes
) {
  int nObs, nT, nParms;
  double prob, like, dSumParm1, pr, bkg;

  prob = like = dSumParm1 = 0.0;

  for (int n = 0; n < pyRes->ndatasets; n++) {
    dSumParm1 += p[n][0];
    nObs = pyAnal->models[n][0].n;
    int selIndex = pyRes->selectedModelIndex[n];
    nParms = pyRes->models[n][selIndex].nparms;
    for (int i = 0; i < nObs; i++) {
      double D, Yn, Yp;
      D = pyAnal->models[n][selIndex].doses[i];
      Yp = pyAnal->models[n][selIndex].Y[i];
      Yn = pyAnal->models[n][selIndex].n_group[i] - Yp;
      prob = p[n][nParms - 1];
      if (n == 0 && flag == 1 && nParms == 2) {
        prob = p[0][1];
        for (int nt = 1; nt < pyRes->ndatasets; nt++) {
          prob -= p[nt][1];
        }
      }

      for (int j = nParms - 1; j >= 0; j--) {
        if (n == 0 && flag == 1 && j == 1) {
          pr = p[0][1];
          for (int nt = 1; nt < pyRes->ndatasets; nt++) {
            pr -= p[nt][1];
          }
          prob = D * prob + pr;
        } else {
          prob = D * prob + p[n][j];
        }
      }
      prob = (1 - exp(-1.0 * prob));
      if ((prob == 0) || (prob == 1)) {
        if (Yp <= 0 || Yn <= 0) {
          like += 0;
        } else {
          if (prob == 1) {
            like += Yn * (-710);
          } else {
            like += Yp * (-710);
          }
        }
      } else {
        like += Yp * log(prob) + Yn * log(1 - prob);
      }
    }
  }

  bkg = 1.0 - exp(-1.0 * (dSumParm1));

  for (int n = 0; n < pyRes->ndatasets; n++) {
    int selIndex = pyRes->selectedModelIndex[n];
    nParms = pyRes->models[n][selIndex].nparms;

    prob = p[n][nParms - 1];
    if (n == 0 && flag == 1 && nParms == 2) {
      prob = p[0][1];
      for (int nt = 1; nt < pyRes->ndatasets; nt++) {
        prob -= p[nt][1];
      }
    }
    for (int j = nParms - 1; j >= 0; j--) {
      if (n == 0 && flag == 1 && j == 1) {
        pr = p[0][1];
        for (int nt = 1; nt < pyRes->ndatasets; nt++) {
          pr -= p[nt][1];
        }
        prob = dose * prob + pr;
      } else {
        prob = dose * prob + p[n][j];
      }
    }
  }

  if (bkg == 1.0) {
    *crisk = 0.0;
  } else {
    *crisk = ((1.0 - exp(-1.0 * (prob))) - bkg) / (1.0 - bkg);
  }

  return like;
}

/***************************************************************************
 * Multistage_ComboBMD -- Used to calculate the BMD and BMDL for combined
 *                         Multistage models A and B
 *  external: bmdparm
 *  input:      *   nparm is the number of parameters
 *   nparm is the number of parameters/
 *   p[] is the vector of fitted parameters
 *   gtol is a small positive number
 *   iter is not used ????????
 *   xlk is the sum of log-likelihood for the fitted models (A + B)
 *   Rlevel[] is the vector of BMR's
 *   Bmdl[] is the vector of BMDL's for the BMR's
 *   Bmdu[] is the vector of BMDU's for the BMR's
 *   BMD is the benchmark dose
 *  output: BMD, Bmdl[], prints BMDL
 ****************************************************************************/
void Multistage_ComboBMD(
    struct python_multitumor_analysis *pyAnal, struct python_multitumor_result *pyRes
) {
  // find largest nparm and largest dose
  int nT = pyRes->ndatasets;
  int cnparm = 0;
  double cxmax = 0.0;

  for (int i = 0; i < nT; i++) {
    int selIndex = pyRes->selectedModelIndex[i];
    if (pyRes->models[i][selIndex].nparms > cnparm) {
      cnparm = pyRes->models[i][selIndex].nparms;
    }
    double tmpMax = *std::max_element(
        std::begin(pyAnal->models[i][selIndex].doses), std::end(pyAnal->models[i][selIndex].doses)
    );
    if (cxmax < tmpMax) cxmax = tmpMax;
  }

  // sum parameters across all datasets for combined multistage model
  // cp.resize(cnparm, 0.0);
  std::vector<double> cp(cnparm, 0.0);
  for (int i = 0; i < nT; i++) {
    int selIndex = pyRes->selectedModelIndex[i];
    cp[0] = cp[0] - log(1.0 - pyRes->models[i][selIndex].parms[0]);
    for (int j = 1; j < pyRes->models[i][selIndex].nparms; j++) {
      cp[j] = cp[j] + pyRes->models[i][selIndex].parms[j];
    }
  }

  // compute chi-squared value
  double cl = 1.0 - pyAnal->alpha;
  // if (cl < 0.5) {
  //   LR = 0.5 * gsl_cdf_chisq_Pinv(1.0 - 2.0 * cl, 1);
  // } else {
  //   LR = 0.5 * gsl_cdf_chisq_Pinv(2.0 * cl - 1.0, 1);
  // }
  double LR = (cl < 0.5) ? 0.5 * gsl_cdf_chisq_Pinv(1.0 - 2.0 * cl, 1)
                         : 0.5 * gsl_cdf_chisq_Pinv(2.0 * cl - 1.0, 1);

  double ck = -log(1 - pyAnal->BMR);  // Extra risk
  // solve the BMD
  double xa = 0.0;
  double D = 0.0;
  double fa = -ck;  // note:  ck>0.0
  double fb = fa;
  double Drange = cxmax;

  int k = 1;
  while (k <= 300 && fb < 0) {
    fa = fb;
    xa = D;
    D = Drange * k / 100.0;
    double poly = cp[cnparm - 1];
    for (int j = cnparm - 2; j > 0; j--) {
      poly = poly * D + cp[j];
    }
    poly = poly * D;
    fb = poly - ck;
    k++;
  }

  if (fb < 0) {
    std::cout << "BMD Computation failed.  BMD is larger than three times maximum input doses."
              << std::endl;
    pyRes->BMD = BMDS_MISSING;
    pyRes->BMDL = BMDS_MISSING;
    pyRes->BMDU = BMDS_MISSING;
    return;
  }

  double xb = D;
  double tol = 1.0e-15;

  // compute BMD
  // BMD_func works on log scale, so convert xa and xb to logs
  // if (xa == 0.0)
  //  xa = -690.7755;
  // else
  //  xa = log(xa);
  xa = (xa == 0.0) ? -690.7755 : log(xa);
  xb = log(xb);

  xb = zeroin(xa, xb, tol, BMD_func, cnparm, &cp[0], ck);
  xa = exp(xa);
  xb = exp(xb);
  pyRes->BMD = xb;

  int is_zero = 0;
  multitumorCLs(pyAnal, pyRes, xb, xa, LR, tol, &is_zero);
}

double objfunc_bmdl(const std::vector<double> &x, std::vector<double> &grad, void *my_func_data) {
  // obj function of form F(BMD, beta) = BMD, where BMD=X[0] and beta=X[i] where i>0
  if (!grad.empty()) {
    // fill all gradients to zero (grad[1] to grad[n] are all zero
    //  because objective function only depends on X[0]
    std::fill(grad.begin(), grad.end(), 0);
    // set first grad to 1, since x[1] should be the BMD (Dose)
    grad[0] = 1.0;
  }
  return x[0];
}

double objfunc_bmdu(const std::vector<double> &x, std::vector<double> &grad, void *my_func_data) {
  // obj function of form F(BMD, beta) = BMD, where BMD=X[0] and beta=X[i] where i>0
  if (!grad.empty()) {
    // fill all gradients to zero (grad[1] to grad[n] are all zero
    //  because objective function only depends on X[0]
    std::fill(grad.begin(), grad.end(), 0);
    // set first grad to 1, since x[1] should be the BMD (Dose)
    grad[0] = -1.0;
  }
  return -1 * x[0];
}

double myEqualityConstraint(const std::vector<double> &x, std::vector<double> &grad, void *data) {
  msComboEq *d = reinterpret_cast<msComboEq *>(data);
  double bmr = d->bmr;
  int nT = d->nT;
  std::vector<int> degree = d->degree;

  double D = exp(x[0]);
  int iIndex = x.size() - 1;
  double sum2 = 0.0;
  double sum = 0.0;

  if (!grad.empty()) {
    for (int l = nT - 1; l >= 0; l--) {
      sum = 0.0;
      for (int k = degree[l]; k > 0; k--) {
        sum = sum * D + k * x[iIndex] * D;
        iIndex -= 1;
      }
      iIndex -= 1;
      sum2 += sum;
    }
    grad[0] = sum2;

    iIndex = 1;
    for (int k = 0; k < nT; k++) {
      iIndex++;
      grad[iIndex] = D;
      for (int j = 2; j <= degree[k]; j++) {
        iIndex++;
        grad[iIndex] = pow(D, j);
      }
      iIndex++;
    }
  }

  // equality constraint calc
  sum = log(1.0 - bmr);
  iIndex = x.size() - 1;
  double sum3 = 0.0;
  for (int l = nT - 1; l >= 0; l--) {
    sum2 = 0.0;
    for (int k = degree[l]; k > 0; k--) {
      sum2 = sum2 * D + x[iIndex] * D;
      iIndex -= 1;
    }
    iIndex -= 1;
    sum3 += sum2;
  }

  return sum + sum3;
}

double myInequalityConstraint1(
    const std::vector<double> &x, std::vector<double> &grad, void *data
) {
  msComboInEq *d = reinterpret_cast<msComboInEq *>(data);
  double target = d->target;
  int nT = d->nT;
  std::vector<int> nObs = d->nObs;
  std::vector<int> degree = d->degree;
  std::vector<std::vector<double>> doses = d->doses;
  std::vector<std::vector<double>> Y = d->Y;
  std::vector<std::vector<double>> n_group = d->n_group;

  int m = nT;
  int iOffset = 1;
  double resid = 0.0;
  if (!grad.empty()) {
    for (size_t i = 0; i < grad.size(); i++) {
      grad[i] = 0.0;
    }
    for (int l = 0; l < nT; l++) {
      m = l;
      double iTop = degree[l] + iOffset;
      double iBottom = iOffset;
      for (int k = 0; k < nObs[l]; k++) {
        double sum = x[iTop];
        for (int j = iTop - 1; j >= iBottom; j--) {
          sum = sum * doses[m][k] + x[j];
        }
        if (sum < 0) sum = 0.0;
        double P = 1.0 - exp(-1.0 * sum);
        resid = (Y[m][k] * dslog(P) - (n_group[m][k] - Y[m][k]) * dslog(1.0 - P)) * (P - 1.0);
        int iIndex = iTop;
        for (int j = degree[l]; j >= 0; j--) {
          grad[iIndex] = grad[iIndex] + resid * (pow(doses[m][k], j));
          iIndex = iIndex - 1;
        }
      }
      iOffset = iTop + 1;
    }
  }

  double sum2 = 0;
  iOffset = 1;
  m = nT;
  for (int l = 0; l < nT; l++) {
    m = l;
    double iTop = degree[l] + iOffset;
    double iBottom = iOffset;
    for (int k = 0; k < nObs[l]; k++) {
      double sum = x[iTop];
      for (int j = iTop - 1; j >= iBottom; j--) {
        sum = sum * doses[m][k] + x[j];
      }
      if (sum < 0) sum = 0.0;
      double P = 1.0 - exp(-1 * sum);
      sum2 = sum2 + Y[m][k] * slog(P) + (n_group[m][k] - Y[m][k]) * slog(1.0 - P);
    }
    iOffset = iTop + 1;
  }
  return target - sum2;
}

double slog(double X) {
  // double coefs[4] = {6.7165863851209542e50, -2.0154759155362862e+35, 2.0169759155362859e+19,
  // -710};
  const double eps = 1e-12;
  if (X >= eps) {
    return log(X);
  } else {
    // exact C1 quadratic extension of log(x) below eps:
    //  f(eps) = log(eps), f'(eps) = 1/eps, f''(eps) = -1/eps^2
    double dx = X - eps;
    return log(eps) + dx / eps - 0.5 * (dx * dx) / (eps * eps);
    // double v = 0.0;
    // for (int i = 0; i < 4; i++) {
    //   v = X * v + coefs[i];
    // }
    // return v;
  }
}

double dslog(double P) {
  const double eps = 1e-12;
  if (P >= eps) {
    return 1.0 / P;
  }
  return 1.0 / eps - (P - eps) / (eps * eps);
  // return 2.0e10 - 1.0e20 * P;
}

void BMDS_ENTRY_API __stdcall runBMDSDichoAnalysis(
    struct dichotomous_analysis *anal, struct dichotomous_model_result *res,
    struct dichotomous_GOF *gof, struct BMDS_results *bmdsRes, struct dicho_AOD *bmdsAOD,
    bool *countAllParmsOnBoundary
) {
  bmdsRes->validResult = false;
  bmdsRes->slopeFactor = BMDS_MISSING;
  bmdsRes->BMD = BMDS_MISSING;
  bmdsRes->BMDL = BMDS_MISSING;
  bmdsRes->BMDU = BMDS_MISSING;
  bmdsRes->bounded.resize(anal->parms);
  fill(bmdsRes->bounded.begin(), bmdsRes->bounded.end(), false);

  estimate_sm_laplace_dicho(anal, res, true);

  bool isLoud = false;
  additional_dicho_calcs(anal, res, gof, bmdsRes, bmdsAOD, countAllParmsOnBoundary, &isLoud);

  // compare Matt's BMD to BMD from CDF
  if (abs(bmdsRes->BMD - res->bmd) > BMDS_EPS) {
    std::cout << "Warning: CDF BMD differs from model BMD" << std::endl;
  }
  // Use Matt's BMD by default
  bmdsRes->BMD = res->bmd;

  clean_dicho_results(res, gof, bmdsRes, bmdsAOD);

  bool goodCDF = false;
  for (int i = 0; i < res->dist_numE; i++) {
    if (res->bmd_dist[i] != BMDS_MISSING) {
      goodCDF = true;
    }
  }

  if (bmdsRes->BMD != BMDS_MISSING && !std::isinf(bmdsRes->BMD) && std::isfinite(bmdsRes->BMD) &&
      goodCDF) {
    bmdsRes->validResult = true;
  }
}

void BMDS_ENTRY_API __stdcall runBMDSDichoMA(
    struct dichotomousMA_analysis *MA, struct dichotomous_analysis *DA,
    struct dichotomousMA_result *res, struct BMDSMA_results *bmdsRes
) {
  bmdsRes->BMD_MA = BMDS_MISSING;
  bmdsRes->BMDL_MA = BMDS_MISSING;
  bmdsRes->BMDU_MA = BMDS_MISSING;

  estimate_ma_laplace_dicho(MA, DA, res);

  collect_dichoMA_bmd_values(MA, res, bmdsRes, DA->alpha);
  for (int i = 0; i < MA->nmodels; i++) {
    rescale_dichoParms(MA->models[i], res->models[i]->parms);
  }

  // calc error bars for graphs
  double pHat;
  double z;
  double eb1;
  double eb2;
  double ebDenom;
  double gofAlpha = 0.05;                          // Alpha value for 95% confidence limit
  z = gsl_cdf_ugaussian_Pinv(1.0 - gofAlpha / 2);  // Z score
  for (int i = 0; i < DA->n; i++) {
    pHat = DA->Y[i] / DA->n_group[i];  // observed probability
    eb1 = (2 * DA->Y[i] + z * z);
    eb2 = z * sqrt(z * z - (2 + 1 / DA->n_group[i]) + 4 * pHat * ((DA->n_group[i] - DA->Y[i]) + 1));
    ebDenom = 2.0 * (DA->n_group[i] + z * z);
    bmdsRes->ebLower[i] = (eb1 - 1 - eb2) / ebDenom;
    bmdsRes->ebUpper[i] = (eb1 + 1 + eb2) / ebDenom;
  }

  clean_dicho_MA_results(res, bmdsRes);
}

// transform parameters or priors which were computed using a logistic dist.
void rescale_dichoParms(int model, double *parms) {
  // rescale background parameters for all models and v parameter for DHill model
  switch (model) {
    case dich_model::d_multistage:
    case dich_model::d_weibull:
    case dich_model::d_gamma:
    case dich_model::d_loglogistic:
    case dich_model::d_qlinear:
    case dich_model::d_logprobit:
      // rescale background parameter
      parms[0] = 1.0 / (1.0 + exp(-1.0 * parms[0]));
      break;
    case dich_model::d_hill:
      // rescale background and v parameter
      parms[0] = 1.0 / (1.0 + exp(-1.0 * parms[0]));
      parms[1] = 1.0 / (1.0 + exp(-1.0 * parms[1]));
      break;
    default:
      break;
  }
}
// tranform paramters from LOUD to BMDS form where using a logit transformation
// needed for BMDS calcs
// void scale_dichoParms(int model, std::vector<double> &parms){
void scale_dichoParms(int model, Eigen::VectorXd &parms) {
  switch (model) {
    case dich_model::d_multistage:
    case dich_model::d_weibull:
    case dich_model::d_gamma:
    case dich_model::d_loglogistic:
    case dich_model::d_qlinear:
    case dich_model::d_logprobit:
      // rescale background parameter
      parms(0) = log(parms(0) / (1 - parms(0)));
      break;
    case dich_model::d_hill:
      // rescale background and v parameter
      parms(0) = log(parms(0) / (1 - parms(0)));
      parms(1) = log(parms(1) / (1 - parms(1)));
      break;
    default:
      break;
  }
}

void calcParmCIs_dicho(struct dichotomous_model_result *res, struct BMDS_results *bmdsRes) {
  std::vector<double> temp_adj(res->nparms);
  double *adj = temp_adj.data();  // adjustments for transformed parameters
  int diagInd = 0;                // 1d index of 2d diagonal location
  double tmp = 0;                 // used for tmp calculations

  for (int i = 0; i < res->nparms; i++) {
    diagInd = i * (1 + res->nparms);  // gives index of diagonal for 1d flattened array
    adj[i] = 1.0;
    if (!bmdsRes->bounded[i]) {
      bmdsRes->stdErr[i] = sqrt(res->cov[diagInd]);
    }
  }

  // now check if parameters were transformed and modify adj values accordingly
  // if transformed, then multiply adj * derivative of transform (at parm value)
  switch (res->model) {
    // transform parameters which were computed using a logistic dist.
    // void rescale_dichoParms(int model, struct dichotomous_model_result *res){
    case dich_model::d_multistage:
    case dich_model::d_weibull:
    case dich_model::d_gamma:
    case dich_model::d_loglogistic:
    case dich_model::d_qlinear:
    case dich_model::d_logprobit:
      // background parameter
      tmp = exp(-1 * res->parms[0]);
      tmp = tmp / ((1.0 + tmp) * (1.0 + tmp));
      adj[0] = tmp * tmp;
      break;
    case dich_model::d_hill:
      // background and v parameter
      tmp = exp(-1 * res->parms[0]);
      tmp = tmp / ((1.0 + tmp) * (1.0 + tmp));
      adj[0] = tmp * tmp;
      tmp = exp(-1 * res->parms[1]);
      tmp = tmp / ((1.0 + tmp) * (1.0 + tmp));
      adj[1] = tmp * tmp;
      break;
    default:
      break;
  }

  // now calculate upper and lower confidence intervals

  for (int i = 0; i < res->nparms; i++) {
    if (bmdsRes->bounded[i]) {
      bmdsRes->lowerConf[i] = BMDS_MISSING;
      bmdsRes->upperConf[i] = BMDS_MISSING;
    } else {
      bmdsRes->stdErr[i] = bmdsRes->stdErr[i] * adj[i];
      bmdsRes->lowerConf[i] = res->parms[i] - bmdsRes->stdErr[i] * BMDS_QNORM;
      bmdsRes->upperConf[i] = res->parms[i] + bmdsRes->stdErr[i] * BMDS_QNORM;
    }
  }
}

void BMDS_ENTRY_API __stdcall runBMDSContAnalysis(
    struct continuous_analysis *anal, struct continuous_model_result *res,
    struct BMDS_results *bmdsRes, struct continuous_AOD *aod, struct continuous_GOF *gof,
    bool *detectAdvDir, bool *restricted, bool *countAllParmsOnBoundary
) {
  bmdsRes->BMD = BMDS_MISSING;
  bmdsRes->BMDL = BMDS_MISSING;
  bmdsRes->BMDU = BMDS_MISSING;
  bmdsRes->validResult = false;
  anal->transform_dose = false;

  // the following models are only available via the loud model averaging approach
  if (anal->model == l_hill_efsa || anal->model == l_invexp_efsa ||
      anal->model == l_lognormal_efsa || anal->model == l_gamma_efsa || anal->model == l_lms_efsa) {
    return;
  }

  if (anal->model != cont_model::exp_3 && anal->model != cont_model::exp_5) {
    if (anal->disttype == distribution::log_normal) {
      return;
    }
  }
  if (*detectAdvDir) {
    determineAdvDir(anal);
    int ind;
    if (*restricted) {
      switch (anal->model) {
        case cont_model::exp_3:
        case cont_model::exp_5:
          if (anal->prior[0] == 0) {  // checks if frequentist model
            if (anal->isIncreasing) {
              if (anal->disttype == distribution::normal_ncv) {
                anal->prior[20] = 0.0;  // c min
              } else {
                anal->prior[17] = 0.0;  // c min
              }
            } else {
              if (anal->disttype == distribution::normal_ncv) {
                anal->prior[26] = 0.0;  // c max
              } else {
                anal->prior[22] = 0.0;  // c max
              }
            }
          }
          break;
        case cont_model::polynomial:
          if (anal->prior[0] == 0) {  // checks if frequentist model
            int numRows = 2 + anal->degree;
            int ind;  // index in prior array
            if (anal->disttype == distribution::normal_ncv) {
              numRows++;
            }
            // set ind to target min or max for 1st beta parameter then adjust as needed
            // min for increasing, max for decreasing
            if (anal->isIncreasing) {
              ind = 3 * numRows + 1;
            } else {
              ind = 4 * numRows + 1;
            }
            // beta terms
            for (int i = ind; i < ind + anal->degree; i++) {
              anal->prior[i] = 0.0;  // beta min or max
            }
          }
          break;
      }  // end switch
    }  // end if restricted
  }  // end if detectAdvDir

  // need to handle issue with decreasing response datasets for relative deviation
  // easiest workaround is to modify BMRF before sending to estimate_sm_laplace
  if (anal->BMD_type == 3) {  // rel dev
    if (!anal->isIncreasing) {
      anal->BMR = 1.0 - anal->BMR;
    }
  }

  estimate_sm_laplace_cont(anal, res);

  bool isLoud = false;
  additional_cont_calcs(anal, res, gof, bmdsRes, aod, countAllParmsOnBoundary, &isLoud);

  rescale_contParms(anal->model, anal->parms, res->parms);
  // rescale_contParms(anal, res->parms);

  for (int i = 0; i < anal->parms; i++) {
    bmdsRes->stdErr.push_back(BMDS_MISSING);
    bmdsRes->lowerConf.push_back(BMDS_MISSING);
    bmdsRes->upperConf.push_back(BMDS_MISSING);
  }
  bmdsRes->bounded.resize(anal->parms);
  fill(bmdsRes->bounded.begin(), bmdsRes->bounded.end(), false);

  calcParmCIs_cont(res, bmdsRes);

  // compare Matt's BMD to BMD from CDF
  if (abs(bmdsRes->BMD - res->bmd) > BMDS_EPS) {
    std::cout << "Warning: CDF BMD differs from model BMD" << std::endl;
  }
  // Use Matt's BMD by default
  bmdsRes->BMD = res->bmd;

  clean_cont_results(res, bmdsRes, aod, gof);

  bool goodCDF = false;
  for (int i = 0; i < res->dist_numE; i++) {
    if (res->bmd_dist[i] != BMDS_MISSING) {
      goodCDF = true;
    }
  }

  if (bmdsRes->BMD != BMDS_MISSING && !std::isinf(bmdsRes->BMD) && std::isfinite(bmdsRes->BMD) &&
      goodCDF) {
    bmdsRes->validResult = true;
  }
  // //compute confidence number
  // std::cout<<"cov: " << cov << std::endl;
  // Eigen::VectorXcd eivals = cov.eigenvalues();
  // std::cout << "Eigenvalues are: " << std::endl << eivals << std::endl;
  // Eigen::VectorXd eVals = eivals.real();
  // double min = *std::min_element(std::begin(eVals.array()), std::end(eVals.array()));
  // double max = *std::max_element(std::begin(eVals.array()), std::end(eVals.array()));
  // std::cout << "Min: " << min << std::endl;
  // std::cout << "Max: " << max << std::endl;
  // std::cout << "Condition number: " << max/min << std::endl;
  //  delete[] GOFres.expected;
  //  delete[] GOFres.sd;
}

void rescale_contParms(int model, int nparms, double *parms) {
  // void rescale_contParms(struct continuous_analysis *CA, double *parms) {
  //  rescale alpha parameter for all continuous models
  //  assumes alpha parameter is always last
  switch (model) {
      // switch (CA->model) {
    case cont_model::hill:
    case cont_model::power:
    case cont_model::funl:
    case cont_model::polynomial:
      // rescale alpha
      parms[nparms - 1] = exp(parms[nparms - 1]);
      // parms[CA->parms - 1] = exp(parms[CA->parms - 1]);
      break;
    case cont_model::exp_5:
      parms[2] = exp(parms[2]);
      break;
  }
}

void calcParmCIs_cont(struct continuous_model_result *res, struct BMDS_results *bmdsRes) {
  std::vector<double> temp_adj(res->nparms);
  double *adj = temp_adj.data();  // adjustments for transformed parameters
  int diagInd = 0;                // 1d index of 2d diagonal location
  double tmp = 0;                 // used for tmp calculations

  for (int i = 0; i < res->nparms; i++) {
    diagInd = i * (1 + res->nparms);  // gives index of diagonal for 1d flattened array
    adj[i] = 1.0;
    if (!bmdsRes->bounded[i]) {
      bmdsRes->stdErr[i] = sqrt(res->cov[diagInd]);
    }
  }

  // now check if parameters were transformed and modify adj values accordingly
  // if transformed, then multiply adj * derivative of transform (at parm value)
  switch (res->model) {
    case cont_model::hill:
    case cont_model::power:
    case cont_model::funl:
    case cont_model::polynomial:
      // rescale alpha  //at this point alpha has already been rescaled, so no need to use exp(parm)
      // since actual parm is ln(alpha), then gprime(theta) = exp(theta) = exp(ln(alpha)) = alpha
      tmp = res->parms[res->nparms - 1];
      adj[res->nparms - 1] = adj[res->nparms - 1] * tmp * tmp;
      break;
    case cont_model::exp_5:
      // rescale c
      // tmp = exp(res->parms[2]);
      // adj[2] = adj[2]*tmp*tmp;
      break;
    default:
      break;
  }

  // now calculate upper and lower confidence intervals
  for (int i = 0; i < res->nparms; i++) {
    if (bmdsRes->bounded[i]) {
      bmdsRes->lowerConf[i] = BMDS_MISSING;
      bmdsRes->upperConf[i] = BMDS_MISSING;
    } else {
      bmdsRes->stdErr[i] = bmdsRes->stdErr[i] * adj[i];
      bmdsRes->lowerConf[i] = res->parms[i] - bmdsRes->stdErr[i] * BMDS_QNORM;
      bmdsRes->upperConf[i] = res->parms[i] + bmdsRes->stdErr[i] * BMDS_QNORM;
    }
  }
}

void calc_dichoAOD(
    struct dichotomous_analysis *DA, struct dichotomous_model_result *res,
    struct BMDS_results *bmdsRes, struct dicho_AOD *bmdsAOD, struct dichotomous_aod *aod
) {
  deviance_dichotomous(DA, aod);

  bmdsAOD->fullLL = -1 * aod->A1;
  bmdsAOD->nFull = aod->N1;
  bmdsAOD->redLL = -1 * aod->A2;
  bmdsAOD->nRed = aod->N2;
  bmdsAOD->fittedLL = -1 * res->max;
  int bounded = 0;
  for (int i = 0; i < DA->parms; i++) {
    if (bmdsRes->bounded[i]) {
      bounded++;
    }
  }

  bmdsAOD->devFit = 2 * (bmdsAOD->fullLL - bmdsAOD->fittedLL);

  // these fitted model values will be calculated later after bounded parms have been determined
  bmdsAOD->nFit = BMDS_MISSING;
  bmdsAOD->dfFit = BMDS_MISSING;
  bmdsAOD->pvFit = BMDS_MISSING;

  double dev;
  double df;

  bmdsAOD->devRed = dev = 2 * (bmdsAOD->fullLL - bmdsAOD->redLL);
  bmdsAOD->dfRed = df = DA->n - 1;
  if (dev < 0 || df < 0) {
    bmdsAOD->pvRed = BMDS_MISSING;
  } else {
    bmdsAOD->pvRed = 1.0 - gsl_cdf_chisq_P(dev, df);
  }
}

void calc_contAOD(
    struct continuous_analysis *CA, struct continuous_analysis *GOFanal,
    struct continuous_model_result *res, struct BMDS_results *bmdsRes, struct continuous_AOD *aod,
    bool countAllParmsOnBoundary
) {
  continuous_deviance CD;

  if (CA->disttype == distribution::log_normal) {
    estimate_log_normal_aod(CA, &CD);
  } else {
    estimate_normal_aod(CA, &CD);
  }
  // fill aod with results and calculate tests of interest
  aod->LL[0] = -1 * CD.A1;
  aod->nParms[0] = CD.N1;
  aod->LL[1] = -1 * CD.A2;
  aod->nParms[1] = CD.N2;
  // A3 is strictly NCV test.  If CV use results from A1
  if (CA->disttype == distribution::normal_ncv) {
    aod->LL[2] = -1 * CD.A3;
    aod->nParms[2] = CD.N3;
  } else {
    aod->LL[2] = -1 * CD.A1;
    aod->nParms[2] = CD.N1;
  }
  aod->LL[3] = -1 * res->max;
  int bounded = 0;
  for (int i = 0; i < CA->parms; i++) {
    if (bmdsRes->bounded[i]) {
      bounded++;
    }
  }
  if (countAllParmsOnBoundary) {
    aod->nParms[3] = res->nparms;
  } else {
    aod->nParms[3] = res->nparms - bounded;
  }
  aod->LL[4] = -1 * CD.R;
  aod->nParms[4] = CD.NR;

  // add tests of interest
  // TODO:  need to check for bounded parms in A1,A2,A3,R
  double sumN = 0;
  for (int i = 0; i < 5; i++) {
    aod->AIC[i] = 2 * (-1 * aod->LL[i] + aod->nParms[i]);
  }

  if (CA->suff_stat) {
    for (int i = 0; i < CA->n; i++) {
      sumN += CA->n_group[i];
    }
  } else {
    sumN = CA->n;
  }
  aod->addConst = -1 * sumN * log(2 * M_PI) / 2;
  if (CA->disttype == distribution::log_normal) {
    double tmp = 0;
    if (CA->suff_stat) {
      for (int i = 0; i < CA->n; i++) {
        tmp += (log(CA->Y[i]) - log(1 + pow((CA->sd[i] / CA->Y[i]), 2)) / 2) * CA->n_group[i];
      }
    } else {
      GOFanal->disttype =
          distribution::log_normal;          // previous GOFanal is always normal distribution
      bmdsConvertSStat(CA, GOFanal, false);  // recalculate using with lognormal transformation
      double divisorTerm = GOFanal->Y[0];
      // rescale to match BMDS 3.x
      for (int i = 0; i < GOFanal->n; i++) {
        GOFanal->Y[i] /= divisorTerm;
        GOFanal->sd[i] /= divisorTerm;
      }
      // convert from logscale
      double tmpMean, tmpSD;
      for (int i = 0; i < GOFanal->n; i++) {
        tmpMean = GOFanal->Y[i];
        tmpSD = GOFanal->sd[i];
        GOFanal->Y[i] = exp(tmpMean + pow(tmpSD, 2) / 2);
        GOFanal->sd[i] = GOFanal->Y[i] * sqrt(exp(pow(tmpSD, 2)) - 1);

        // reverse response scaling
        GOFanal->Y[i] *= divisorTerm;
        GOFanal->sd[i] *= divisorTerm;

        // convert to log scale
        tmpMean = GOFanal->Y[i];
        tmpSD = GOFanal->sd[i];
        GOFanal->Y[i] = log(tmpMean) - log(1 + pow(tmpSD / tmpMean, 2)) / 2;
        GOFanal->sd[i] = sqrt(log(1 + pow(tmpSD / tmpMean, 2)));

        tmp += GOFanal->Y[i] * GOFanal->n_group[i];
      }
    }
    aod->addConst -= tmp;
  }

  calcTestsOfInterest(aod);
}

void calcTestsOfInterest(struct continuous_AOD *aod) {
  double dev;
  int df;

  // Test #1 - A2 vs Reduced - does mean and/or variance differ across dose groups
  dev = (aod->LL[1] - aod->LL[4]);
  // handle underflow/negative zero
  if (dev < BMDS_EPS) {
    dev = 0.0;
  }
  aod->TOI.llRatio[0] = dev = 2 * dev;

  aod->TOI.DF[0] = df = aod->nParms[1] - aod->nParms[4];
  aod->TOI.pVal[0] =
      (std::isnan(dev) || dev < 0.0 || df < 0.0) ? -1 : 1.0 - gsl_cdf_chisq_P(dev, df);

  // Test #2 - A1 vs A2 - homogeneity of variance across dose groups
  dev = (aod->LL[1] - aod->LL[0]);
  // handle underflow/negative zero
  if (dev < BMDS_EPS) {
    dev = 0.0;
  }
  aod->TOI.llRatio[1] = dev = 2 * dev;
  aod->TOI.DF[1] = df = aod->nParms[1] - aod->nParms[0];
  aod->TOI.pVal[1] =
      (std::isnan(dev) || dev < 0.0 || df < 0.0) ? -1 : 1.0 - gsl_cdf_chisq_P(dev, df);

  // Test #3 - A2 vs A3 - Does the model describe variances adequately
  dev = (aod->LL[1] - aod->LL[2]);
  // handle underflow/negative zero
  if (dev < BMDS_EPS) {
    dev = 0.0;
  }
  aod->TOI.llRatio[2] = dev = 2 * dev;
  aod->TOI.DF[2] = df = aod->nParms[1] - aod->nParms[2];
  aod->TOI.pVal[2] =
      (std::isnan(dev) || dev < 0.0 || df < 0.0) ? -1 : 1.0 - gsl_cdf_chisq_P(dev, df);

  // Test #4 - A3 vs Fitted - does the fitted model describe the obs data adequately
  dev = (aod->LL[2] - aod->LL[3]);
  // handle underflow/negative zero
  if (dev < BMDS_EPS) {
    dev = 0.0;
  }
  aod->TOI.llRatio[3] = dev = 2 * dev;
  aod->TOI.DF[3] = df = aod->nParms[2] - aod->nParms[3];
  aod->TOI.pVal[3] =
      (std::isnan(dev) || dev < 0.0 || df < 0.0) ? -1 : 1.0 - gsl_cdf_chisq_P(dev, df);

  // DOF check for test 4
  if (aod->TOI.DF[3] <= 0) {
    aod->TOI.pVal[3] = BMDS_MISSING;
  }
}

void determineAdvDir(struct continuous_analysis *CA) {
  int n_rows;

  if (n_rows <= 0) {
    CA->isIncreasing = false;
    return;
  }  // handle edge case

  struct continuous_analysis CAnew{};

  std::vector<double> tmpD, tmpY, tmpN, tmpSD;

  if (!CA->suff_stat) {
    // only allocate if actually needed
    tmpD.resize(CA->n);
    tmpY.resize(CA->n);
    tmpN.resize(CA->n);
    tmpSD.resize(CA->n);

    CAnew.doses = tmpD.data();
    CAnew.Y = tmpY.data();
    CAnew.n_group = tmpN.data();
    CAnew.sd = tmpSD.data();
    CAnew.disttype = CA->disttype;

    bmdsConvertSStat(CA, &CAnew, true);
    n_rows = CAnew.n;
  } else {
    // already suff stat
    n_rows = CA->n;
  }

  Eigen::MatrixXd X(n_rows, 2);
  Eigen::VectorXd W_diag(n_rows);  // just store the diagonal
  Eigen::VectorXd Y(n_rows);

  const auto &src = (!CA->suff_stat) ? CAnew : *CA;

  for (int i = 0; i < n_rows; i++) {
    X(i, 0) = 1.0;
    X(i, 1) = src.doses[i];
    W_diag(i) = src.n_group[i];
    Y(i) = src.Y[i];
  }

  Eigen::VectorXd beta = (X.transpose() * W_diag.asDiagonal() * X)
                             .colPivHouseholderQr()
                             .solve(X.transpose() * W_diag.asDiagonal() * Y);

  CA->isIncreasing = (beta(1) > 0);
}

void bmdsConvertSStat(
    struct continuous_analysis *CA, struct continuous_analysis *CAss, bool clean
) {
  // standardize the data
  int n_rows = CA->n;
  int n_cols = CA->suff_stat ? 3 : 1;

  if (!CA->suff_stat) {
    Eigen::MatrixXd Yin(n_rows, n_cols);
    Eigen::MatrixXd Xin(n_rows, 1);
    Eigen::MatrixXd SSTAT, SSTAT_LN, X, Y;
    // copy the original data
    for (int i = 0; i < n_rows; i++) {
      Yin(i, 0) = CA->Y[i];
      Xin(i, 0) = CA->doses[i];
    }
    bool canConvert = convertSStat(Yin, Xin, &SSTAT, &SSTAT_LN, &X);
    bool isLognormal = CAss->disttype == distribution::log_normal;
    if (canConvert) {
      if (clean) {
        if (isLognormal) {
          Y = cleanSuffStat(SSTAT_LN, X, true, false);
        } else {
          Y = cleanSuffStat(SSTAT, X, false, false);
        }
      } else {
        if (isLognormal) {
          Y = SSTAT_LN;
        } else {
          Y = SSTAT;
        }
      }
      n_rows = X.rows();

      for (int i = 0; i < n_rows; i++) {
        CAss->doses[i] = X(i);
        CAss->Y[i] = Y.col(0)[i];
        CAss->n_group[i] = Y.col(1)[i];
        CAss->sd[i] = Y.col(2)[i];
      }
      CAss->n = n_rows;
    }
  } else {
    // already suff_stat, so just copy data to arrays
    for (int i = 0; i < n_rows; i++) {
      CAss->doses[i] = CA->doses[i];
      CAss->Y[i] = CA->Y[i];
      CAss->n_group[i] = CA->n_group[i];
      CAss->sd[i] = CA->sd[i];
      CAss->n = CA->n;
    }
  }
  CAss->model = CA->model;
  CAss->isIncreasing = CA->isIncreasing;
  CAss->BMR = CA->BMR;
  CAss->tail_prob = CA->tail_prob;
  CAss->disttype = CA->disttype;
  CAss->alpha = CA->alpha;
  CAss->samples = CA->samples;
  CAss->degree = CA->degree;
  CAss->burnin = CA->burnin;
  CAss->parms = CA->parms;
  CAss->prior_cols = CA->prior_cols;
}

// replace any double values containing NaN or infinity with BMDS_MISSING
void clean_dicho_results(
    struct dichotomous_model_result *res, struct dichotomous_GOF *gof, struct BMDS_results *bmdsRes,
    struct dicho_AOD *aod
) {
  // dichotomous_model_result
  for (int i = 0; i < res->nparms; i++) {
    cleanDouble(&res->parms[i]);
  }

  for (int i = 0; i < res->nparms * res->nparms; i++) {
    cleanDouble(&res->cov[i]);
  }

  cleanDouble(&res->max);
  cleanDouble(&res->model_df);
  cleanDouble(&res->total_df);
  cleanDouble(&res->bmd);

  for (int i = 0; i < res->dist_numE * 2; i++) {
    cleanDouble(&res->bmd_dist[i]);
  }

  // dichotomous_GOF
  for (int i = 0; i < gof->n; i++) {
    cleanDouble(&gof->expected[i]);
    cleanDouble(&gof->residual[i]);
    cleanDouble(&gof->ebLower[i]);
    cleanDouble(&gof->ebUpper[i]);
  }
  cleanDouble(&gof->test_statistic);
  cleanDouble(&gof->p_value);
  cleanDouble(&gof->df);

  // BMDS_results
  cleanDouble(&bmdsRes->BMD);
  cleanDouble(&bmdsRes->BMDL);
  cleanDouble(&bmdsRes->BMDU);
  cleanDouble(&bmdsRes->AIC);
  cleanDouble(&bmdsRes->BIC_equiv);
  cleanDouble(&bmdsRes->chisq);

  for (int i = 0; i < res->nparms; i++) {
    cleanDouble(&bmdsRes->stdErr[i]);
    cleanDouble(&bmdsRes->lowerConf[i]);
    cleanDouble(&bmdsRes->upperConf[i]);
  }

  // dicho_AOD
  cleanDouble(&aod->fullLL);
  cleanDouble(&aod->redLL);
  cleanDouble(&aod->fittedLL);
  cleanDouble(&aod->devFit);
  cleanDouble(&aod->devRed);
  cleanDouble(&aod->pvFit);
  cleanDouble(&aod->pvRed);
}

void clean_cont_results(
    struct continuous_model_result *res, struct BMDS_results *bmdsRes, struct continuous_AOD *aod,
    struct continuous_GOF *gof
) {
  // continuous_model_result
  for (int i = 0; i < res->nparms; i++) {
    cleanDouble(&res->parms[i]);
  }
  for (int i = 0; i < res->nparms * res->nparms; i++) {
    cleanDouble(&res->cov[i]);
  }

  cleanDouble(&res->max);
  cleanDouble(&res->model_df);
  cleanDouble(&res->total_df);
  cleanDouble(&res->bmd);
  for (int i = 0; i < res->dist_numE * 2; i++) {
    cleanDouble(&res->bmd_dist[i]);
  }

  // BMDS_results
  cleanDouble(&bmdsRes->BMD);
  cleanDouble(&bmdsRes->BMDL);
  cleanDouble(&bmdsRes->BMDU);
  cleanDouble(&bmdsRes->AIC);
  cleanDouble(&bmdsRes->BIC_equiv);
  cleanDouble(&bmdsRes->chisq);
  for (int i = 0; i < res->nparms; i++) {
    cleanDouble(&bmdsRes->stdErr[i]);
    cleanDouble(&bmdsRes->lowerConf[i]);
    cleanDouble(&bmdsRes->upperConf[i]);
  }

  // continuous_AOD and testsOfInterest
  for (int i = 0; i < 5; i++) {
    cleanDouble(&aod->LL[i]);
    cleanDouble(&aod->AIC[i]);
    for (int j = 0; j < 4; j++) {
      cleanDouble(&aod->TOI.llRatio[j]);
      cleanDouble(&aod->TOI.DF[j]);
      cleanDouble(&aod->TOI.pVal[j]);
    }
  }
  cleanDouble(&aod->addConst);

  // continuous_GOF
  for (int i = 0; i < gof->n; i++) {
    cleanDouble(&gof->dose[i]);
    cleanDouble(&gof->size[i]);
    cleanDouble(&gof->estMean[i]);
    cleanDouble(&gof->calcMean[i]);
    cleanDouble(&gof->obsMean[i]);
    cleanDouble(&gof->estSD[i]);
    cleanDouble(&gof->calcSD[i]);
    cleanDouble(&gof->obsSD[i]);
    cleanDouble(&gof->res[i]);
    cleanDouble(&gof->ebLower[i]);
    cleanDouble(&gof->ebUpper[i]);
  }
}

void cleanFitResult(fitResult *loudRes) {
  cleanDouble(&loudRes->int_factor);
  cleanDouble(&loudRes->waic);
  cleanDouble(&loudRes->pval);
  cleanDouble(&loudRes->ll);
  for (int i = 0; i < loudRes->parms.rows(); i++) {
    for (int j = 0; j < loudRes->parms.cols(); j++) {
      cleanDouble(&loudRes->parms(i, j));
    }
  }
  for (int i = 0; i < loudRes->R.rows(); i++) {
    for (int j = 0; j < loudRes->R.cols(); j++) {
      cleanDouble(&loudRes->R(i, j));
    }
  }
  for (int i = 0; i < loudRes->BMD.size(); i++) {
    cleanDouble(&loudRes->BMD[i]);
  }
}

// used for LOUD results
void clean_cont_MA_results(struct python_continuousMA_result *res) {
  // python_continuousMA_result
  for (int i = 0; i < res->bmd_dist.size(); i++) {
    cleanDouble(&res->bmd_dist[i]);
  }
  for (int i = 0; i < res->nmodels; i++) {
    cleanDouble(&res->post_probs[i]);
    // python_continuous_model_result
    for (int j = 0; j < res->models[i].parms.size(); j++) {
      cleanDouble(&res->models[i].parms[j]);
    }
    for (int j = 0; j < res->models[i].bmd_dist.size(); j++) {
      cleanDouble(&res->models[i].bmd_dist[j]);
    }
    cleanDouble(&res->models[i].ess);
    cleanDouble(&res->models[i].bmd);
  }

  struct BMDSMA_results bmdsRes = res->bmdsRes;

  // BMDSMA_results
  cleanDouble(&bmdsRes.BMD_MA);
  cleanDouble(&bmdsRes.BMDL_MA);
  cleanDouble(&bmdsRes.BMDU_MA);
  for (int i = 0; i < res->nmodels; i++) {
    cleanDouble(&bmdsRes.BMD[i]);
    cleanDouble(&bmdsRes.BMDL[i]);
    cleanDouble(&bmdsRes.BMDU[i]);
  }

  // Loud fitResult
  for (int k = 0; k < res->nmodels; k++) {
    cleanFitResult(&res->models[k].combinedLoudRes);
    int chains = res->models[k].loudRes.size();
    for (int chain = 0; chain < chains; chain++) {
      struct fitResult &loudRes = res->models[k].loudRes[chain];
      cleanFitResult(&loudRes);
    }
  }
}

// used for LOUD results
void clean_dicho_MA_results(struct python_dichotomousMA_result *res) {
  // python_dichotomousMA_result
  for (int i = 0; i < res->bmd_dist.size(); i++) {
    cleanDouble(&res->bmd_dist[i]);
  }
  for (int i = 0; i < res->nmodels; i++) {
    cleanDouble(&res->post_probs[i]);
    // python_continuous_model_result
    for (int j = 0; j < res->models[i].parms.size(); j++) {
      cleanDouble(&res->models[i].parms[j]);
    }
    for (int j = 0; j < res->models[i].bmd_dist.size(); j++) {
      cleanDouble(&res->models[i].bmd_dist[j]);
    }
    cleanDouble(&res->models[i].ess);
    cleanDouble(&res->models[i].bmd);
  }

  struct BMDSMA_results bmdsRes = res->bmdsRes;

  // BMDSMA_results
  cleanDouble(&bmdsRes.BMD_MA);
  cleanDouble(&bmdsRes.BMDL_MA);
  cleanDouble(&bmdsRes.BMDU_MA);
  for (int i = 0; i < res->nmodels; i++) {
    cleanDouble(&bmdsRes.BMD[i]);
    cleanDouble(&bmdsRes.BMDL[i]);
    cleanDouble(&bmdsRes.BMDU[i]);
  }

  // Loud fitResult
  for (int k = 0; k < res->nmodels; k++) {
    cleanFitResult(&res->models[k].combinedLoudRes);
    int chains = res->models[k].loudRes.size();
    for (int chain = 0; chain < chains; chain++) {
      struct fitResult &loudRes = res->models[k].loudRes[chain];
      cleanFitResult(&loudRes);
    }
  }
}

void clean_dicho_MA_results(struct dichotomousMA_result *res, struct BMDSMA_results *bmdsRes) {
  // dichotomousMA_result
  for (int i = 0; i < res->nmodels; i++) {
    cleanDouble(&res->post_probs[i]);
    for (int j = 0; j < res->models[i]->nparms; j++) {
      cleanDouble(&res->models[i]->parms[j]);
    }
    for (int j = 0; j < res->models[i]->nparms * res->models[i]->nparms; j++) {
      cleanDouble(&res->models[i]->cov[j]);
    }
    cleanDouble(&res->models[i]->max);
    cleanDouble(&res->models[i]->model_df);
    cleanDouble(&res->models[i]->total_df);
    cleanDouble(&res->models[i]->bmd);
    for (int j = 0; j < res->models[i]->dist_numE * 2; j++) {
      cleanDouble(&res->models[i]->bmd_dist[j]);
    }
  }
  for (int i = 0; i < res->dist_numE * 2; i++) {
    cleanDouble(&res->bmd_dist[i]);
  }

  // BMDSMA_results
  cleanDouble(&bmdsRes->BMD_MA);
  cleanDouble(&bmdsRes->BMDL_MA);
  cleanDouble(&bmdsRes->BMDU_MA);
  for (int i = 0; i < res->nmodels; i++) {
    cleanDouble(&bmdsRes->BMD[i]);
    cleanDouble(&bmdsRes->BMDL[i]);
    cleanDouble(&bmdsRes->BMDU[i]);
  }
}

void clean_multitumor_results(struct python_multitumor_result *res) {
  cleanDouble(&res->BMD);
  cleanDouble(&res->BMDL);
  cleanDouble(&res->BMDU);
  cleanDouble(&res->slopeFactor);
  cleanDouble(&res->combined_LL);
  cleanDouble(&res->combined_LL_const);
}

void clean_nested_results(struct python_nested_result *res) {
  // python_nested_result
  for (int i = 0; i < res->nparms; i++) {
    cleanDouble(&res->parms[i]);
  }
  for (int i = 0; i < res->cov.size(); i++) {
    cleanDouble(&res->cov[i]);
  }
  cleanDouble(&res->model_df);
  cleanDouble(&res->bmd);
  cleanDouble(&res->fixedLSC);
  cleanDouble(&res->LL);
  cleanDouble(&res->combPVal);

  // BMDS_results
  cleanDouble(&res->bmdsRes.BMD);
  cleanDouble(&res->bmdsRes.BMDL);
  cleanDouble(&res->bmdsRes.BMDU);
  cleanDouble(&res->bmdsRes.AIC);
  cleanDouble(&res->bmdsRes.BIC_equiv);
  cleanDouble(&res->bmdsRes.chisq);
  // for (int i = 0; i < res->nparms; i++) {
  //   cleanDouble(&res->bmdsRes.stdErr[i]);
  //   cleanDouble(&res->bmdsRes.lowerConf[i]);
  //   cleanDouble(&res->bmdsRes.upperConf[i]);
  // }

  // nestedLitterData
  int numBootRuns = res->boot.pVal.size();
  for (int i = 0; i < numBootRuns; i++) {
    cleanDouble(&res->boot.pVal[i]);
    cleanDouble(&res->boot.perc50[i]);
    cleanDouble(&res->boot.perc90[i]);
    cleanDouble(&res->boot.perc95[i]);
    cleanDouble(&res->boot.perc99[i]);
  }

  // nestedBootstrap
  int numRows = res->litter.dose.size();
  for (int i = 0; i < numRows; i++) {
    cleanDouble(&res->litter.dose[i]);
    cleanDouble(&res->litter.LSC[i]);
    cleanDouble(&res->litter.estProb[i]);
    cleanDouble(&res->litter.litterSize[i]);
    cleanDouble(&res->litter.expected[i]);
    cleanDouble(&res->litter.SR[i]);
  }
  cleanDouble(&res->litter.chiSq);

  // nestedReducedData
  for (int i = 0; i < numRows; i++) {
    cleanDouble(&res->reduced.dose[i]);
    cleanDouble(&res->reduced.propAffect[i]);
    cleanDouble(&res->reduced.lowerConf[i]);
    cleanDouble(&res->reduced.upperConf[i]);
  }

  // nestedSRData
  cleanDouble(&res->srData.minSR);
  cleanDouble(&res->srData.avgSR);
  cleanDouble(&res->srData.maxSR);
  cleanDouble(&res->srData.minAbsSR);
  cleanDouble(&res->srData.avgAbsSR);
  cleanDouble(&res->srData.maxAbsSR);
}

// replace any double values containing NaN or infinity with BMDS_MISSING
void cleanDouble(double *val) {
  if (!isfinite(*val)) {
    *val = BMDS_MISSING;
  }
}

string BMDS_ENTRY_API __stdcall version() { return BMDS_VERSION; }

// conversion methods to and from python

void convertToPythonDichoRes(
    struct dichotomous_model_result *res, struct python_dichotomous_model_result *pyRes
) {
  if (res == nullptr || pyRes == nullptr) {
    throw std::invalid_argument("Null pointer passed to convertToPythonDichoRes");
  }

  if (res->nparms < 0 || res->dist_numE < 0) {
    throw std::out_of_range("Array element count cannot be negative");
  }

  const std::size_t nparms = static_cast<std::size_t>(res->nparms);
  const std::size_t dist_numE = static_cast<std::size_t>(res->dist_numE);

  if (nparms > 0 && nparms > (std::numeric_limits<std::size_t>::max)() / nparms) {
    throw std::overflow_error("Covariance matrix size overflow");
  }
  if (dist_numE > (std::numeric_limits<std::size_t>::max)() / 2) {
    throw std::overflow_error("bmd_dist array size overflow");
  }

  const std::size_t cov_size = nparms * nparms;
  const std::size_t bmd_dist_size = dist_numE * 2;

  if (nparms > 0 && (res->parms == nullptr || res->cov == nullptr)) {
    throw std::invalid_argument("Null array pointer with non-zero nparms");
  }
  if (bmd_dist_size > 0 && res->bmd_dist == nullptr) {
    throw std::invalid_argument("Null bmd_dist pointer with non-zero dist_numE");
  }

  // Verify destination pyRes vectors were pre-sized to match the expected bounds
  if (pyRes->parms.size() != nparms) {
    throw std::length_error("pyRes->parms size does not match res->nparms");
  }
  if (pyRes->cov.size() != cov_size) {
    throw std::length_error("pyRes->cov size does not match res->nparms^2");
  }
  if (pyRes->bmd_dist.size() != bmd_dist_size) {
    throw std::length_error("pyRes->bmd_dist size does not match res->dist_numE * 2");
  }

  pyRes->model = res->model;
  pyRes->nparms = res->nparms;

  if (nparms > 0) {
    pyRes->parms.assign(res->parms, res->parms + res->nparms);
    pyRes->cov.assign(res->cov, res->cov + res->nparms * res->nparms);
  } else {
    pyRes->parms.clear();
    pyRes->cov.clear();
  }

  pyRes->max = res->max;
  pyRes->dist_numE = res->dist_numE;
  pyRes->model_df = res->model_df;
  pyRes->total_df = res->total_df;

  if (bmd_dist_size > 0) {
    pyRes->bmd_dist.assign(res->bmd_dist, res->bmd_dist + res->dist_numE * 2);
  } else {
    pyRes->bmd_dist.clear();
  }

  pyRes->bmd = res->bmd;
  pyRes->gof_p_value = res->gof_p_value;
  pyRes->gof_chi_sqr_statistic = res->gof_chi_sqr_statistic;
}

void convertFromPythonDichoAnalysis(
    struct dichotomous_analysis *anal, struct python_dichotomous_analysis *pyAnal
) {
  if (anal == nullptr || pyAnal == nullptr) {
    throw std::invalid_argument("Null pointer passed to convertFromPythonDichoAnalysis");
  }

  // Validate non-negative counts
  if (pyAnal->n < 0 || pyAnal->parms < 0 || pyAnal->prior_cols < 0) {
    throw std::out_of_range("Array element count cannot be negative");
  }

  const std::size_t n = static_cast<std::size_t>(pyAnal->n);
  const std::size_t parms = static_cast<std::size_t>(pyAnal->parms);
  const std::size_t prior_cols = static_cast<std::size_t>(pyAnal->prior_cols);

  // Check for integer overflow before computing prior array size
  if (parms > 0 && prior_cols > (std::numeric_limits<std::size_t>::max)() / parms) {
    throw std::overflow_error("Prior matrix size overflow");
  }
  const std::size_t prior_size = parms * prior_cols;

  // Validate source vector sizes match expected counts
  if (pyAnal->Y.size() != n || pyAnal->doses.size() != n || pyAnal->n_group.size() != n) {
    throw std::length_error("pyAnal Y, doses, or n_group size does not match pyAnal->n");
  }
  if (pyAnal->prior.size() != prior_size) {
    throw std::length_error("pyAnal->prior size does not match pyAnal->parms * pyAnal->prior_cols");
  }

  // Validate destination raw pointers before writing
  if (n > 0 && (anal->Y == nullptr || anal->doses == nullptr || anal->n_group == nullptr)) {
    throw std::invalid_argument("Null destination array pointer with non-zero pyAnal->n");
  }
  if (prior_size > 0 && anal->prior == nullptr) {
    throw std::invalid_argument("Null destination prior pointer with non-zero prior size");
  }

  anal->model = pyAnal->model;
  anal->n = pyAnal->n;
  anal->BMD_type = pyAnal->BMD_type;
  anal->BMR = pyAnal->BMR;
  anal->alpha = pyAnal->alpha;
  anal->degree = pyAnal->degree;
  anal->samples = pyAnal->samples;
  anal->burnin = pyAnal->burnin;
  anal->parms = pyAnal->parms;
  anal->prior_cols = pyAnal->prior_cols;

  if (n > 0) {
    std::copy(pyAnal->Y.begin(), pyAnal->Y.end(), anal->Y);
    std::copy(pyAnal->doses.begin(), pyAnal->doses.end(), anal->doses);
    std::copy(pyAnal->n_group.begin(), pyAnal->n_group.end(), anal->n_group);
  }

  if (prior_size > 0) {
    std::copy(pyAnal->prior.begin(), pyAnal->prior.end(), anal->prior);
  }
}

void convertFromPythonDichoRes(
    struct dichotomous_model_result *res, struct python_dichotomous_model_result *pyRes
) {
  if (res == nullptr || pyRes == nullptr) {
    throw std::invalid_argument("Null pointer passed to convertFromPythonDichoRes");
  }

  // Validate non-negative counts
  if (pyRes->nparms < 0 || pyRes->dist_numE < 0) {
    throw std::out_of_range("Array element count cannot be negative");
  }

  const std::size_t nparms = static_cast<std::size_t>(pyRes->nparms);
  const std::size_t dist_numE = static_cast<std::size_t>(pyRes->dist_numE);

  // Check for integer overflow before computing array sizes
  if (nparms > 0 && nparms > (std::numeric_limits<std::size_t>::max)() / nparms) {
    throw std::overflow_error("Covariance matrix size overflow");
  }
  if (dist_numE > (std::numeric_limits<std::size_t>::max)() / 2) {
    throw std::overflow_error("bmd_dist array size overflow");
  }

  const std::size_t cov_size = nparms * nparms;
  const std::size_t bmd_dist_size = dist_numE * 2;

  // Validate source vector sizes match expected counts (prevents buffer overflow on res->*)
  if (pyRes->parms.size() != nparms) {
    throw std::length_error("pyRes->parms size does not match pyRes->nparms");
  }
  if (pyRes->cov.size() != cov_size) {
    throw std::length_error("pyRes->cov size does not match pyRes->nparms^2");
  }
  if (pyRes->bmd_dist.size() != bmd_dist_size) {
    throw std::length_error("pyRes->bmd_dist size does not match pyRes->dist_numE * 2");
  }

  // Validate destination raw pointers before writing
  if (nparms > 0 && (res->parms == nullptr || res->cov == nullptr)) {
    throw std::invalid_argument("Null destination array pointer with non-zero pyRes->nparms");
  }
  if (bmd_dist_size > 0 && res->bmd_dist == nullptr) {
    throw std::invalid_argument("Null destination bmd_dist pointer with non-zero pyRes->dist_numE");
  }

  res->model = pyRes->model;
  res->nparms = pyRes->nparms;
  res->max = pyRes->max;
  res->dist_numE = pyRes->dist_numE;
  res->model_df = pyRes->model_df;
  res->total_df = pyRes->total_df;
  res->bmd = pyRes->bmd;
  res->gof_p_value = pyRes->gof_p_value;
  res->gof_chi_sqr_statistic = pyRes->gof_chi_sqr_statistic;
  // arrays & vectors
  if (nparms > 0) {
    std::copy(pyRes->parms.begin(), pyRes->parms.end(), res->parms);
    std::copy(pyRes->cov.begin(), pyRes->cov.end(), res->cov);
  }

  if (bmd_dist_size > 0) {
    std::copy(pyRes->bmd_dist.begin(), pyRes->bmd_dist.end(), res->bmd_dist);
  }
}

void convertFromPythonDichoMAAnalysis(
    struct dichotomousMA_analysis *MA, struct python_dichotomousMA_analysis *pyMA
) {
  if (MA == nullptr || pyMA == nullptr) {
    throw std::invalid_argument("Null pointer passed to convertFromPythonDichoMAAnalysis");
  }

  // Validate non-negative model count
  if (pyMA->nmodels < 0) {
    throw std::out_of_range("pyMA->nmodels cannot be negative");
  }

  const std::size_t nmodels = static_cast<std::size_t>(pyMA->nmodels);

  // Validate all per-model vector sizes match nmodels
  if (pyMA->priors.size() != nmodels) {
    throw std::length_error("pyMA->priors size does not match pyMA->nmodels");
  }
  if (pyMA->nparms.size() != nmodels) {
    throw std::length_error("pyMA->nparms size does not match pyMA->nmodels");
  }
  if (pyMA->actual_parms.size() != nmodels) {
    throw std::length_error("pyMA->actual_parms size does not match pyMA->nmodels");
  }
  if (pyMA->prior_cols.size() != nmodels) {
    throw std::length_error("pyMA->prior_cols size does not match pyMA->nmodels");
  }
  if (pyMA->models.size() != nmodels) {
    throw std::length_error("pyMA->models size does not match pyMA->nmodels");
  }
  if (pyMA->modelPriors.size() != nmodels) {
    throw std::length_error("pyMA->modelPriors size does not match pyMA->nmodels");
  }

  // Validate destination pointer array and inner prior matrix dimensions
  if (nmodels > 0 && MA->priors == nullptr) {
    throw std::invalid_argument("Null MA->priors pointer with non-zero pyMA->nmodels");
  }

  for (std::size_t i = 0; i < nmodels; ++i) {
    if (pyMA->nparms[i] < 0 || pyMA->prior_cols[i] < 0) {
      throw std::out_of_range("pyMA->nparms or pyMA->prior_cols element cannot be negative");
    }

    const std::size_t nparms = static_cast<std::size_t>(pyMA->nparms[i]);
    const std::size_t prior_cols = static_cast<std::size_t>(pyMA->prior_cols[i]);

    if (nparms > 0 && prior_cols > (std::numeric_limits<std::size_t>::max)() / nparms) {
      throw std::overflow_error("Model prior matrix size overflow");
    }

    if (pyMA->priors[i].size() != nparms * prior_cols) {
      throw std::length_error("pyMA->priors[i] size does not match nparms[i] * prior_cols[i]");
    }
  }

  MA->nmodels = pyMA->nmodels;
  for (std::size_t i = 0; i < nmodels; ++i) {
    MA->priors[i] = pyMA->priors[i].empty() ? nullptr : pyMA->priors[i].data();
  }
  MA->nparms = pyMA->nparms.empty() ? nullptr : pyMA->nparms.data();
  MA->actual_parms = pyMA->actual_parms.empty() ? nullptr : pyMA->actual_parms.data();
  MA->prior_cols = pyMA->prior_cols.empty() ? nullptr : pyMA->prior_cols.data();
  MA->models = pyMA->models.empty() ? nullptr : pyMA->models.data();
  MA->modelPriors = pyMA->modelPriors.empty() ? nullptr : pyMA->modelPriors.data();
}

void convertFromPythonDichoMARes(
    struct dichotomousMA_result *res, struct python_dichotomousMA_result *pyRes
) {
  if (res == nullptr || pyRes == nullptr) {
    throw std::invalid_argument("Null pointer passed to convertFromPythonDichoMARes");
  }

  // Validate non-negative counts
  if (pyRes->nmodels < 0 || pyRes->dist_numE < 0) {
    throw std::out_of_range("pyRes->nmodels or pyRes->dist_numE cannot be negative");
  }

  const std::size_t nmodels = static_cast<std::size_t>(pyRes->nmodels);
  const std::size_t dist_numE = static_cast<std::size_t>(pyRes->dist_numE);

  // Check for integer overflow before computing bmd_dist size
  if (dist_numE > (std::numeric_limits<std::size_t>::max)() / 2) {
    throw std::overflow_error("bmd_dist array size overflow");
  }
  const std::size_t bmd_dist_size = dist_numE * 2;

  // Validate vector sizes match expected counts
  if (pyRes->models.size() != nmodels) {
    throw std::length_error("pyRes->models size does not match pyRes->nmodels");
  }
  if (pyRes->post_probs.size() != nmodels) {
    throw std::length_error("pyRes->post_probs size does not match pyRes->nmodels");
  }
  if (pyRes->bmd_dist.size() != bmd_dist_size) {
    throw std::length_error("pyRes->bmd_dist size does not match pyRes->dist_numE * 2");
  }

  // Validate destination pointer array before dereferencing res->models[i]
  if (nmodels > 0 && res->models == nullptr) {
    throw std::invalid_argument("Null res->models pointer with non-zero pyRes->nmodels");
  }

  res->nmodels = pyRes->nmodels;
  for (std::size_t i = 0; i < nmodels; ++i) {
    if (res->models[i] == nullptr) {
      throw std::invalid_argument("Null res->models[i] element pointer");
    }
    convertFromPythonDichoRes(res->models[i], &pyRes->models[i]);
  }

  res->dist_numE = pyRes->dist_numE;
  res->post_probs = pyRes->post_probs.empty() ? nullptr : pyRes->post_probs.data();
  res->bmd_dist = pyRes->bmd_dist.empty() ? nullptr : pyRes->bmd_dist.data();
}

void convertFromPythonContAnalysis(
    struct continuous_analysis *anal, struct python_continuous_analysis *pyAnal
) {
  if (anal == nullptr || pyAnal == nullptr) {
    throw std::invalid_argument("Null pointer passed to convertFromPythonContAnalysis");
  }

  // Validate non-negative counts
  if (pyAnal->n < 0 || pyAnal->parms < 0 || pyAnal->prior_cols < 0) {
    throw std::out_of_range("Array element count cannot be negative");
  }

  const std::size_t n = static_cast<std::size_t>(pyAnal->n);
  const std::size_t parms = static_cast<std::size_t>(pyAnal->parms);
  const std::size_t prior_cols = static_cast<std::size_t>(pyAnal->prior_cols);

  // Check for integer overflow before computing prior array size
  if (parms > 0 && prior_cols > (std::numeric_limits<std::size_t>::max)() / parms) {
    throw std::overflow_error("Prior matrix size overflow");
  }
  const std::size_t prior_size = parms * prior_cols;

  // Validate source vector sizes match expected counts
  if (pyAnal->Y.size() != n || pyAnal->doses.size() != n) {
    throw std::length_error("pyAnal->Y or pyAnal->doses size does not match pyAnal->n");
  }

  if (pyAnal->suff_stat) {
    if (pyAnal->n_group.size() != n || pyAnal->sd.size() != n) {
      throw std::length_error(
          "pyAnal->n_group or pyAnal->sd size does not match pyAnal->n when suff_stat is true"
      );
    }
  }

  if (pyAnal->prior.size() != prior_size) {
    throw std::length_error("pyAnal->prior size does not match pyAnal->parms * pyAnal->prior_cols");
  }

  // Validate destination raw pointers before writing
  if (n > 0) {
    if (anal->Y == nullptr || anal->doses == nullptr) {
      throw std::invalid_argument("Null destination Y or doses pointer with non-zero pyAnal->n");
    }
    if (pyAnal->suff_stat && (anal->n_group == nullptr || anal->sd == nullptr)) {
      throw std::invalid_argument(
          "Null destination n_group or sd pointer when suff_stat is true and pyAnal->n > 0"
      );
    }
  }

  if (prior_size > 0 && anal->prior == nullptr) {
    throw std::invalid_argument("Null destination prior pointer with non-zero prior size");
  }

  anal->model = pyAnal->model;
  anal->n = pyAnal->n;
  anal->BMD_type = pyAnal->BMD_type;
  anal->isIncreasing = pyAnal->isIncreasing;
  anal->BMR = pyAnal->BMR;
  anal->tail_prob = pyAnal->tail_prob;
  anal->disttype = pyAnal->disttype;
  anal->alpha = pyAnal->alpha;
  anal->degree = pyAnal->degree;
  anal->samples = pyAnal->samples;
  anal->burnin = pyAnal->burnin;
  anal->parms = pyAnal->parms;
  anal->prior_cols = pyAnal->prior_cols;
  anal->transform_dose = pyAnal->transform_dose;
  anal->suff_stat = pyAnal->suff_stat;

  if (n > 0) {
    std::copy(pyAnal->Y.begin(), pyAnal->Y.end(), anal->Y);
    std::copy(pyAnal->doses.begin(), pyAnal->doses.end(), anal->doses);

    if (pyAnal->suff_stat) {
      std::copy(pyAnal->n_group.begin(), pyAnal->n_group.end(), anal->n_group);
      std::copy(pyAnal->sd.begin(), pyAnal->sd.end(), anal->sd);
    }
  }

  if (prior_size > 0) {
    std::copy(pyAnal->prior.begin(), pyAnal->prior.end(), anal->prior);
  }
}

void convertFromPythonContRes(
    struct continuous_model_result *res, struct python_continuous_model_result *pyRes
) {
  if (res == nullptr || pyRes == nullptr) {
    throw std::invalid_argument("Null pointer passed to convertFromPythonContRes");
  }

  // Validate non-negative counts
  if (pyRes->nparms < 0 || pyRes->dist_numE < 0) {
    throw std::out_of_range("Array element count cannot be negative");
  }

  const std::size_t nparms = static_cast<std::size_t>(pyRes->nparms);
  const std::size_t dist_numE = static_cast<std::size_t>(pyRes->dist_numE);

  // Check for integer overflow before computing array sizes
  if (nparms > 0 && nparms > (std::numeric_limits<std::size_t>::max)() / nparms) {
    throw std::overflow_error("Covariance matrix size overflow");
  }
  if (dist_numE > (std::numeric_limits<std::size_t>::max)() / 2) {
    throw std::overflow_error("bmd_dist array size overflow");
  }

  const std::size_t cov_size = nparms * nparms;
  const std::size_t bmd_dist_size = dist_numE * 2;

  // Validate source vector sizes match expected counts (prevents buffer overflow on res->*)
  if (pyRes->parms.size() != nparms) {
    throw std::length_error("pyRes->parms size does not match pyRes->nparms");
  }
  if (pyRes->cov.size() != cov_size) {
    throw std::length_error("pyRes->cov size does not match pyRes->nparms^2");
  }
  if (pyRes->bmd_dist.size() != bmd_dist_size) {
    throw std::length_error("pyRes->bmd_dist size does not match pyRes->dist_numE * 2");
  }

  // Validate destination raw pointers before writing
  if (nparms > 0 && (res->parms == nullptr || res->cov == nullptr)) {
    throw std::invalid_argument("Null destination array pointer with non-zero pyRes->nparms");
  }
  if (bmd_dist_size > 0 && res->bmd_dist == nullptr) {
    throw std::invalid_argument("Null destination bmd_dist pointer with non-zero pyRes->dist_numE");
  }

  res->model = pyRes->model;
  res->dist = pyRes->dist;
  res->nparms = pyRes->nparms;
  res->max = pyRes->max;
  res->dist_numE = pyRes->dist_numE;
  res->model_df = pyRes->model_df;
  res->total_df = pyRes->total_df;
  res->bmd = pyRes->bmd;
  // arrays & vectors
  if (nparms > 0) {
    std::copy(pyRes->parms.begin(), pyRes->parms.end(), res->parms);
    std::copy(pyRes->cov.begin(), pyRes->cov.end(), res->cov);
  }

  if (bmd_dist_size > 0) {
    std::copy(pyRes->bmd_dist.begin(), pyRes->bmd_dist.end(), res->bmd_dist);
  }
}

void convertToPythonContRes(
    struct continuous_model_result *res, struct python_continuous_model_result *pyRes
) {
  if (res == nullptr || pyRes == nullptr) {
    throw std::invalid_argument("Null pointer passed to convertToPythonContRes");
  }

  // Validate non-negative counts
  if (res->nparms < 0 || res->dist_numE < 0) {
    throw std::out_of_range("Array element count cannot be negative");
  }

  const std::size_t nparms = static_cast<std::size_t>(res->nparms);
  const std::size_t dist_numE = static_cast<std::size_t>(res->dist_numE);

  // Check for integer overflow before computing array lengths
  if (nparms > 0 && nparms > (std::numeric_limits<std::size_t>::max)() / nparms) {
    throw std::overflow_error("Covariance matrix size overflow");
  }
  if (dist_numE > (std::numeric_limits<std::size_t>::max)() / 2) {
    throw std::overflow_error("bmd_dist array size overflow");
  }

  const std::size_t cov_size = nparms * nparms;
  const std::size_t bmd_dist_size = dist_numE * 2;

  // Validate source pointers before pointer arithmetic
  if (nparms > 0 && (res->parms == nullptr || res->cov == nullptr)) {
    throw std::invalid_argument("Null array pointer with non-zero nparms");
  }
  if (bmd_dist_size > 0 && res->bmd_dist == nullptr) {
    throw std::invalid_argument("Null bmd_dist pointer with non-zero dist_numE");
  }

  // Verify destination pyRes vectors were pre-sized to match the expected bounds
  if (pyRes->parms.size() != nparms) {
    throw std::length_error("pyRes->parms size does not match res->nparms");
  }
  if (pyRes->cov.size() != cov_size) {
    throw std::length_error("pyRes->cov size does not match res->nparms^2");
  }
  if (pyRes->bmd_dist.size() != bmd_dist_size) {
    throw std::length_error("pyRes->bmd_dist size does not match res->dist_numE * 2");
  }

  pyRes->model = res->model;
  pyRes->dist = res->dist;
  pyRes->nparms = res->nparms;
  if (nparms > 0) {
    pyRes->parms.assign(res->parms, res->parms + nparms);
    pyRes->cov.assign(res->cov, res->cov + cov_size);
  } else {
    pyRes->parms.clear();
    pyRes->cov.clear();
  }
  pyRes->max = res->max;
  pyRes->dist_numE = res->dist_numE;
  pyRes->model_df = res->model_df;
  pyRes->total_df = res->total_df;
  if (bmd_dist_size > 0) {
    pyRes->bmd_dist.assign(res->bmd_dist, res->bmd_dist + bmd_dist_size);
  } else {
    pyRes->bmd_dist.clear();
  }
  pyRes->bmd = res->bmd;
}

void BMDS_ENTRY_API __stdcall pythonBMDSDicho(
    struct python_dichotomous_analysis *pyAnal, struct python_dichotomous_model_result *pyRes
) {
  if (pyAnal == nullptr || pyRes == nullptr) {
    throw std::invalid_argument("Null pointer passed to pythonBMDSDicho");
  }

  // Validate counts before computing sizes or allocating buffers
  if (pyAnal->n < 0 || pyAnal->parms < 0 || pyAnal->prior_cols < 0) {
    throw std::out_of_range("pyAnal array counts cannot be negative");
  }
  if (pyRes->nparms < 0 || pyRes->dist_numE < 0) {
    throw std::out_of_range("pyRes array counts cannot be negative");
  }

  const std::size_t n = static_cast<std::size_t>(pyAnal->n);
  const std::size_t parms = static_cast<std::size_t>(pyAnal->parms);
  const std::size_t prior_cols = static_cast<std::size_t>(pyAnal->prior_cols);
  const std::size_t nparms = static_cast<std::size_t>(pyRes->nparms);
  const std::size_t dist_numE = static_cast<std::size_t>(pyRes->dist_numE);

  // Check for integer overflow before computing buffer sizes
  if (parms > 0 && prior_cols > (std::numeric_limits<std::size_t>::max)() / parms) {
    throw std::overflow_error("pyAnal prior matrix size overflow");
  }
  if (nparms > 0 && nparms > (std::numeric_limits<std::size_t>::max)() / nparms) {
    throw std::overflow_error("pyRes covariance matrix size overflow");
  }
  if (dist_numE > (std::numeric_limits<std::size_t>::max)() / 2) {
    throw std::overflow_error("pyRes bmd_dist size overflow");
  }

  const std::size_t prior_size = parms * prior_cols;
  const std::size_t cov_size = nparms * nparms;
  const std::size_t bmd_dist_size = dist_numE * 2;

  // Allocate buffers for dichotomous_analysis
  std::vector<double> anal_Y_storage(n);
  std::vector<double> anal_doses_storage(n);
  std::vector<double> anal_n_group_storage(n);
  std::vector<double> anal_prior_storage(prior_size);

  dichotomous_analysis anal{};
  anal.Y = anal_Y_storage.empty() ? nullptr : anal_Y_storage.data();
  anal.doses = anal_doses_storage.empty() ? nullptr : anal_doses_storage.data();
  anal.n_group = anal_n_group_storage.empty() ? nullptr : anal_n_group_storage.data();
  anal.prior = anal_prior_storage.empty() ? nullptr : anal_prior_storage.data();

  convertFromPythonDichoAnalysis(&anal, pyAnal);

  // Allocate buffers for dichotomous_model_result
  std::vector<double> res_parms_storage(nparms);
  std::vector<double> res_cov_storage(cov_size);
  std::vector<double> res_bmd_dist_storage(bmd_dist_size);

  dichotomous_model_result res{};
  res.parms = res_parms_storage.empty() ? nullptr : res_parms_storage.data();
  res.cov = res_cov_storage.empty() ? nullptr : res_cov_storage.data();
  res.bmd_dist = res_bmd_dist_storage.empty() ? nullptr : res_bmd_dist_storage.data();

  convertFromPythonDichoRes(&res, pyRes);

  runBMDSDichoAnalysis(
      &anal, &res, &pyRes->gof, &pyRes->bmdsRes, &pyRes->aod, &pyAnal->countAllParmsOnBoundary
  );

  // Validate output counts don't exceed allocated buffer sizes before copying back
  if (res.nparms < 0 || static_cast<std::size_t>(res.nparms) != nparms) {
    throw std::length_error("res.nparms changed unexpectedly during runBMDSDichoAnalysis");
  }
  if (res.dist_numE < 0 || static_cast<std::size_t>(res.dist_numE) != dist_numE) {
    throw std::length_error("res.dist_numE changed unexpectedly during runBMDSDichoAnalysis");
  }

  convertToPythonDichoRes(&res, pyRes);
}

void BMDS_ENTRY_API __stdcall pythonBMDSDichoMA(
    struct python_dichotomousMA_analysis *pyMA, struct python_dichotomousMA_result *pyRes
) {
  if (pyMA == nullptr || pyRes == nullptr) {
    throw std::invalid_argument("Null pointer passed to pythonBMDSDichoMA");
  }

  // Validate counts before allocating any buffers
  if (pyMA->nmodels < 0 || pyRes->nmodels < 0 || pyRes->dist_numE < 0) {
    throw std::out_of_range("nmodels or dist_numE cannot be negative");
  }
  if (pyMA->pyDA.n < 0 || pyMA->pyDA.parms < 0 || pyMA->pyDA.prior_cols < 0) {
    throw std::out_of_range("pyDA array counts cannot be negative");
  }

  const std::size_t ma_nmodels = static_cast<std::size_t>(pyMA->nmodels);
  const std::size_t res_nmodels = static_cast<std::size_t>(pyRes->nmodels);
  const std::size_t res_dist_numE = static_cast<std::size_t>(pyRes->dist_numE);
  const std::size_t da_n = static_cast<std::size_t>(pyMA->pyDA.n);
  const std::size_t da_parms = static_cast<std::size_t>(pyMA->pyDA.parms);
  const std::size_t da_prior_cols = static_cast<std::size_t>(pyMA->pyDA.prior_cols);

  // Overflow checks before computing buffer sizes
  if (da_parms > 0 && da_prior_cols > (std::numeric_limits<std::size_t>::max)() / da_parms) {
    throw std::overflow_error("pyDA prior matrix size overflow");
  }
  if (res_dist_numE > (std::numeric_limits<std::size_t>::max)() / 2) {
    throw std::overflow_error("pyRes dist_numE size overflow");
  }

  const std::size_t da_prior_size = da_parms * da_prior_cols;
  const std::size_t res_bmd_dist_size = res_dist_numE * 2;

  if (pyRes->models.size() != res_nmodels) {
    throw std::length_error("pyRes->models size does not match pyRes->nmodels");
  }

  // Allocate buffers for dichotomousMA_analysis
  std::vector<double *> ma_priors_storage(ma_nmodels, nullptr);
  dichotomousMA_analysis MA{};
  MA.priors = ma_priors_storage.empty() ? nullptr : ma_priors_storage.data();
  convertFromPythonDichoMAAnalysis(&MA, pyMA);

  // convert python_dichotomous_analysis to dichotomous_analysis
  std::vector<double> da_Y_storage(da_n);
  std::vector<double> da_doses_storage(da_n);
  std::vector<double> da_n_group_storage(da_n);
  std::vector<double> da_prior_storage(da_prior_size);

  dichotomous_analysis DA{};
  DA.Y = da_Y_storage.empty() ? nullptr : da_Y_storage.data();
  DA.doses = da_doses_storage.empty() ? nullptr : da_doses_storage.data();
  DA.n_group = da_n_group_storage.empty() ? nullptr : da_n_group_storage.data();
  DA.prior = da_prior_storage.empty() ? nullptr : da_prior_storage.data();
  convertFromPythonDichoAnalysis(&DA, &pyMA->pyDA);

  // Allocate buffers for dichotomousMA_result
  std::vector<dichotomous_model_result> res_structs(res_nmodels);
  std::vector<dichotomous_model_result *> res_ptrs(res_nmodels, nullptr);
  std::vector<std::vector<double>> res_parms_storage(res_nmodels);
  std::vector<std::vector<double>> res_cov_storage(res_nmodels);
  std::vector<std::vector<double>> res_bmd_dist_storage(res_nmodels);

  for (std::size_t i = 0; i < res_nmodels; ++i) {
    const auto &pyModel = pyRes->models[i];
    if (pyModel.nparms < 0 || pyModel.dist_numE < 0) {
      throw std::out_of_range("pyRes->models[i] nparms or dist_numE cannot be negative");
    }

    const std::size_t m_nparms = static_cast<std::size_t>(pyModel.nparms);
    const std::size_t m_dist_numE = static_cast<std::size_t>(pyModel.dist_numE);

    if (m_nparms > 0 && m_nparms > (std::numeric_limits<std::size_t>::max)() / m_nparms) {
      throw std::overflow_error("pyRes->models[i] covariance size overflow");
    }
    if (m_dist_numE > (std::numeric_limits<std::size_t>::max)() / 2) {
      throw std::overflow_error("pyRes->models[i] bmd_dist size overflow");
    }

    const std::size_t m_cov_size = m_nparms * m_nparms;
    const std::size_t m_bmd_dist_size = m_dist_numE * 2;

    res_parms_storage[i].resize(m_nparms);
    res_cov_storage[i].resize(m_cov_size);
    res_bmd_dist_storage[i].resize(m_bmd_dist_size);

    res_structs[i].model = pyModel.model;
    res_structs[i].nparms = pyModel.nparms;
    res_structs[i].dist_numE = pyModel.dist_numE;
    res_structs[i].parms = res_parms_storage[i].empty() ? nullptr : res_parms_storage[i].data();
    res_structs[i].cov = res_cov_storage[i].empty() ? nullptr : res_cov_storage[i].data();
    res_structs[i].bmd_dist =
        res_bmd_dist_storage[i].empty() ? nullptr : res_bmd_dist_storage[i].data();

    res_ptrs[i] = &res_structs[i];
  }

  std::vector<double> ma_post_probs_storage(res_nmodels);
  std::vector<double> ma_bmd_dist_storage(res_bmd_dist_size);

  dichotomousMA_result maRes{};
  maRes.nmodels = pyRes->nmodels;
  maRes.models = res_ptrs.empty() ? nullptr : res_ptrs.data();
  maRes.dist_numE = pyRes->dist_numE;
  maRes.post_probs = ma_post_probs_storage.empty() ? nullptr : ma_post_probs_storage.data();
  maRes.bmd_dist = ma_bmd_dist_storage.empty() ? nullptr : ma_bmd_dist_storage.data();

  runBMDSDichoMA(&MA, &DA, &maRes, &pyRes->bmdsRes);

  // Validate output counts before copying results
  if (maRes.nmodels < 0 || static_cast<std::size_t>(maRes.nmodels) != res_nmodels) {
    throw std::length_error("maRes.nmodels changed unexpectedly during runBMDSDichoMA");
  }
  if (maRes.dist_numE < 0 || static_cast<std::size_t>(maRes.dist_numE) != res_dist_numE) {
    throw std::length_error("maRes.dist_numE changed unexpectedly during runBMDSDichoMA");
  }

  pyRes->post_probs.assign(ma_post_probs_storage.begin(), ma_post_probs_storage.end());

  for (std::size_t i = 0; i < res_nmodels; ++i) {
    const dichotomous_model_result &srcModel = res_structs[i];
    python_dichotomous_model_result &dstModel = pyRes->models[i];

    // Ensure runBMDSDichoMA did not change sizes beyond what was allocated
    if (srcModel.nparms < 0 ||
        static_cast<std::size_t>(srcModel.nparms) != res_parms_storage[i].size()) {
      throw std::length_error("maRes.models[i]->nparms exceeded allocated buffer size");
    }
    if (srcModel.dist_numE < 0 ||
        static_cast<std::size_t>(srcModel.dist_numE) * 2 != res_bmd_dist_storage[i].size()) {
      throw std::length_error("maRes.models[i]->dist_numE exceeded allocated buffer size");
    }

    dstModel.max = srcModel.max;
    dstModel.model_df = srcModel.model_df;
    dstModel.total_df = srcModel.total_df;
    dstModel.bmd = srcModel.bmd;
    dstModel.gof_p_value = srcModel.gof_p_value;
    dstModel.gof_chi_sqr_statistic = srcModel.gof_chi_sqr_statistic;

    dstModel.parms.assign(res_parms_storage[i].begin(), res_parms_storage[i].end());
    dstModel.cov.assign(res_cov_storage[i].begin(), res_cov_storage[i].end());
    dstModel.bmd_dist.assign(res_bmd_dist_storage[i].begin(), res_bmd_dist_storage[i].end());
  }

  pyRes->bmd_dist.assign(ma_bmd_dist_storage.begin(), ma_bmd_dist_storage.end());
}

void BMDS_ENTRY_API __stdcall pythonBMDSCont(
    struct python_continuous_analysis *pyAnal, struct python_continuous_model_result *pyRes
) {
  if (pyAnal == nullptr || pyRes == nullptr) {
    throw std::invalid_argument("Null pointer passed to pythonBMDSCont");
  }

  // Validate counts before computing sizes or allocating buffers
  if (pyAnal->n < 0 || pyAnal->parms < 0 || pyAnal->prior_cols < 0) {
    throw std::out_of_range("pyAnal array counts cannot be negative");
  }
  if (pyRes->nparms < 0 || pyRes->dist_numE < 0) {
    throw std::out_of_range("pyRes array counts cannot be negative");
  }

  const std::size_t n = static_cast<std::size_t>(pyAnal->n);
  const std::size_t parms = static_cast<std::size_t>(pyAnal->parms);
  const std::size_t prior_cols = static_cast<std::size_t>(pyAnal->prior_cols);
  const std::size_t nparms = static_cast<std::size_t>(pyRes->nparms);
  const std::size_t dist_numE = static_cast<std::size_t>(pyRes->dist_numE);

  // Check for integer overflow before computing buffer sizes
  if (parms > 0 && prior_cols > (std::numeric_limits<std::size_t>::max)() / parms) {
    throw std::overflow_error("pyAnal prior matrix size overflow");
  }
  if (nparms > 0 && nparms > (std::numeric_limits<std::size_t>::max)() / nparms) {
    throw std::overflow_error("pyRes covariance matrix size overflow");
  }
  if (dist_numE > (std::numeric_limits<std::size_t>::max)() / 2) {
    throw std::overflow_error("pyRes bmd_dist size overflow");
  }

  const std::size_t prior_size = parms * prior_cols;
  const std::size_t cov_size = nparms * nparms;
  const std::size_t bmd_dist_size = dist_numE * 2;

  // Allocate buffers for continuous_analysis
  std::vector<double> anal_Y_storage(n);
  std::vector<double> anal_doses_storage(n);
  std::vector<double> anal_sd_storage(pyAnal->suff_stat ? n : 0);
  std::vector<double> anal_n_group_storage(pyAnal->suff_stat ? n : 0);
  std::vector<double> anal_prior_storage(prior_size);

  // convert pyAnal to anal
  continuous_analysis anal{};
  anal.Y = anal_Y_storage.empty() ? nullptr : anal_Y_storage.data();
  anal.doses = anal_doses_storage.empty() ? nullptr : anal_doses_storage.data();
  anal.sd = anal_sd_storage.empty() ? nullptr : anal_sd_storage.data();
  anal.n_group = anal_n_group_storage.empty() ? nullptr : anal_n_group_storage.data();
  anal.prior = anal_prior_storage.empty() ? nullptr : anal_prior_storage.data();

  convertFromPythonContAnalysis(&anal, pyAnal);

  // convert pyRes to res
  // Allocate buffers for continuous_model_result
  std::vector<double> res_parms_storage(nparms);
  std::vector<double> res_cov_storage(cov_size);
  std::vector<double> res_bmd_dist_storage(bmd_dist_size);

  continuous_model_result res{};
  res.parms = res_parms_storage.empty() ? nullptr : res_parms_storage.data();
  res.cov = res_cov_storage.empty() ? nullptr : res_cov_storage.data();
  res.bmd_dist = res_bmd_dist_storage.empty() ? nullptr : res_bmd_dist_storage.data();

  convertFromPythonContRes(&res, pyRes);

  runBMDSContAnalysis(
      &anal, &res, &pyRes->bmdsRes, &pyRes->aod, &pyRes->gof, &pyAnal->detectAdvDir,
      &pyAnal->restricted, &pyAnal->countAllParmsOnBoundary
  );

  // Validate output counts don't exceed allocated buffer sizes before copying back
  if (res.nparms < 0 || static_cast<std::size_t>(res.nparms) != nparms) {
    if (res.model != cont_model::exp_3) {
      throw std::length_error("res.nparms changed unexpectedly during runBMDSContAnalysis");
    }
  }
  if (res.dist_numE < 0 || static_cast<std::size_t>(res.dist_numE) != dist_numE) {
    throw std::length_error("res.dist_numE changed unexpectedly during runBMDSContAnalysis");
  }

  convertToPythonContRes(&res, pyRes);
}

void determineAdvDir(struct python_continuous_analysis *pyAnal) {
  if (pyAnal == nullptr) {
    throw std::invalid_argument("Null pointer passed to determineAdvDir");
  }

  // Validate counts before computing sizes or allocating buffers
  if (pyAnal->n < 0 || pyAnal->parms < 0 || pyAnal->prior_cols < 0) {
    throw std::out_of_range("pyAnal array counts cannot be negative");
  }

  const std::size_t n = static_cast<std::size_t>(pyAnal->n);
  const std::size_t parms = static_cast<std::size_t>(pyAnal->parms);
  const std::size_t prior_cols = static_cast<std::size_t>(pyAnal->prior_cols);

  // Check for integer overflow before computing prior buffer size
  if (parms > 0 && prior_cols > (std::numeric_limits<std::size_t>::max)() / parms) {
    throw std::overflow_error("pyAnal prior matrix size overflow");
  }
  const std::size_t prior_size = parms * prior_cols;

  // Allocate buffers for continuous_analysis
  std::vector<double> anal_Y_storage(n);
  std::vector<double> anal_doses_storage(n);
  std::vector<double> anal_sd_storage(pyAnal->suff_stat ? n : 0);
  std::vector<double> anal_n_group_storage(pyAnal->suff_stat ? n : 0);
  std::vector<double> anal_prior_storage(prior_size);

  // convert pyAnal to anal
  continuous_analysis anal{};
  anal.Y = anal_Y_storage.empty() ? nullptr : anal_Y_storage.data();
  anal.doses = anal_doses_storage.empty() ? nullptr : anal_doses_storage.data();
  anal.sd = anal_sd_storage.empty() ? nullptr : anal_sd_storage.data();
  anal.n_group = anal_n_group_storage.empty() ? nullptr : anal_n_group_storage.data();
  anal.prior = anal_prior_storage.empty() ? nullptr : anal_prior_storage.data();

  convertFromPythonContAnalysis(&anal, pyAnal);
  determineAdvDir(&anal);
  pyAnal->isIncreasing = anal.isIncreasing;
}

struct fitInput createFitInput(
    Eigen::MatrixXd doses, Eigen::MatrixXd Y, double lmean0, double lmean1, int N_obs0, int N_obs1,
    double s0sq, double s1sq, int N_obs, double ssq, int iter, int burnin, double bmr, int dist,
    int datatype, int bmdtype, bool isIncreasing, int weightOption, double tailProb
) {
  fitInput input;
  input.doses = doses;
  input.Y = Y;
  input.lmean0 = lmean0;
  input.lmean1 = lmean1;
  input.N_obs0 = N_obs0;
  input.N_obs1 = N_obs1;
  input.s0sq = s0sq;
  input.s1sq = s1sq;
  if (iter != BMDS_MISSING) {
    input.iter = iter;
  }
  if (burnin != BMDS_MISSING) {
    input.burnin = burnin;
  }
  input.bmr = bmr;
  input.dist = dist;
  input.datatype = datatype;
  input.tailProb = tailProb;
  input.bmdtype = bmdtype;
  input.weightOption = weightOption;

  // optional parameters
  if (N_obs > 0) input.N_obs = N_obs;
  if (ssq > 0) input.ssq = ssq;

  if (isIncreasing) {
    input.sign = 1;
  } else {
    input.sign = -1;
  }

  return input;
}

double getQVals(
    const Eigen::MatrixXd &Y, const Eigen::VectorXd &parms, const Eigen::VectorXd &mu, int dist,
    int datatype
) {
  double qVal = 0.0;
  Eigen::VectorXd sd;

  if (datatype == loud_datatype::l_summary) {
    if (dist == distribution::normal) {
      double prec0 = parms(parms.rows() - 1);
      double var = 1.0 / prec0;
      // ybar = Y.col(0)
      // sd = Y.col(1)
      // n = Y.col(2)
      //  sum((n*(ybar-mu)^2 + (n-1)*sd^2)/var)
      qVal = ((Y.col(2).array() * (Y.col(0) - mu).array().square() +
               (Y.col(2).array() - 1) * Y.col(1).array().square()) /
              var)
                 .sum();

    } else if (dist == distribution::normal_ncv) {
      double prec0 = parms(parms.rows() - 2);
      double prec1 = parms(parms.rows() - 1);
      double sigmas0sq = 1.0 / prec0;
      double sigmas1sq = 1.0 / prec1;
      double rho = log(sigmas1sq / sigmas0sq) / log(parms(1) / parms(0));
      double alpha = log(sigmas0sq / pow(parms(0), rho));
      Eigen::VectorXd var = exp(alpha) * mu.array().pow(rho);
      // ybar = Y.col(0)
      // sd = Y.col(1)
      // n = Y.col(2)
      //
      //  sum((n*(ybar - mu)^2 + (n - 1)*sd^2) / var_i)
      qVal = ((Y.col(2).array() * (Y.col(0) - mu).array().square() +
               (Y.col(2).array() - 1) * Y.col(1).array().square()) /
              var.array())
                 .sum();

    } else if (dist == distribution::log_normal) {
      double prec0 = parms(parms.size() - 1);
      double gamma2 = 1.0 / prec0;
      // ybar = Y.col(0)
      // sd = Y.col(1)
      // n = Y.col(2)
      Eigen::VectorXd logvar = log(Y.col(1).array().square() / Y.col(0).array().square() + 1);
      Eigen::VectorXd y_tilde = log(Y.col(0).array()) - 0.5 * logvar.array();
      // sum( ( n * (y_tilde - mu)^2 + (n - 1) * logvar ) / gamma2 )
      qVal = ((Y.col(2).array() * (y_tilde - mu).array().square() +
               (Y.col(2).array() - 1) * logvar.array()) /
              gamma2)
                 .sum();

    } else {
      std::cout << "Error in getQVals.  Unknown distribution." << std::endl;
    }
  } else if (datatype == loud_datatype::l_individual) {
    // 56
    if (dist == distribution::normal) {
      double prec0 = parms(parms.rows() - 1);
      double var = 1.0 / prec0;
      qVal = ((Y - mu).array().square() / var).sum();

    } else if (dist == distribution::normal_ncv) {
      double prec0 = parms(parms.rows() - 2);
      double prec1 = parms(parms.rows() - 1);
      double sigmas0sq = 1.0 / prec0;
      double sigmas1sq = 1.0 / prec1;
      double rho = log(sigmas1sq / sigmas0sq) / log(parms(1) / parms(0));
      double alpha = log(sigmas0sq / pow(parms(0), rho));
      Eigen::VectorXd var = exp(alpha) * mu.array().pow(rho);
      // sum((Y - mu)^2 / var)
      qVal = ((Y - mu).array().square() / var.array()).sum();

    } else if (dist == distribution::log_normal) {
      double prec = parms(parms.size() - 1);
      double gamma2 = 1.0 / prec;
      // mu is the predicted mean of log(Y), so use the log-scale variance.
      // sum((log(Y) - mu)^2 / gamma^2)
      qVal = ((log(Y.array()) - mu.array()).square() / gamma2).sum();

    } else {
      std::cout << "Error in getQVals.  Unknown distribution." << std::endl;
    }

  } else if (datatype == loud_datatype::l_nested) {
    if (dist == distribution::normal) {
      double prec0 = parms(parms.rows() - 3);
      double prec1 = parms(parms.rows() - 2);
      double precF = parms(parms.rows() - 1);
      double sigma0sq = 1 / prec0;
      double sigma1sq = 1 / prec1;
      double sigmaFsq = 1 / precF;
      double rho = log(sigma1sq / sigma0sq) / log(parms(1) / parms(0));
      double alpha = log(sigma0sq / pow(parms(0), rho));
      // mean_y = Y.col(0)
      // Nlit = Y.col(2)
      Eigen::VectorXd var_between = exp(alpha) * mu.array().pow(rho);
      Eigen::VectorXd var_tot = var_between.array() + sigmaFsq / Y.col(2).array();

      qVal = ((Y.col(0) - mu).array().square() / var_tot.array()).sum();

    } else if (dist == distribution::normal_ncv) {
      double prec0 = parms(parms.rows() - 4);
      double prec1 = parms(parms.rows() - 3);
      double precF0 = parms(parms.rows() - 2);
      double precF1 = parms(parms.rows() - 1);
      double sigma0sq = 1.0 / prec0;
      double sigma1sq = 1.0 / prec1;
      double sigmaF0sq = 1.0 / precF0;
      double sigmaF1sq = 1.0 / precF1;
      double rho = log(sigma1sq / sigma0sq) / log(parms(1) / parms(0));
      double alpha = log(sigma0sq / pow(parms(0), rho));
      double bf = log(sigmaF1sq / sigmaF0sq) / log(parms(1) / parms(0));
      double af = log(sigmaF0sq / pow(parms(0), bf));
      Eigen::VectorXd var_between = exp(alpha) * mu.array().pow(rho);
      Eigen::VectorXd var_within = exp(af) * mu.array().pow(bf);
      Eigen::VectorXd var_tot = var_between.array() + var_within.array() / Y.col(2).array();
      // sum((mean_y - mu)^2 / var_tot)
      qVal = ((Y.col(0) - mu).array().square() / var_tot.array()).sum();

    } else {
      std::cout << "Error in getQVals.  Unknown distribution." << std::endl;
    }
  } else if (datatype == loud_datatype::l_dichotomous) {
    // sum((y - n*p)^2 / (n*p*(1 - p)))
    // y = Y.col(0)
    // n = Y.col(1)
    qVal = ((Y.col(0).array() - Y.col(1).array() * mu.array()).square() /
            (Y.col(1).array() * mu.array() * (1 - mu.array())))
               .sum();

  } else {
    std::cout << "Error in getQVals.  Unknown datatype." << std::endl;
  }

  return qVal;
}

Eigen::VectorXd loud_likelihood(
    const Eigen::MatrixXd &Y, const Eigen::VectorXd &parms, const Eigen::VectorXd &mu, int dist,
    int datatype
) {
  Eigen::VectorXd loglik(mu.rows());
  Eigen::VectorXd sd;

  if (datatype == loud_datatype::l_summary) {
    if (dist == distribution::normal) {
      double prec0 = parms(parms.rows() - 1);
      double var = 1.0 / prec0;
      for (int i = 0; i < mu.rows(); i++) {
        double ybar = Y(i, 0);
        double s2 = Y(i, 1);
        double n = Y(i, 2);
        double term1 = n * pow(ybar - mu(i), 2);
        double term2 = (n - 1) * pow(s2, 2);
        loglik(i) = -0.5 * n * log(2 * pi_const) - 0.5 * n * log(var) - 0.5 * (term1 + term2) / var;
      }

    } else if (dist == distribution::normal_ncv) {
      double prec0 = parms(parms.rows() - 2);
      double prec1 = parms(parms.rows() - 1);
      double sigmas0sq = 1.0 / prec0;
      double sigmas1sq = 1.0 / prec1;
      double rho = log(sigmas1sq / sigmas0sq) / log(parms(1) / parms(0));
      double alpha = log(sigmas0sq / pow(parms(0), rho));
      for (int i = 0; i < mu.rows(); i++) {
        double ybar = Y(i, 0);
        double s2 = Y(i, 1);
        double n = Y(i, 2);
        double term1 = n * pow(ybar - mu(i), 2);
        double term2 = (n - 1) * pow(s2, 2);
        double var = exp(alpha) * pow(mu(i), rho);
        loglik(i) = -0.5 * n * log(2 * pi_const) - 0.5 * n * log(var) - 0.5 * (term1 + term2) / var;
      }

    } else if (dist == distribution::log_normal) {
      double prec0 = parms(parms.size() - 1);
      double gamma2 = 1.0 / prec0;
      for (int i = 0; i < mu.rows(); i++) {
        double ybar = Y(i, 0);
        double s = Y(i, 1);
        double n = Y(i, 2);
        double logvar = log(pow(s / ybar, 2) + 1.0);
        double y_tilde = log(ybar) - 0.5 * logvar;
        double jacobian = n * y_tilde;
        double term1 = n * pow(y_tilde - mu(i), 2);
        double term2 = (n - 1) * logvar;
        loglik(i) = -1.0 * jacobian - 0.5 * n * log(2 * pi_const) - 0.5 * n * log(gamma2) -
                    0.5 * (term1 + term2) / gamma2;
      }
    } else {
      std::cout << "Error in loud_likelihood.  Unknown distribution." << std::endl;
    }
  } else if (datatype == loud_datatype::l_individual) {
    if (dist == distribution::normal) {
      double prec0 = parms(parms.rows() - 1);
      double var = 1.0 / prec0;
      for (int i = 0; i < mu.rows(); i++) {
        loglik(i) = log(gsl_ran_gaussian_pdf(Y(i) - mu(i), sqrt(var)));
      }
    } else if (dist == distribution::normal_ncv) {
      double prec0 = parms(parms.rows() - 2);
      double prec1 = parms(parms.rows() - 1);
      double sigmas0sq = 1.0 / prec0;
      double sigmas1sq = 1.0 / prec1;
      double rho = log(sigmas1sq / sigmas0sq) / log(parms(1) / parms(0));
      double alpha = log(sigmas0sq / pow(parms(0), rho));
      Eigen::VectorXd var(mu.rows());
      for (int i = 0; i < mu.rows(); i++) {
        var(i) = exp(alpha) * pow(mu(i), rho);
        loglik(i) = log(gsl_ran_gaussian_pdf(Y(i) - mu(i), sqrt(var(i))));
      }
    } else if (dist == distribution::log_normal) {
      double prec = parms(parms.size() - 1);
      double sdlog = sqrt(1.0 / prec);
      for (int i = 0; i < mu.size(); i++) {
        // The lognormal model functions already return E[log(Y)]. Match the
        // likelihood used by the sampler instead of logging mu a second time.
        double log_y = log(Y(i));
        loglik(i) = log(gsl_ran_gaussian_pdf(log_y - mu(i), sdlog)) - log_y;
      }
    } else {
      std::cout << "Error in loud_likelihood.  Unknown distribution." << std::endl;
    }

  } else if (datatype == loud_datatype::l_nested) {
    if (dist == distribution::normal) {
      double prec0 = parms(parms.rows() - 3);
      double prec1 = parms(parms.rows() - 2);
      double precF = parms(parms.rows() - 1);
      double sigma0sq = 1 / prec0;
      double sigma1sq = 1 / prec1;
      double sigmaFsq = 1 / precF;
      double rho = log(sigma1sq / sigma0sq) / log(parms(1) / parms(0));
      double alpha = log(sigma0sq / pow(parms(0), rho));
      for (int i = 0; i < mu.rows(); i++) {
        double mean = Y(i, 0);
        double s = Y(i, 1);
        double N = Y(i, 2);
        double var_between = exp(alpha) * pow(mu(i), rho);
        double var = var_between + sigmaFsq / N;
        loglik(i) = -0.5 * log(2 * pi_const) + log(var) + pow(mean - mu(i), 2) / var;
      }
    } else if (dist == distribution::normal_ncv) {
      double prec0 = parms(parms.rows() - 4);
      double prec1 = parms(parms.rows() - 3);
      double precF0 = parms(parms.rows() - 2);
      double precF1 = parms(parms.rows() - 1);
      double sigma0sq = 1.0 / prec0;
      double sigma1sq = 1.0 / prec1;
      double sigmaF0sq = 1.0 / precF0;
      double sigmaF1sq = 1.0 / precF1;
      double rho = log(sigma1sq / sigma0sq) / log(parms(1) / parms(0));
      double alpha = log(sigma0sq / pow(parms(0), rho));
      double bf = log(sigmaF1sq / sigmaF0sq) / log(parms(1) / parms(0));
      double af = log(sigmaF0sq / pow(parms(0), bf));
      for (int i = 0; i < mu.rows(); i++) {
        double mean = Y(i, 0);
        double s = Y(i, 1);
        double N = Y(i, 2);
        double var_between = exp(alpha) * pow(mu(i), rho);
        double var_within = exp(af) * pow(mu(i), bf);
        double var = var_between + var_within / N;
        loglik(i) = -0.5 * log(2 * pi_const) + log(var) + pow(mean - mu(i), 2) / var;
      }
    } else {
      std::cout << "Error in loud_likelihood.  Unknown distribution." << std::endl;
    }
  } else if (datatype == loud_datatype::l_dichotomous) {
    for (int i = 0; i < mu.rows(); i++) {
      loglik(i) = log(gsl_ran_binomial_pdf(Y(i, 0), mu(i), Y(i, 1)));
    }
  } else {
    std::cout << "Error in loud_likelihood.  Unknown datatype." << std::endl;
  }

  return loglik;
}

static double log1pExp(double x) {
  return (x > 0.0 ? x : 0.0) + std::log1p(std::exp(-std::abs(x)));
}

static double estimateLogBridgeFactor(
    const Eigen::VectorXd &proposalLogRatios, const Eigen::VectorXd &posteriorLogRatios
) {
  if (proposalLogRatios.size() == 0 || posteriorLogRatios.size() == 0 ||
      !posteriorLogRatios.allFinite()) {
    return BMDS_MISSING;
  }
  for (Eigen::Index i = 0; i < proposalLogRatios.size(); ++i) {
    // A proposal draw outside the posterior support contributes zero.
    if (std::isnan(proposalLogRatios(i)) ||
        proposalLogRatios(i) == std::numeric_limits<double>::infinity()) {
      return BMDS_MISSING;
    }
  }

  // Start on the scale of the observed log density ratios.
  double logFactor = posteriorLogRatios.mean();
  constexpr int maxIterations = 1000;
  constexpr double logTolerance = 1e-8;
  Eigen::VectorXd logNumerator(proposalLogRatios.size());
  Eigen::VectorXd logDenominator(posteriorLogRatios.size());
  const double logProposalCount = std::log(proposalLogRatios.size());
  const double logPosteriorCount = std::log(posteriorLogRatios.size());

  // The equal bridge coefficients cancel. Factor out the current estimate from
  // the denominator so the difference of log means is the change in logFactor.
  for (int iteration = 0; iteration < maxIterations; ++iteration) {
    for (Eigen::Index i = 0; i < logNumerator.size(); ++i) {
      logNumerator(i) = -log1pExp(logFactor - proposalLogRatios(i));
    }
    for (Eigen::Index i = 0; i < logDenominator.size(); ++i) {
      logDenominator(i) = -log1pExp(posteriorLogRatios(i) - logFactor);
    }
    const double logNum = logsumexp(logNumerator) - logProposalCount;
    const double logDen = logsumexp(logDenominator) - logPosteriorCount;
    const double change = logNum - logDen;
    logFactor += change;
    if (!std::isfinite(logFactor)) {
      return BMDS_MISSING;
    }
    if (std::abs(change) <= logTolerance) {
      return logFactor;
    }
  }
  return BMDS_MISSING;
}

void bridge_sample(
    Eigen::MatrixXd &R, const Eigen::MatrixXd &mu, const struct fitInput *loudIn,
    struct fitResult *loudOut, Eigen::MatrixXd &priorr, std::vector<bool> &isNegative,
    long base_seed
) {
  int model_typ = getLoudModelType(loudIn->model, loudIn->dist, loudIn->datatype);
  ptr2 model_fun = choose_nonlinearity2(model_typ);
  int S = R.rows();
  int N = loudIn->Y.rows();
  Eigen::MatrixXd loglik_mat(S, N);
  for (int i = 0; i < S; i++) {
    loglik_mat.row(i) =
        loud_likelihood(loudIn->Y, R.row(i), mu.row(i), loudIn->dist, loudIn->datatype);
  }

  // WAIC calculation
  double waic = BMDS_MISSING;
  if (loudIn->weightOption != 2) {
    double lppd = 0.0;
    double p_waic = 0.0;

    for (int i = 0; i < loglik_mat.cols(); i++) {
      Eigen::VectorXd col = loglik_mat.col(i);
      double m = col.maxCoeff();
      double tmp = 0.0;
      for (int j = 0; j < col.size(); j++) {
        tmp += exp(col(j) - m);
      }
      lppd += m + log(tmp) - log(S);
      double mean = col.mean();
      // Calculate the variance
      // (vec - Eigen::VectorXd::Constant(vec.size(), mean)) creates a vector
      // where each element is (vec[i] - mean).
      // .array().square() squares each element of this resulting vector.
      // .sum() sums all the squared differences.
      // The result is then divided by (vec.size() - 1) for sample variance,
      // or by vec.size() for population variance.
      p_waic += (col - Eigen::VectorXd::Constant(col.size(), mean)).array().square().sum() /
                (col.size() - 1);
    }

    waic = lppd - p_waic;
  }

  // TODO possible check for NaNs in isNegative

  // int_factor calculation
  double int_factor = BMDS_MISSING;
  if (loudIn->weightOption != 1) {
    Eigen::MatrixXd tR = R;
    for (int i = 0; i < isNegative.size(); i++) {
      if (!isNegative[i]) {
        tR.col(i) = tR.col(i).array().log();  // log(tR.col(i));
      }
    }

    // calculate covariance matrix
    // center the data
    Eigen::MatrixXd centered = tR.rowwise() - tR.colwise().mean();
    Eigen::MatrixXd log_cov = (centered.adjoint() * centered) / double(tR.rows() - 1);

    Eigen::VectorXd log_mu = tR.colwise().mean().transpose();

    Eigen::MatrixXd g_estimate(loudIn->iter, log_mu.size());

    // Reserve chain index -1 for the model's Bridge proposal stream.
    long proposal_seed = stableLoudSeed(base_seed, loudIn->model, loudIn->dist, -1);
    rg(loudIn->iter, log_mu, log_cov, isNegative, g_estimate, proposal_seed);

    Eigen::VectorXd A = Eigen::VectorXd::Zero(R.rows());
    Eigen::VectorXd post = Eigen::VectorXd::Zero(R.rows());
    for (int i = 0; i < R.rows(); i++) {
      Eigen::VectorXd row = R.row(i);
      double post_B = prior_v(priorr, row);
      A = loglik_mat.row(i);
      post(i) = A.sum();
      post(i) += post_B;
    }

    Eigen::VectorXd Ag = Eigen::VectorXd::Zero(g_estimate.rows());
    Eigen::VectorXd post_g = Eigen::VectorXd::Zero(g_estimate.rows());
    for (int i = 0; i < g_estimate.rows(); i++) {
      Eigen::VectorXd row = g_estimate.row(i);
      double post_B = prior_v(priorr, row);
      Eigen::VectorXd mu_g = model_fun(row, loudIn->doses);
      Ag = loud_likelihood(loudIn->Y, row, mu_g, loudIn->dist, loudIn->datatype);
      post_g(i) = Ag.sum();
      post_g(i) += post_B;
    }

    Eigen::VectorXd g_g(loudIn->iter);
    Eigen::VectorXd g_post(R.rows());

    dg(g_estimate, log_mu, log_cov, isNegative, g_g);
    dg(R, log_mu, log_cov, isNegative, g_post);

    int_factor = estimateLogBridgeFactor(post_g - g_g, post - g_post);
  }

  loudOut->int_factor = int_factor;
  loudOut->waic = waic;
}

double logsumexp(Eigen::VectorXd X) {
  double m = X.maxCoeff();
  if (!std::isfinite(m)) {
    return m;
  }

  double ret = 0;
  for (int i = 0; i < X.size(); ++i) {
    ret += exp(X(i) - m);
  }

  ret = m + log(ret);

  return ret;
}

double prior_v(Eigen::MatrixXd &priorr, Eigen::VectorXd &row) {
  // begin posterior function
  Eigen::VectorXd retV = Eigen::VectorXd::Zero(priorr.rows());
  for (int i = 0; i < priorr.rows(); i++) {
    if (priorr(i, 0) == 1) {
      // dnorm(R(i), priorr(i,1), priorr(i,2), log=TRUE)
      retV(i) = log(gsl_ran_gaussian_pdf(row(i) - priorr(i, 1), priorr(i, 2)));
    } else if (priorr(i, 0) == 2) {
      // tested
      // dlnorm(R(i), priorr(i,1), priorr(i,2), log=TRUE)
      double zeta = priorr(i, 1);  // log(priorr(i,1)) - 0.5 * pow(priorr(i,2),2);
      retV(i) = log(gsl_ran_lognormal_pdf(row(i), zeta, priorr(i, 2)));
    } else if (priorr(i, 0) == 3) {
      // dbeta(R(i), priorr(i,1), priorr(i,2), log=TRUE)
      retV(i) = log(gsl_ran_beta_pdf(row(i), priorr(i, 1), priorr(i, 2)));
    } else if (priorr(i, 0) == 4) {
      // tested
      // dgamma(R(i), priorr(i,1), priorr(i,2), log=TRUE)
      retV(i) = log(gsl_ran_gamma_pdf(row(i), priorr(i, 1), 1.0 / priorr(i, 2)));
    } else if (priorr(i, 0) == 5) {
      // tested
      // dlst
      // retV(i) = log(1.0/priorr(i,3) * gsl_ran_tdist_pdf(row(i), priorr(i,2)));
      retV(i) = log(pdf_t_location_scale(row(i), priorr(i, 1), priorr(i, 2), priorr(i, 3)));
    }
  }
  double B = 0.0;
  for (int i = 0; i < priorr.rows(); i++) {
    B += retV(i);
  }

  return B;
}

int getLoudModelType(int model, int distType, int dataType) {
  int modelType = BMDS_MISSING;

  if (dataType == loud_datatype::l_individual || dataType == loud_datatype::l_summary) {
    switch (model) {
      case cont_model::power:
        if (distType != distribution::log_normal) {
          modelType = 103;
        }
        break;
      case cont_model::exp_3:
        if (distType == distribution::log_normal) {
          modelType = 107;
        } else {
          modelType = 102;
        }
        break;
      case cont_model::exp_5:
        if (distType == distribution::log_normal) {
          modelType = 105;
        } else {
          modelType = 104;
        }
        break;
      case cont_model::hill:
        if (distType != distribution::log_normal) {
          modelType = 106;
        }
        break;
      case cont_model::l_hill_efsa:
        if (distType == distribution::log_normal) {
          modelType = 109;
        } else {
          modelType = 108;
        }
        break;
      case cont_model::l_invexp_efsa:
        if (distType == distribution::log_normal) {
          modelType = 111;
        } else {
          modelType = 110;
        }
        break;
      case cont_model::l_lognormal_efsa:
        if (distType == distribution::log_normal) {
          modelType = 113;
        } else {
          modelType = 112;
        }
        break;
      case cont_model::l_gamma_efsa:
        if (distType == distribution::log_normal) {
          modelType = 115;
        } else {
          modelType = 114;
        }
        break;
      case cont_model::l_lms_efsa:
        if (distType == distribution::log_normal) {
          modelType = 117;
        } else {
          modelType = 116;
        }
        break;
      default:
        std::cout << "error in getLoudModelType" << std::endl;
        break;
    }
  } else if (dataType == loud_datatype::l_dichotomous) {
    switch (model) {
      case (dich_model::d_qlinear):
        modelType = 17;
        break;
      case (dich_model::d_logistic):
        modelType = 10;
        break;
      case (dich_model::d_probit):
        modelType = 16;
        break;
      case (dich_model::d_multistage):
        modelType = 18;
        break;
      case (dich_model::d_loglogistic):
        modelType = 14;
        break;
      case (dich_model::d_logprobit):
        modelType = 15;
        break;
      case (dich_model::d_hill):
        modelType = 13;
        break;
      case (dich_model::d_weibull):
        modelType = 11;
        break;
      case (dich_model::d_gamma):
        modelType = 12;
        break;
    }
  } else if (dataType == loud_datatype::l_nested) {
    std::cout << "Loud nested not implemented" << std::endl;
  } else {
    std::cout << "error in getLoudModelType" << std::endl;
  }
  return modelType;
}

int getLoudLLType(int distType, int dataType) {
  int llType = BMDS_MISSING;
  switch (dataType) {
    case loud_datatype::l_summary:
      if (distType == distribution::normal) {
        llType = 59;
      } else if (distType == distribution::normal_ncv) {
        llType = 58;
      } else if (distType == distribution::log_normal) {
        llType = 60;
      } else {
        std::cout << "invalid distType in getModelAndLLType" << std::endl;
      }
      break;
    case loud_datatype::l_individual:
      if (distType == distribution::normal) {
        llType = 56;
      } else if (distType == distribution::normal_ncv) {
        llType = 55;
      } else if (distType == distribution::log_normal) {
        llType = 57;
      } else {
        std::cout << "invalid distType in getModelAndLLType" << std::endl;
      }
      break;
      // Eigen::MatrixXd R = run_latentslice_functional_general(
      //     loudIn->doses, loudIn->Y, init, diag, priorr, model_typ, loudIn->burnin, loudIn->iter,
      //     n_rounds, qtiles, LAM, pri_typ, ll_type
      //);
    case loud_datatype::l_dichotomous:
      llType = 77;
      break;
    case loud_datatype::l_nested:
      std::cout << "Loud nested not implemented" << std::endl;
      break;
    default:
      std::cout << "wrong dataType in getLLType" << std::endl;
      break;
  }
  return llType;
}

// LOUD fits for dichotomous models
void fit_Loud_dicho(const struct fitInput *loudIn, struct fitResult *loudOut, long seed) {
  // Parameters needed for latent slice function
  int pri_typ = 32;  // specifies neg_log_prior in run latent slice
  int n_rounds = 2;
  double LAM = 2.0;

  int ll_type = getLoudLLType(loudIn->dist, loudIn->datatype);
  int model_typ = getLoudModelType(loudIn->model, loudIn->dist, loudIn->datatype);

  Eigen::MatrixXd priorr = loudIn->priorr;
  Eigen::VectorXd init(priorr.rows());
  Eigen::MatrixXd diag = Eigen::VectorXd::Constant(priorr.rows(), 1.0).asDiagonal();
  std::vector<bool> isNegative(priorr.rows());
  for (int i = 0; i < isNegative.size(); i++) {
    isNegative[i] = false;
  }

  switch (loudIn->model) {
    case (dich_model::d_qlinear):
      init << 0.25, 0.5, 1;
      break;
    case (dich_model::d_logistic):
      init << 0.25, 0.5, 1.0;
      break;
    case (dich_model::d_probit):
      init << 0.25, 0.5, 2;
      break;
    case (dich_model::d_multistage):
      init << 0.25, 0.5, 0.5, 0.5;
      break;
    case (dich_model::d_loglogistic):
      init << 1, 1.5, 10, 0.2;
      break;
    case (dich_model::d_logprobit):
      init << 0.1, 1.5, 3, 1.5;
      break;
    case (dich_model::d_hill):
      init << 0.25, 0.5, 3, 1.0;
      break;
    case (dich_model::d_weibull):
      init << 0.25, 0.5, 3, 4;
      break;
    case (dich_model::d_gamma):
      init << 1, 1, 1, 3;
      break;
  }

  double startVal = 0.025;
  double stopVal = 0.975;
  double stepSize = 0.025;
  double numStepsD = (stopVal - startVal) / stepSize + 1;
  int numSteps = numStepsD;

  Eigen::VectorXd qtiles(numSteps);

  for (int i = 0; i < numSteps; i++) {
    qtiles(i) = startVal + i * stepSize;
  }

  Eigen::MatrixXd R = run_latentslice_functional_general(
      loudIn->doses, loudIn->Y, init, diag, priorr, model_typ, loudIn->burnin, loudIn->iter,
      n_rounds, qtiles, LAM, pri_typ, ll_type, seed
  );

  loudOut->BMD.resize(R.rows());
  loudOut->R = R;

  switch (loudIn->model) {
    case (dich_model::d_qlinear):
      fit_qlinear(loudIn, loudOut, R);
      break;
    case (dich_model::d_logistic):
      fit_logistic(loudIn, loudOut, R);
      break;
    case (dich_model::d_probit):
      fit_probit(loudIn, loudOut, R);
      break;
    case (dich_model::d_multistage):
      fit_mstage2(loudIn, loudOut, R);
      break;
    case (dich_model::d_loglogistic):
      fit_loglogistic(loudIn, loudOut, R);
      break;
    case (dich_model::d_logprobit):
      fit_logprobit(loudIn, loudOut, R);
      break;
    case (dich_model::d_hill):
      fit_dhill(loudIn, loudOut, R);
      break;
    case (dich_model::d_weibull):
      fit_weibull(loudIn, loudOut, R);
      break;
    case (dich_model::d_gamma):
      fit_dgamma(loudIn, loudOut, R);
      break;
  }
}

// LOUD fits for continuous models
void fit_Loud(const struct fitInput *loudIn, struct fitResult *loudOut, long seed) {
  // Parameters needed for latent slice function
  int pri_typ = 32;  // specifies neg_log_prior in run latent slice
  int n_rounds = 2;
  double LAM = 2.0;

  Eigen::MatrixXd priorr = loudIn->priorr;
  std::vector<bool> isNegative(priorr.rows());
  Eigen::VectorXd init =
      Eigen::VectorXd::Constant(priorr.rows(), std::numeric_limits<double>::quiet_NaN());
  Eigen::MatrixXd diag = Eigen::VectorXd::Constant(priorr.rows(), 1.0).asDiagonal();
  isNegative[0] = true;
  isNegative[1] = true;
  for (int i = 2; i < isNegative.size(); i++) {
    isNegative[i] = false;
  }

  int ll_type = getLoudLLType(loudIn->dist, loudIn->datatype);
  int model_typ = getLoudModelType(loudIn->model, loudIn->dist, loudIn->datatype);

  // Need to fix this for all models not just power
  if (loudIn->dist == distribution::log_normal) {
    if (loudIn->model == cont_model::power || loudIn->model == cont_model::hill) {
      throw std::invalid_argument("Unsupported continuous LOUD model for lognormal data");
    }
    switch (loudIn->model) {
      case cont_model::exp_3:
        init << loudIn->lmean0, loudIn->lmean1, 1.5, loudIn->ssq;
        break;
      case cont_model::exp_5:
      case cont_model::l_hill_efsa:
      case cont_model::l_invexp_efsa:
      case cont_model::l_lognormal_efsa:
      case cont_model::l_gamma_efsa:
      case cont_model::l_lms_efsa:
        init << loudIn->lmean0, loudIn->lmean1, 1.5, 1.5, loudIn->ssq;
        break;
      default:
        std::cout << "error in init for fit_Loud" << std::endl;
        break;
    }
  } else if (loudIn->dist == distribution::normal) {
    switch (loudIn->model) {
      case cont_model::power:
      case cont_model::exp_3:
        init << loudIn->lmean0, loudIn->lmean1, 1.5, loudIn->s0sq;
        break;
      case cont_model::exp_5:
      case cont_model::hill:
      case cont_model::l_hill_efsa:
      case cont_model::l_invexp_efsa:
      case cont_model::l_lognormal_efsa:
      case cont_model::l_gamma_efsa:
      case cont_model::l_lms_efsa:
        init << loudIn->lmean0, loudIn->lmean1, 1.5, 2.0, loudIn->ssq;
        break;
      default:
        std::cout << "error in init for fit_Loud" << std::endl;
        break;
    }
  } else if (loudIn->dist == distribution::normal_ncv) {
    switch (loudIn->model) {
      case cont_model::power:
      case cont_model::exp_3:
        init << loudIn->lmean0, loudIn->lmean1, 2.0, 1.0 / loudIn->s0sq, 1.0 / loudIn->s1sq;
        break;
      case cont_model::exp_5:
      case cont_model::hill:
      case cont_model::l_hill_efsa:
      case cont_model::l_invexp_efsa:
      case cont_model::l_lognormal_efsa:
      case cont_model::l_gamma_efsa:
      case cont_model::l_lms_efsa:
        init << loudIn->lmean0, loudIn->lmean1, 2.0, 2.0, 1.0 / loudIn->s0sq, 1.0 / loudIn->s1sq;
        break;
      default:
        std::cout << "error in init for fit_Loud" << std::endl;
        break;
    }
  }

  // start common code
  double startVal = 0.025;
  double stopVal = 0.975;
  double stepSize = 0.025;
  double numStepsD = (stopVal - startVal) / stepSize + 1;
  int numSteps = numStepsD;

  Eigen::VectorXd qtiles(numSteps);

  for (int i = 0; i < numSteps; i++) {
    qtiles(i) = startVal + i * stepSize;
  }

  // auto start = std::chrono::steady_clock::now();

  Eigen::MatrixXd R = run_latentslice_functional_general(
      loudIn->doses, loudIn->Y, init, diag, priorr, model_typ, loudIn->burnin, loudIn->iter,
      n_rounds, qtiles, LAM, pri_typ, ll_type, seed
  );

  // auto end = std::chrono::steady_clock::now();
  // auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
  // std::cout << "Time for latent slice:" << duration.count() << " ms" << std::endl;

  // other calcs
  loudOut->BMD.resize(R.rows());
  loudOut->R = R;

  // end common code

  switch (loudIn->model) {
    case cont_model::power:
      fit_cpower(loudIn, loudOut, R);
      break;
    case cont_model::exp_3:
      fit_cexp3(loudIn, loudOut, R);
      break;
    case cont_model::exp_5:
      fit_cexp5(loudIn, loudOut, R);
      break;
    case cont_model::hill:
      fit_chill(loudIn, loudOut, R);
      break;
    case cont_model::l_hill_efsa:
      fit_chill_efsa(loudIn, loudOut, R);
      break;
    case cont_model::l_invexp_efsa:
      fit_cinvexp_efsa(loudIn, loudOut, R);
      break;
    case cont_model::l_lognormal_efsa:
      fit_clog_efsa(loudIn, loudOut, R);
      break;
    case cont_model::l_gamma_efsa:
      fit_cgamma_efsa(loudIn, loudOut, R);
      break;
    case cont_model::l_lms_efsa:
      fit_clms_efsa(loudIn, loudOut, R);
      break;
  }
}

void additional_cont_calcs(
    struct continuous_analysis *anal, struct continuous_model_result *res,
    struct continuous_GOF *gof, struct BMDS_results *bmdsRes, struct continuous_AOD *aod,
    bool *countAllParmsOnBoundary, bool *isLoud
) {
  // if not suff_stat, then convert
  struct continuous_analysis GOFanal;

  std::vector<double> doses;
  std::vector<double> means;
  std::vector<double> n_group;
  std::vector<double> sd;

  if (anal->suff_stat) {
    GOFanal = *anal;
  } else {
    // only allocate and copy when conversion is actually needed
    doses.assign(anal->doses, anal->doses + anal->n);
    means.assign(anal->Y, anal->Y + anal->n);
    n_group.resize(anal->n);
    sd.resize(anal->n);

    // copy analysis and convert to suff_stat
    GOFanal.model = anal->model;
    GOFanal.n = anal->n;
    GOFanal.doses = doses.data();
    GOFanal.Y = means.data();
    GOFanal.n_group = n_group.data();
    GOFanal.sd = sd.data();
    GOFanal.isIncreasing = true;
    GOFanal.BMR = BMDS_MISSING;
    GOFanal.tail_prob = BMDS_MISSING;
    GOFanal.disttype = BMDS_MISSING;
    GOFanal.alpha = BMDS_MISSING;
    GOFanal.samples = BMDS_MISSING;
    GOFanal.degree = BMDS_MISSING;
    GOFanal.burnin = BMDS_MISSING;
    GOFanal.parms = BMDS_MISSING;
    GOFanal.prior_cols = BMDS_MISSING;
    GOFanal.disttype = distribution::normal;  // needed for all distrubutions to avoid error in ln
                                              // conversion to suff_stats
    bmdsConvertSStat(anal, &GOFanal, true);
    GOFanal.suff_stat = true;
  }

  continuous_expected_result GOFres;
  GOFres.n = GOFanal.n;
  std::vector<double> tmp_expected(GOFanal.n);
  std::vector<double> tmp_sd(GOFanal.n);
  GOFres.expected = tmp_expected.data();
  GOFres.sd = tmp_sd.data();

  bool useBmdsExpectation = !*isLoud;
  if (*isLoud) {
    switch (GOFanal.model) {
      case cont_model::power:
      case cont_model::hill:
      case cont_model::exp_3:
      case cont_model::exp_5:
        useBmdsExpectation = true;
        break;
      default:
        useBmdsExpectation = false;
        break;
    }
  }

  if (useBmdsExpectation) {
    continuous_expectation(&GOFanal, res, &GOFres);
  } else {
    continuous_expectation_LOUD(&GOFanal, res, &GOFres);
  }

  for (int i = 0; i < GOFanal.n; i++) {
    gof->dose.push_back(GOFanal.doses[i]);
    gof->size.push_back(GOFanal.n_group[i]);
    gof->estMean.push_back(GOFres.expected[i]);
    gof->obsMean.push_back(GOFanal.Y[i]);
    gof->estSD.push_back(GOFres.sd[i]);
    gof->obsSD.push_back(GOFanal.sd[i]);
    gof->res.push_back(sqrt(gof->size[i]) * (gof->obsMean[i] - gof->estMean[i]) / gof->estSD[i]);
  }
  gof->n = GOFanal.n;
  if (GOFanal.disttype == distribution::log_normal) {
    for (int i = 0; i < GOFanal.n; i++) {
      gof->calcMean.push_back(
          exp(log(GOFanal.Y[i]) - log(1 + pow(GOFanal.sd[i] / GOFanal.Y[i], 2.0)) / 2)
      );
      gof->calcSD.push_back(exp(sqrt(log(1.0 + pow(GOFanal.sd[i] / GOFanal.Y[i], 2.0)))));
    }
    for (int i = 0; i < GOFanal.n; i++) {
      double log_mean = gof->estMean[i];
      double alpha = pow(gof->estSD[i], 2);
      gof->estMean[i] = exp(log_mean + alpha / 2.0);
      gof->estSD[i] = sqrt((exp(alpha) - 1.0) * exp(2.0 * log_mean + alpha));
      gof->res[i] = (sqrt(gof->size[i]) * (gof->obsMean[i] - gof->estMean[i]) / gof->estSD[i]);
    }
  } else {
    for (int i = 0; i < GOFanal.n; i++) {
      gof->calcMean.push_back(GOFanal.Y[i]);
      gof->calcSD.push_back(GOFanal.sd[i]);
    }
  }

  double ebUpper, ebLower;
  for (int i = 0; i < GOFanal.n; i++) {
    ebLower = gof->calcMean[i] +
              gsl_cdf_tdist_Pinv(0.025, gof->n - 1) * (gof->obsSD[i] / sqrt(gof->size[i]));
    ebUpper = gof->calcMean[i] +
              gsl_cdf_tdist_Pinv(0.975, gof->n - 1) * (gof->obsSD[i] / sqrt(gof->size[i]));
    gof->ebLower.push_back(ebLower);
    gof->ebUpper.push_back(ebUpper);
  }

  if (*isLoud) {
    bmdsRes->BIC_equiv = BMDS_MISSING;
    bmdsRes->AIC = BMDS_MISSING;
    bmdsRes->BMD = BMDS_MISSING;
    bmdsRes->BMDL = BMDS_MISSING;
    bmdsRes->BMDU = BMDS_MISSING;
  } else {
    // calculate bayesian BIC_equiv
    Eigen::MatrixXd cov(res->nparms, res->nparms);
    int row = 0;
    int col = 0;
    for (int i = 0; i < res->nparms * res->nparms; i++) {
      col = i / res->nparms;
      row = i - col * res->nparms;
      cov(row, col) = res->cov[i];
    }
    bmdsRes->BIC_equiv =
        res->nparms / 2.0 * log(2.0 * M_PI) + res->max + 0.5 * log(max(0.0, cov.determinant()));
    bmdsRes->BIC_equiv = -1 * bmdsRes->BIC_equiv;
    collect_cont_bmd_values(&GOFanal, res, bmdsRes, *countAllParmsOnBoundary);

    calcContAIC(anal, res, bmdsRes, *countAllParmsOnBoundary);

    aod->LL.resize(5);
    aod->nParms.resize(5);
    aod->AIC.resize(5);
    aod->TOI.llRatio.resize(4);
    aod->TOI.DF.resize(4);
    aod->TOI.pVal.resize(4);
    calc_contAOD(anal, &GOFanal, res, bmdsRes, aod, *countAllParmsOnBoundary);
  }
}

void continuous_expectation_LOUD(
    const continuous_analysis *CA, const continuous_model_result *MR,
    continuous_expected_result *expected
) {
  loud_datatype dtype;
  if (CA->suff_stat) {
    dtype = loud_datatype::l_summary;
  } else {
    dtype = loud_datatype::l_individual;
  }

  int dist = CA->disttype;
  int model = CA->model;

  int model_typ = getLoudModelType(model, dist, dtype);
  ptr2 model_fun = choose_nonlinearity2(model_typ);
  int ll_type = getLoudLLType(dist, dtype);
  LogLikeFunction logli = getLogLikeFunc(ll_type);

  Eigen::VectorXd doses = Eigen::Map<Eigen::VectorXd>(CA->doses, CA->n);
  Eigen::VectorXd parms = Eigen::Map<Eigen::VectorXd>(MR->parms, MR->nparms);

  Eigen::MatrixXd Y(CA->n, 3);
  Y.col(0) = Eigen::Map<Eigen::VectorXd>(CA->Y, CA->n);
  if (CA->suff_stat) {
    Y.col(1) = Eigen::Map<Eigen::VectorXd>(CA->sd, CA->n);
    Y.col(2) = Eigen::Map<Eigen::VectorXd>(CA->n_group, CA->n);
  }

  // get unique doses in case of individual data
  std::set<double> doses_set(doses.data(), doses.data() + doses.size());
  std::vector<double> unique_doses(doses_set.begin(), doses_set.end());
  Eigen::VectorXd uniqueDoses =
      Eigen::Map<Eigen::VectorXd>(unique_doses.data(), unique_doses.size());
  Eigen::VectorXd mu = model_fun(parms, uniqueDoses);

  double ll = logli(parms, doses, Y, model_fun);

  ///////////////////////////////////////////////////////////////////////////////////////////
  bool bConstVar = (CA->disttype != distribution::normal_ncv);
  double neg_like;

  double m0 = parms(0);
  double alpha;
  double rho;
  Eigen::VectorXd sd(CA->n);

  // handle differences in alpha parms as defined by R, parms vector for LoudRes
  switch (CA->model) {
    case cont_model::power:
      if (bConstVar) {
        alpha = exp(parms(3));
      } else {
        rho = parms(3);
        alpha = exp(parms(4));
      }
      break;
    case cont_model::hill:
    case cont_model::exp_3:
    case cont_model::exp_5:
      if (bConstVar) {
        alpha = exp(parms(4));
      } else {
        rho = parms(4);
        alpha = exp(parms(5));
      }
      break;
    case cont_model::l_hill_efsa:
    case cont_model::l_invexp_efsa:
    case cont_model::l_lognormal_efsa:
    case cont_model::l_gamma_efsa:
    case cont_model::l_lms_efsa:
      if (bConstVar) {
        alpha = 1.0 / parms(4);
      } else {
        rho = log(parms(4) / parms(5)) / log(parms(1) / parms(0));
        alpha = 1.0 / (parms(4) * pow(parms(0), rho));
      }
      break;
  }

  if (bConstVar) {
    //    alpha = parms(4);
    sd.fill(sqrt(alpha));
  } else {
    //    alpha = parms(5);
    sd = sqrt(alpha * mu.array().pow(rho));
  }

  for (int i = 0; i < expected->n; i++) {
    expected->expected[i] = mu(i);
    expected->sd[i] = sd(i);
  }
  expected->like = ll;
}

void additional_dicho_calcs(
    struct dichotomous_analysis *anal, struct dichotomous_model_result *res,
    struct dichotomous_GOF *gof, struct BMDS_results *bmdsRes, struct dicho_AOD *bmdsAOD,
    bool *countAllParmsOnBoundary, bool *isLoud
) {
  struct dichotomous_PGOF_data gofData;
  gofData.n = anal->n;
  gofData.Y = anal->Y;

  gofData.model = anal->model;
  gofData.model_df = res->model_df;
  gofData.est_parms = res->parms;
  gofData.doses = anal->doses;
  gofData.n_group = anal->n_group;
  gofData.parms = anal->parms;

  struct dichotomous_PGOF_result gofRes;
  std::vector<double> gofExpected(anal->n);
  std::vector<double> gofResidual(anal->n);

  gofRes.n = anal->n;
  gofRes.expected = gofExpected.data();
  gofRes.residual = gofResidual.data();
  gofRes.test_statistic = BMDS_MISSING;
  gofRes.p_value = BMDS_MISSING;
  gofRes.df = BMDS_MISSING;

  compute_dichotomous_pearson_GOF(&gofData, &gofRes);

  gof->test_statistic = gofRes.test_statistic;

  // these will be updated later with bounded parm info
  gof->p_value = gofRes.p_value;
  gof->df = gofRes.df;

  gof->n = gofRes.n;
  for (int i = 0; i < gofRes.n; i++) {
    gof->expected.push_back(gofRes.expected[i]);
    gof->residual.push_back(gofRes.residual[i]);
  }

  // do error bar calcs
  double pHat;
  double z;
  double eb1;
  double eb2;
  double ebDenom;
  double gofAlpha = 0.05;                          // Alpha value for 95% confidence limit
  z = gsl_cdf_ugaussian_Pinv(1.0 - gofAlpha / 2);  // Z score
  for (int i = 0; i < gof->n; i++) {
    pHat = anal->Y[i] / anal->n_group[i];  // observed probability
    eb1 = (2 * anal->Y[i] + z * z);
    eb2 =
        z *
        sqrt(z * z - (2 + 1 / anal->n_group[i]) + 4 * pHat * ((anal->n_group[i] - anal->Y[i]) + 1));
    ebDenom = 2.0 * (anal->n_group[i] + z * z);
    gof->ebLower.push_back((eb1 - 1 - eb2) / ebDenom);
    gof->ebUpper.push_back((eb1 + 1 + eb2) / ebDenom);
  }

  // calculate model chi^2 value
  bmdsRes->chisq = 0.0;
  for (int i = 0; i < gofRes.n; i++) {
    bmdsRes->chisq += gofRes.residual[i] * gofRes.residual[i];
  }

  // calculate bayesian BIC_equiv
  Eigen::MatrixXd cov(res->nparms, res->nparms);
  int row = 0;
  int col = 0;
  for (int i = 0; i < res->nparms * res->nparms; i++) {
    col = i / res->nparms;
    row = i - col * res->nparms;
    cov(row, col) = res->cov[i];
  }

  bmdsRes->BIC_equiv =
      res->nparms / 2.0 * log(2.0 * M_PI) + res->max + 0.5 * log(max(0.0, cov.determinant()));
  bmdsRes->BIC_equiv = -1 * bmdsRes->BIC_equiv;

  // calculate dichtomous analysis of deviance
  struct dichotomous_aod aod;
  double A1 = BMDS_MISSING;
  int N1 = BMDS_MISSING;
  double A2 = BMDS_MISSING;
  int N2 = BMDS_MISSING;
  aod.A1 = A1;
  aod.N1 = N1;
  aod.A2 = A2;
  aod.N2 = N2;

  calc_dichoAOD(anal, res, bmdsRes, bmdsAOD, &aod);

  rescale_dichoParms(anal->model, res->parms);

  double estParmCount = 0;

  collect_dicho_bmd_values(anal, res, bmdsRes, *countAllParmsOnBoundary);

  calcDichoAIC(anal, res, bmdsRes, *countAllParmsOnBoundary);

  // incorporate affect of bounded parameters
  int bounded = 0;
  for (int i = 0; i < anal->parms; i++) {
    if (bmdsRes->bounded[i]) {
      bounded++;
    }
  }

  if (*countAllParmsOnBoundary) {
    bmdsAOD->nFit = anal->parms;  // number of estimated parameter
  } else {
    bmdsAOD->nFit = anal->parms - bounded;  // number of estimated parameter
  }
  bmdsAOD->dfFit = anal->n - bmdsAOD->nFit;  // nObs - nEstParms

  if (bmdsAOD->devFit < 0 || bmdsAOD->dfFit < 0) {
    bmdsAOD->pvFit = BMDS_MISSING;
  } else {
    bmdsAOD->pvFit = 1.0 - gsl_cdf_chisq_P(bmdsAOD->devFit, bmdsAOD->dfFit);
  }

  // update df for frequentist models only
  if (anal->prior[1] == 0) {
    // frequentist
    gofRes.df = bmdsAOD->dfFit;
  }
  gof->df = gofRes.df;

  if (gof->df > 0.0) {
    gofRes.p_value = 1.0 - gsl_cdf_chisq_P(bmdsRes->chisq, gof->df);
  } else {
    gofRes.p_value = 1.0;
  }

  if (gof->df <= 0.0) {
    gof->p_value = BMDS_MISSING;
  } else {
    gof->p_value = gofRes.p_value;
  }

  for (int i = 0; i < anal->parms; i++) {
    // std err is sqrt of covariance diagonals unless parameter hit a bound, then report NA
    bmdsRes->stdErr.push_back(BMDS_MISSING);
    bmdsRes->lowerConf.push_back(BMDS_MISSING);
    bmdsRes->upperConf.push_back(BMDS_MISSING);
  }

  calcParmCIs_dicho(res, bmdsRes);
}

void fit_qlinear(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  // how to calc mean
  //  Eigen::MatrixXd mean_d;
  //  Eigen::MatrixXd parms(3, 1);
  //  mean_d = X_compute_mean<dich_qlinearModelNC>(loudIn->Y, loudIn->doses, parms);

  int nparms = 2;
  std::vector<bool> fixedB;
  std::vector<double> fixedV;
  for (int i = 0; i < nparms; i++) {
    fixedB.push_back(false);
    fixedV.push_back(0.0);
  }
  double degree = BMDS_MISSING;

  dich_qlinearModelNC dichotomousM(loudIn->Y, loudIn->doses, degree);
  IDPrior model_prior(loudIn->priorr);
  dBMDModel<dich_qlinearModelNC, IDPrior> model(dichotomousM, model_prior, fixedB, fixedV);

  loudOut->parms.resize(R.rows(), nparms);
  Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(nparms, 1);
  for (int i = 0; i < R.rows(); ++i) {
    double a1 = R(i, 0);
    double b1 = R(i, 1);
    double c1 = R(i, 2);

    double sum = a1 + b1 + c1;
    double p_zero = a1 / sum;
    double p_one = (a1 + b1) / sum;
    double g = p_zero;
    double b = -1.0 * log((1 - p_one) / (1 - p_zero));

    // scale parms for BMDS/ToxicR
    Eigen::VectorXd scaledParms{{g, b}};
    scale_dichoParms(loudIn->model, scaledParms);
    theta.col(0) = scaledParms;

    Eigen::MatrixXd X(loudIn->doses.rows(), 2);
    X.col(0) = loudIn->doses;
    X.col(1) = loudIn->doses;

    loudOut->BMD(i) = calcLoudBMD(&dichotomousM, theta, loudIn->bmdtype, loudIn->bmr, X);
    loudOut->parms.row(i) << g, b;
  }
}

void fit_logistic(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  int nparms = 2;
  std::vector<bool> fixedB;
  std::vector<double> fixedV;
  for (int i = 0; i < nparms; i++) {
    fixedB.push_back(false);
    fixedV.push_back(0.0);
  }
  double degree = BMDS_MISSING;

  dich_logisticModelNC dichotomousM(loudIn->Y, loudIn->doses, degree);
  IDPrior model_prior(loudIn->priorr);
  dBMDModel<dich_logisticModelNC, IDPrior> model(dichotomousM, model_prior, fixedB, fixedV);

  loudOut->parms.resize(R.rows(), nparms);
  Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(nparms, 1);
  for (int i = 0; i < R.rows(); ++i) {
    double a1 = R(i, 0);
    double b1 = R(i, 1);
    double c1 = R(i, 2);

    double sum = a1 + b1 + c1;
    double p_zero = a1 / sum;
    double p_one = (a1 + b1) / sum;

    double a = log(p_zero / (1 - p_zero));
    double b = log(p_one / (1 - p_one)) - a;

    // scale parms for BMDS/ToxicR
    Eigen::VectorXd scaledParms{{a, b}};
    scale_dichoParms(loudIn->model, scaledParms);
    theta.col(0) = scaledParms;

    Eigen::MatrixXd X(loudIn->doses.rows(), 2);
    X.col(0) = loudIn->doses;
    X.col(1) = loudIn->doses;

    loudOut->BMD(i) = calcLoudBMD(&dichotomousM, theta, loudIn->bmdtype, loudIn->bmr, X);
    loudOut->parms.row(i) << a, b;
  }
}

void fit_probit(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  int nparms = 2;
  std::vector<bool> fixedB;
  std::vector<double> fixedV;
  for (int i = 0; i < nparms; i++) {
    fixedB.push_back(false);
    fixedV.push_back(0.0);
  }
  double degree = BMDS_MISSING;

  dich_probitModelNC dichotomousM(loudIn->Y, loudIn->doses, degree);
  IDPrior model_prior(loudIn->priorr);
  dBMDModel<dich_probitModelNC, IDPrior> model(dichotomousM, model_prior, fixedB, fixedV);

  loudOut->parms.resize(R.rows(), nparms);
  Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(nparms, 1);
  for (int i = 0; i < R.rows(); ++i) {
    double a1 = R(i, 0);
    double b1 = R(i, 1);
    double c1 = R(i, 2);

    double sum = a1 + b1 + c1;
    double p_zero = a1 / sum;
    double p_one = (a1 + b1) / sum;

    double a = gsl_cdf_gaussian_Pinv(p_zero, 1.0);
    double b = gsl_cdf_gaussian_Pinv(p_one, 1.0) - a;

    // scale parms for BMDS/ToxicR
    Eigen::VectorXd scaledParms{{a, b}};
    scale_dichoParms(loudIn->model, scaledParms);
    theta.col(0) = scaledParms;

    Eigen::MatrixXd X(loudIn->doses.rows(), 2);
    X.col(0) = loudIn->doses;
    X.col(1) = loudIn->doses;

    loudOut->BMD(i) = calcLoudBMD(&dichotomousM, theta, loudIn->bmdtype, loudIn->bmr, X);
    loudOut->parms.row(i) << a, b;
  }
}

void fit_mstage2(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  int nparms = 3;
  int degree = 2;
  std::vector<bool> fixedB;
  std::vector<double> fixedV;
  for (int i = 0; i < nparms; i++) {
    fixedB.push_back(false);
    fixedV.push_back(0.0);
  }

  dich_multistageNC dichotomousM(loudIn->Y, loudIn->doses, degree);
  IDPrior model_prior(loudIn->priorr);
  dBMDModel<dich_multistageNC, IDPrior> model(dichotomousM, model_prior, fixedB, fixedV);

  loudOut->parms.resize(R.rows(), nparms);
  Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(nparms, 1);
  for (int i = 0; i < R.rows(); ++i) {
    double a11 = R(i, 0);
    double b11 = R(i, 1);
    double c11 = R(i, 2);
    double y1 = R(i, 3);
    double eps = 1e-12;
    if (y1 <= eps) {
      y1 = eps;
    } else if (y1 >= 1.0 - eps) {
      y1 = 1.0 - eps;
    }

    double sum = a11 + b11 + c11;
    double p_zero = a11 / sum;
    double p_one = (a11 + b11) / sum;
    double g = p_zero;
    double b1 = -1.0 * (y1)*log((1 - p_one) / (1 - p_zero));
    double b2 = -1.0 * (1.0 - y1) * log((1 - p_one) / (1 - p_zero));

    // scale parms for BMDS/ToxicR
    Eigen::VectorXd scaledParms{{g, b1, b2}};
    scale_dichoParms(loudIn->model, scaledParms);
    theta.col(0) = scaledParms;

    Eigen::MatrixXd X(loudIn->doses.rows(), 2);
    X.col(0) = loudIn->doses;
    X.col(1) = loudIn->doses;

    loudOut->BMD(i) = calcLoudBMD(&dichotomousM, theta, loudIn->bmdtype, loudIn->bmr, X);
    loudOut->parms.row(i) << g, b1, b2;
  }
}

void fit_loglogistic(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  int nparms = 3;
  std::vector<bool> fixedB;
  std::vector<double> fixedV;
  for (int i = 0; i < nparms; i++) {
    fixedB.push_back(false);
    fixedV.push_back(0.0);
  }
  double degree = BMDS_MISSING;

  dich_loglogisticModelNC dichotomousM(loudIn->Y, loudIn->doses, degree);
  IDPrior model_prior(loudIn->priorr);
  dBMDModel<dich_loglogisticModelNC, IDPrior> model(dichotomousM, model_prior, fixedB, fixedV);

  loudOut->parms.resize(R.rows(), nparms);
  Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(nparms, 1);
  for (int i = 0; i < R.rows(); ++i) {
    double a1 = R(i, 0);
    double a2 = R(i, 1);
    double a3 = R(i, 2);
    double b = R(i, 3);

    double sum = a1 + a2 + a3;
    double p_zero = a1 / sum;
    double p_one = (a1 + a2) / sum;

    double g = p_zero;
    double a = -1.0 * log((1 - p_one) / (p_one - p_zero));

    // scale parms for BMDS/ToxicR
    Eigen::VectorXd scaledParms{{g, a, b}};
    scale_dichoParms(loudIn->model, scaledParms);
    theta.col(0) = scaledParms;

    Eigen::MatrixXd X(loudIn->doses.rows(), 2);
    X.col(0) = loudIn->doses;
    X.col(1) = loudIn->doses;

    loudOut->BMD(i) = calcLoudBMD(&dichotomousM, theta, loudIn->bmdtype, loudIn->bmr, X);
    loudOut->parms.row(i) << g, a, b;
  }
}

void fit_logprobit(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  int nparms = 3;
  std::vector<bool> fixedB;
  std::vector<double> fixedV;
  for (int i = 0; i < nparms; i++) {
    fixedB.push_back(false);
    fixedV.push_back(0.0);
  }
  double degree = BMDS_MISSING;

  dich_logProbitModelNC dichotomousM(loudIn->Y, loudIn->doses, degree);
  IDPrior model_prior(loudIn->priorr);
  dBMDModel<dich_logProbitModelNC, IDPrior> model(dichotomousM, model_prior, fixedB, fixedV);

  loudOut->parms.resize(R.rows(), nparms);
  Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(nparms, 1);
  for (int i = 0; i < R.rows(); ++i) {
    double a1 = R(i, 0);
    double b1 = R(i, 1);
    double c1 = R(i, 2);
    double b = R(i, 3);

    double sum = a1 + b1 + c1;
    double p_zero = a1 / sum;
    double p_one = (a1 + b1) / sum;

    double g = p_zero;
    double a = gsl_cdf_gaussian_Pinv((p_one - p_zero) / (1 - p_zero), 1.0);

    // scale parms for BMDS/ToxicR
    Eigen::VectorXd scaledParms{{g, a, b}};
    scale_dichoParms(loudIn->model, scaledParms);
    theta.col(0) = scaledParms;

    Eigen::MatrixXd X(loudIn->doses.rows(), 2);
    X.col(0) = loudIn->doses;
    X.col(1) = loudIn->doses;

    loudOut->BMD(i) = calcLoudBMD(&dichotomousM, theta, loudIn->bmdtype, loudIn->bmr, X);
    loudOut->parms.row(i) << g, a, b;
  }
}

void fit_dhill(const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R) {
  int nparms = 4;
  std::vector<bool> fixedB;
  std::vector<double> fixedV;
  for (int i = 0; i < nparms; i++) {
    fixedB.push_back(false);
    fixedV.push_back(0.0);
  }
  double degree = BMDS_MISSING;

  dich_hillModelNC dichotomousM(loudIn->Y, loudIn->doses, degree);
  IDPrior model_prior(loudIn->priorr);
  dBMDModel<dich_hillModelNC, IDPrior> model(dichotomousM, model_prior, fixedB, fixedV);

  loudOut->parms.resize(R.rows(), nparms);
  Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(nparms, 1);
  for (int i = 0; i < R.rows(); ++i) {
    double g = R(i, 0);
    double v = R(i, 1);
    double a = R(i, 2);
    double b = R(i, 3);

    // scale parms for BMDS/ToxicR
    Eigen::VectorXd scaledParms{{g, v, a, b}};
    scale_dichoParms(loudIn->model, scaledParms);
    theta.col(0) = scaledParms;

    Eigen::MatrixXd X(loudIn->doses.rows(), 2);
    X.col(0) = loudIn->doses;
    X.col(1) = loudIn->doses;

    loudOut->BMD(i) = calcLoudBMD(&dichotomousM, theta, loudIn->bmdtype, loudIn->bmr, X);
    loudOut->parms.row(i) << g, v, a, b;
  }
}

void fit_weibull(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  int nparms = 3;
  std::vector<bool> fixedB;
  std::vector<double> fixedV;
  for (int i = 0; i < nparms; i++) {
    fixedB.push_back(false);
    fixedV.push_back(0.0);
  }
  double degree = BMDS_MISSING;

  dich_weibullModelNC dichotomousM(loudIn->Y, loudIn->doses, degree);
  IDPrior model_prior(loudIn->priorr);
  dBMDModel<dich_weibullModelNC, IDPrior> model(dichotomousM, model_prior, fixedB, fixedV);

  loudOut->parms.resize(R.rows(), nparms);
  Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(nparms, 1);
  for (int i = 0; i < R.rows(); ++i) {
    double a1 = R(i, 0);
    double b1 = R(i, 1);
    double c1 = R(i, 2);
    double a = R(i, 3);

    double sum = a1 + b1 + c1;
    double p_zero = a1 / sum;
    double p_one = (a1 + b1) / sum;
    double g = p_zero;
    double b = -1.0 * log((1 - p_one) / (1 - p_zero));

    // scale parms for BMDS/ToxicR
    Eigen::VectorXd scaledParms{{g, a, b}};
    scale_dichoParms(loudIn->model, scaledParms);
    theta.col(0) = scaledParms;

    Eigen::MatrixXd X(loudIn->doses.rows(), 2);
    X.col(0) = loudIn->doses;
    X.col(1) = loudIn->doses;

    loudOut->BMD(i) = calcLoudBMD(&dichotomousM, theta, loudIn->bmdtype, loudIn->bmr, X);
    loudOut->parms.row(i) << g, a, b;
  }
}

void fit_dgamma(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  int nparms = 3;
  std::vector<bool> fixedB;
  std::vector<double> fixedV;
  for (int i = 0; i < nparms; i++) {
    fixedB.push_back(false);
    fixedV.push_back(0.0);
  }
  double degree = BMDS_MISSING;

  dich_gammaModelNC dichotomousM(loudIn->Y, loudIn->doses, degree);
  IDPrior model_prior(loudIn->priorr);
  dBMDModel<dich_gammaModelNC, IDPrior> model(dichotomousM, model_prior, fixedB, fixedV);

  loudOut->parms.resize(R.rows(), nparms);
  Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(nparms, 1);
  for (int i = 0; i < R.rows(); ++i) {
    double a1 = R(i, 0);
    double b1 = R(i, 1);
    double c1 = R(i, 2);
    double alpha = R(i, 3);

    double sum = a1 + b1 + c1;
    double p_zero = a1 / sum;
    double p_one = (a1 + b1) / sum;

    double g = p_zero;
    double b = safe_gamma_pinv((p_one - p_zero) / (1 - p_zero), alpha, 1.0);

    // scale parms for BMDS/ToxicR
    Eigen::VectorXd scaledParms{{g, alpha, b}};
    scale_dichoParms(loudIn->model, scaledParms);
    theta.col(0) = scaledParms;

    Eigen::MatrixXd X(loudIn->doses.rows(), 2);
    X.col(0) = loudIn->doses;
    X.col(1) = loudIn->doses;

    loudOut->BMD(i) = calcLoudBMD(&dichotomousM, theta, loudIn->bmdtype, loudIn->bmr, X);
    loudOut->parms.row(i) << g, alpha, b;
  }
}

void fit_cpower(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  // convert R (loud approach) to theta (ToxicR) for BMD calc
  bool suff_stat = loudIn->datatype == loud_datatype::l_summary;
  bool bConstVar =
      loudIn->dist != distribution::normal_ncv;  // don't need to check lognormal for power
  // power model only has normal distribtion (cv)
  normalPOWER_BMD_NC model(loudIn->Y, loudIn->doses, suff_stat, bConstVar, 0);

  Eigen::MatrixXd parms;
  bool isIncreasing = true;
  if (loudIn->sign < 0) isIncreasing = false;
  if (bConstVar) {
    // CV
    parms.resize(R.rows(), 4);
    Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(4, 1);
    for (int i = 0; i < R.rows(); ++i) {
      theta(0, 0) = R(i, 0);             // m0 to gamma
      theta(1, 0) = R(i, 1) - R(i, 0);   // b to beta
      theta(2, 0) = R(i, 2);             // n to k
      theta(3, 0) = log(1.0 / R(i, 3));  // alpha = log(1/prec)  //BMDS expects ln(alpha)
      loudOut->BMD(i) =
          calcLoudBMD(model, theta, loudIn->bmdtype, loudIn->bmr, isIncreasing, loudIn->tailProb);
      parms.row(i) << theta(0, 0), theta(1, 0), theta(2, 0),
          exp(theta(3, 0));  // converts ln(alpha) to alpha
    }
  } else {
    // NCV
    parms.resize(R.rows(), 5);
    Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(5, 1);
    for (int i = 0; i < R.rows(); ++i) {
      theta(0, 0) = R(i, 0);            // m0 to gamma
      theta(1, 0) = R(i, 1) - R(i, 0);  // b to beta
      theta(2, 0) = R(i, 2);            // n to k

      theta(3, 0) = log(R(i, 3) / R(i, 4)) / log(R(i, 1) / R(i, 0));
      theta(4, 0) =
          log(1.0 / (R(i, 3) * pow(R(i, 0), theta(3, 0))));  // alpha = log(sigma0sq/(m0^rho))

      loudOut->BMD(i) =
          calcLoudBMD(model, theta, loudIn->bmdtype, loudIn->bmr, isIncreasing, loudIn->tailProb);

      parms.row(i) << theta(0, 0), theta(1, 0), theta(2, 0), theta(3, 0),
          exp(theta(4, 0));  // return alpha
    }
  }

  // loudOut->parms = R;
  loudOut->parms = parms;
}

void fit_cexp3(const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R) {
  // convert R (loud approach) to theta (ToxicR) for BMD calc
  bool suff_stat = loudIn->datatype == loud_datatype::l_summary;
  bool bConstVar = loudIn->dist != distribution::normal_ncv;
  Eigen::MatrixXd parms;
  bool isIncreasing = true;
  if (loudIn->sign < 0) isIncreasing = false;
  if (bConstVar) {
    // CV
    Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(5, 1);
    parms.resize(R.rows(), 4);
    if (loudIn->dist == distribution::log_normal) {
      lognormalEXPONENTIAL_BMD_NC model(loudIn->Y, loudIn->doses, suff_stat, bConstVar, 3);
      for (int i = 0; i < R.rows(); ++i) {
        theta(0, 0) = exp(R(i, 0));                                                  // m0
        theta(1, 0) = pow(fabs(log(exp(R(i, 1)) / exp(R(i, 0)))), (1.0 / R(i, 2)));  // b to beta
        theta(3, 0) = R(i, 2);                                                       // n
        theta(4, 0) = log(1.0 / R(i, 3));  // BMDS expects ln(alpha)
        loudOut->BMD(i) =
            calcLoudBMD(model, theta, loudIn->bmdtype, loudIn->bmr, isIncreasing, loudIn->tailProb);
        parms.row(i) << theta(0, 0), theta(1, 0), theta(3, 0),
            theta(4, 0);  // return ln(alpha) for log dist
      }

    } else {
      normalEXPONENTIAL_BMD_NC model(loudIn->Y, loudIn->doses, suff_stat, bConstVar, 3);
      for (int i = 0; i < R.rows(); ++i) {
        theta(0, 0) = R(i, 0);                                                  // m0
        theta(1, 0) = pow(loudIn->sign * log(R(i, 1) / R(i, 0)), 1 / R(i, 2));  // b to beta
        theta(3, 0) = R(i, 2);                                                  // n
        theta(4, 0) = log(1.0 / R(i, 3));  // alpha->log(1/variance) //BMDS expects ln(alpha)
        loudOut->BMD(i) =
            calcLoudBMD(model, theta, loudIn->bmdtype, loudIn->bmr, isIncreasing, loudIn->tailProb);
        parms.row(i) << theta(0, 0), theta(1, 0), theta(3, 0),
            exp(theta(4, 0));  // return alpha for CV dist
      }
    }
  } else {
    // NCV
    normalEXPONENTIAL_BMD_NC model(loudIn->Y, loudIn->doses, suff_stat, bConstVar, 3);
    Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(6, 1);
    parms.resize(R.rows(), 5);
    for (int i = 0; i < R.rows(); ++i) {
      theta(0, 0) = R(i, 0);                                                  // m0
      theta(1, 0) = pow(loudIn->sign * log(R(i, 1) / R(i, 0)), 1 / R(i, 2));  // b to beta
      theta(3, 0) = R(i, 2);                                                  // n
      theta(4, 0) = log(R(i, 3) / R(i, 4)) /
                    log(R(i, 1) / R(i, 0));  // rho = log(simga1sq/sigma0sq)/(log(m1/m0)
      theta(5, 0) =
          log(1.0 / (R(i, 3) * pow(R(i, 0), theta(4, 0))));  // alpha = log(sigma0sq/(m0^rho))
      loudOut->BMD(i) =
          calcLoudBMD(model, theta, loudIn->bmdtype, loudIn->bmr, isIncreasing, loudIn->tailProb);
      parms.row(i) << theta(0, 0), theta(1, 0), theta(3, 0), theta(4, 0),
          exp(theta(5, 0));  // return alpha for NCV dist
    }
  }
  loudOut->parms = parms;
};

void fit_cexp5(const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R) {
  // convert R (loud approach) to theta (ToxicR) for BMD calc
  bool suff_stat = loudIn->datatype == loud_datatype::l_summary;
  bool bConstVar = loudIn->dist != distribution::normal_ncv;
  Eigen::MatrixXd parms;
  bool isIncreasing = true;
  if (loudIn->sign < 0) isIncreasing = false;
  if (bConstVar) {
    // CV
    Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(5, 1);
    parms.resize(R.rows(), 5);
    if (loudIn->dist == distribution::log_normal) {
      lognormalEXPONENTIAL_BMD_NC model(loudIn->Y, loudIn->doses, suff_stat, bConstVar, 0);
      for (int i = 0; i < R.rows(); ++i) {
        theta(0, 0) = exp(R(i, 0));  // m0
        theta(1, 0) = R(i, 2);       // b to beta
        theta(2, 0) =
            log((exp(R(i, 0)) - exp(R(i, 1)) * exp(pow(R(i, 2), R(i, 3)))) /
                (exp(R(i, 0)) - exp(R(i, 0)) * exp(pow(R(i, 2), R(i, 3))))
            );                             // c  note: BMDS expects ln(c)
        theta(3, 0) = R(i, 3);             // n
        theta(4, 0) = log(1.0 / R(i, 4));  // alpha note: BMDS expects ln(alpha)
        loudOut->BMD(i) =
            calcLoudBMD(model, theta, loudIn->bmdtype, loudIn->bmr, isIncreasing, loudIn->tailProb);
        parms.row(i) << theta(0, 0), theta(1, 0), exp(theta(2, 0)), theta(3, 0),
            theta(4, 0);  // return ln(alpha) for log dist
      }

    } else {
      normalEXPONENTIAL_BMD_NC model(loudIn->Y, loudIn->doses, suff_stat, bConstVar, 0);
      for (int i = 0; i < R.rows(); ++i) {
        theta(0, 0) = R(i, 0);  // m0
        theta(1, 0) = R(i, 2);  // b to beta
        theta(2, 0) =
            log((R(i, 0) - R(i, 1) * exp(pow(R(i, 2), R(i, 3)))) /
                (R(i, 0) - R(i, 0) * exp(pow(R(i, 2), R(i, 3)))));  // c
        theta(3, 0) = R(i, 3);                                      // n
        theta(4, 0) = log(1.0 / R(i, 4));                           // BMDS expects ln(alpha)
        loudOut->BMD(i) =
            calcLoudBMD(model, theta, loudIn->bmdtype, loudIn->bmr, isIncreasing, loudIn->tailProb);
        parms.row(i) << theta(0, 0), theta(1, 0), exp(theta(2, 0)), theta(3, 0),
            exp(theta(4, 0));  // return alpha for CV dist
      }
    }
  } else {
    // NCV
    Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(6, 1);
    parms.resize(R.rows(), 6);
    normalEXPONENTIAL_BMD_NC model(loudIn->Y, loudIn->doses, suff_stat, bConstVar, 0);
    for (int i = 0; i < R.rows(); ++i) {
      theta(0, 0) = R(i, 0);  // m0
      theta(1, 0) = R(i, 2);  // b to beta
      theta(2, 0) =
          log((R(i, 0) - R(i, 1) * exp(pow(R(i, 2), R(i, 3)))) /
              (R(i, 0) - R(i, 0) * exp(pow(R(i, 2), R(i, 3)))));  // c
      theta(3, 0) = R(i, 3);                                      // n
      theta(4, 0) = log(R(i, 4) / R(i, 5)) / log(R(i, 1) / R(i, 0));
      theta(5, 0) = log(1.0 / (R(i, 4) * pow(R(i, 0), theta(4, 0))));  // alpha
      loudOut->BMD(i) =
          calcLoudBMD(model, theta, loudIn->bmdtype, loudIn->bmr, isIncreasing, loudIn->tailProb);
      parms.row(i) << theta(0, 0), theta(1, 0), exp(theta(2, 0)), theta(3, 0), theta(4, 0),
          exp(theta(5, 0));  // return alpha for NCV dist
    }
  }
  loudOut->parms = parms;
};

void fit_chill(const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R) {
  // convert R (loud approach) to theta (ToxicR) for BMD calc
  bool suff_stat = loudIn->datatype == loud_datatype::l_summary;
  bool bConstVar = loudIn->dist != distribution::normal_ncv;
  Eigen::MatrixXd parms;
  bool isIncreasing = true;
  if (loudIn->sign < 0) isIncreasing = false;
  if (bConstVar) {
    // CV  (no lognormal for BMDS Hill)
    Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(5, 1);
    parms.resize(R.rows(), 5);
    normalHILL_BMD_NC model(loudIn->Y, loudIn->doses, suff_stat, bConstVar, 0);
    for (int i = 0; i < R.rows(); ++i) {
      theta(0, 0) = R(i, 0);                                            // m0
      theta(2, 0) = R(i, 2);                                            // k
      theta(3, 0) = R(i, 3);                                            // n
      theta(1, 0) = (R(i, 1) - R(i, 0)) * (pow(R(i, 2), R(i, 3)) + 1);  // m0 and m1 to nu (v)
      theta(4, 0) = log(1.0 / R(i, 4));                                 // alpha
      loudOut->BMD(i) =
          calcLoudBMD(model, theta, loudIn->bmdtype, loudIn->bmr, isIncreasing, loudIn->tailProb);
      parms.row(i) << theta(0, 0), theta(1, 0), theta(2, 0), theta(3, 0), exp(theta(4, 0));
    }
  } else {
    // NCV
    Eigen::MatrixXd theta = Eigen::MatrixXd::Zero(6, 1);
    parms.resize(R.rows(), 6);
    normalHILL_BMD_NC model(loudIn->Y, loudIn->doses, suff_stat, bConstVar, 0);
    for (int i = 0; i < R.rows(); ++i) {
      theta(0, 0) = R(i, 0);                                            // m0
      theta(2, 0) = R(i, 2);                                            // k
      theta(3, 0) = R(i, 3);                                            // n
      theta(1, 0) = (R(i, 1) - R(i, 0)) * (pow(R(i, 2), R(i, 3)) + 1);  // m0 and m1 to nu (v)
      theta(4, 0) = log(R(i, 4) / R(i, 5)) / log(R(i, 1) / R(i, 0));    // rho
      theta(5, 0) = log(1.0 / (R(i, 4) * pow(R(i, 0), theta(4, 0))));   // alpha
      loudOut->BMD(i) =
          calcLoudBMD(model, theta, loudIn->bmdtype, loudIn->bmr, isIncreasing, loudIn->tailProb);
      parms.row(i) << theta(0, 0), theta(1, 0), theta(2, 0), theta(3, 0), theta(4, 0),
          exp(theta(5, 0));
    }
  }
  loudOut->parms = parms;
}

void fit_chill_efsa(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  cont_model model = l_hill_efsa;

  Eigen::MatrixXd parms;
  bool suff_stat = loudIn->datatype == loud_datatype::l_summary;
  bool bConstVar = loudIn->dist != distribution::normal_ncv;
  bool isIncreasing = true;
  if (loudIn->sign < 0) isIncreasing = false;
  bool isNormal = true;

  if (bConstVar) {
    parms.resize(R.rows(), 5);
    if (loudIn->dist == distribution::log_normal) {
      // LogCV
      isNormal = false;
      for (int i = 0; i < R.rows(); ++i) {
        double m0 = exp(R(i, 0));
        double m1 = exp(R(i, 1));
        double b = R(i, 2);
        double d = R(i, 3);
        double c = ((m1 - m0) / m0) * (pow(b, d) + 1) + 1;
        double alpha = 1.0 / R(i, 4);
        parms.row(i) << m0, b, c, d, log(alpha);  // return ln(alpha) for log dist
        loudOut->BMD(i) = calcLoudBMD(
            model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
            loudIn->tailProb
        );
      }
    } else {
      // CV
      for (int i = 0; i < R.rows(); ++i) {
        double m0 = R(i, 0);
        double m1 = R(i, 1);
        double b = R(i, 2);
        double d = R(i, 3);
        double c = ((m1 - m0) / m0) * (pow(b, d) + 1) + 1;
        double alpha = 1.0 / R(i, 4);
        parms.row(i) << m0, b, c, d, alpha;
        loudOut->BMD(i) = calcLoudBMD(
            model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
            loudIn->tailProb
        );
      }
    }
  } else {
    // NCV
    parms.resize(R.rows(), 6);
    for (int i = 0; i < R.rows(); ++i) {
      double m0 = R(i, 0);
      double m1 = R(i, 1);
      double b = R(i, 2);
      double d = R(i, 3);
      double c = ((m1 - m0) / m0) * (pow(b, d) + 1) + 1;
      double rho = log(R(i, 4) / R(i, 5)) / log(R(i, 1) / R(i, 0));
      double alpha = log(1.0 / (R(i, 4) * pow(R(i, 0), rho)));
      parms.row(i) << m0, b, c, d, rho, alpha;
      loudOut->BMD(i) = calcLoudBMD(
          model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
          loudIn->tailProb
      );
    }
  }

  loudOut->parms = parms;
};

void fit_cinvexp_efsa(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  cont_model model = l_invexp_efsa;

  Eigen::MatrixXd parms;
  bool suff_stat = loudIn->datatype == loud_datatype::l_summary;
  bool bConstVar = loudIn->dist != distribution::normal_ncv;
  bool isIncreasing = true;
  if (loudIn->sign < 0) isIncreasing = false;
  bool isNormal = true;

  if (bConstVar) {
    parms.resize(R.rows(), 5);
    if (loudIn->dist == distribution::log_normal) {
      // LogCV
      isNormal = false;
      for (int i = 0; i < R.rows(); ++i) {
        double m0 = exp(R(i, 0));
        double m1 = exp(R(i, 1));
        double b = R(i, 2);
        double d = R(i, 3);
        double c = (m1 - m0 + m0 * exp(-b)) / (m0 * exp(-b));
        double alpha = 1.0 / R(i, 4);
        parms.row(i) << m0, b, c, d, log(alpha);  // return ln(alpha) for log dist
        loudOut->BMD(i) = calcLoudBMD(
            model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
            loudIn->tailProb
        );
      }
    } else {
      // CV
      for (int i = 0; i < R.rows(); ++i) {
        double m0 = R(i, 0);
        double m1 = R(i, 1);
        double b = R(i, 2);
        double d = R(i, 3);
        double c = (m1 - m0 + m0 * exp(-b)) / (m0 * exp(-b));
        double alpha = 1.0 / R(i, 4);
        parms.row(i) << m0, b, c, d, alpha;
        loudOut->BMD(i) = calcLoudBMD(
            model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
            loudIn->tailProb
        );
      }
    }
  } else {
    // NCV
    parms.resize(R.rows(), 6);
    for (int i = 0; i < R.rows(); ++i) {
      double m0 = R(i, 0);
      double m1 = R(i, 1);
      double b = R(i, 2);
      double d = R(i, 3);
      double c = (m1 - m0 + m0 * exp(-b)) / (m0 * exp(-b));
      double rho = log(R(i, 4) / R(i, 5)) / log(R(i, 1) / R(i, 0));
      double alpha = log(1.0 / (R(i, 4) * pow(R(i, 0), rho)));
      parms.row(i) << m0, b, c, d, rho, alpha;
      loudOut->BMD(i) = calcLoudBMD(
          model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
          loudIn->tailProb
      );
    }
  }
  loudOut->parms = parms;
};

void fit_clog_efsa(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  cont_model model = l_lognormal_efsa;

  Eigen::MatrixXd parms;
  bool suff_stat = loudIn->datatype == loud_datatype::l_summary;
  bool bConstVar = loudIn->dist != distribution::normal_ncv;
  bool isIncreasing = true;
  if (loudIn->sign < 0) isIncreasing = false;
  bool isNormal = true;

  if (bConstVar) {
    parms.resize(R.rows(), 5);
    if (loudIn->dist == distribution::log_normal) {
      // LogCV
      isNormal = false;
      for (int i = 0; i < R.rows(); ++i) {
        double m0 = exp(R(i, 0));
        double m1 = exp(R(i, 1));
        double b = R(i, 2);
        double d = R(i, 3);
        double pnorm = gsl_cdf_gaussian_P(log(b), 1.0);
        double c = (m1 - m0 + m0 * pnorm) / (m0 * pnorm);
        double alpha = 1.0 / R(i, 4);
        parms.row(i) << m0, b, c, d, log(alpha);  // return ln(alpha) for log dist
        loudOut->BMD(i) = calcLoudBMD(
            model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
            loudIn->tailProb
        );
      }
    } else {
      // CV
      for (int i = 0; i < R.rows(); ++i) {
        double m0 = R(i, 0);
        double m1 = R(i, 1);
        double b = R(i, 2);
        double d = R(i, 3);
        double pnorm = gsl_cdf_gaussian_P(log(b), 1.0);
        double c = (m1 - m0 + m0 * pnorm) / (m0 * pnorm);
        double alpha = 1.0 / R(i, 4);
        parms.row(i) << m0, b, c, d, alpha;
        loudOut->BMD(i) = calcLoudBMD(
            model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
            loudIn->tailProb
        );
      }
    }
  } else {
    // NCV
    parms.resize(R.rows(), 6);
    for (int i = 0; i < R.rows(); ++i) {
      double m0 = R(i, 0);
      double m1 = R(i, 1);
      double b = R(i, 2);
      double d = R(i, 3);
      double pnorm = gsl_cdf_gaussian_P(log(b), 1.0);
      double c = (m1 - m0 + m0 * pnorm) / (m0 * pnorm);
      double rho = log(R(i, 4) / R(i, 5)) / log(R(i, 1) / R(i, 0));
      double alpha = log(1.0 / (R(i, 4) * pow(R(i, 0), rho)));
      parms.row(i) << m0, b, c, d, rho, alpha;
      loudOut->BMD(i) = calcLoudBMD(
          model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
          loudIn->tailProb
      );
    }
  }

  loudOut->parms = parms;
};

void fit_cgamma_efsa(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  cont_model model = l_gamma_efsa;

  Eigen::MatrixXd parms;
  bool suff_stat = loudIn->datatype == loud_datatype::l_summary;
  bool bConstVar = loudIn->dist != distribution::normal_ncv;
  bool isIncreasing = true;
  if (loudIn->sign < 0) isIncreasing = false;
  bool isNormal = true;

  if (bConstVar) {
    parms.resize(R.rows(), 5);
    if (loudIn->dist == distribution::log_normal) {
      // LogCV
      isNormal = false;
      for (int i = 0; i < R.rows(); ++i) {
        double m0 = exp(R(i, 0));
        double m1 = exp(R(i, 1));
        double b = R(i, 2);
        double d = R(i, 3);
        double pgamma = gsl_cdf_gamma_P(b, d, 1.0);
        double c = (m1 - m0) / (m0 * pgamma) + 1;
        double alpha = 1.0 / R(i, 4);
        parms.row(i) << m0, b, c, d, log(alpha);  // return ln(alpha) for log dist
        loudOut->BMD(i) = calcLoudBMD(
            model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
            loudIn->tailProb
        );
      }
    } else {
      // CV
      for (int i = 0; i < R.rows(); ++i) {
        double m0 = R(i, 0);
        double m1 = R(i, 1);
        double b = R(i, 2);
        double d = R(i, 3);
        double pgamma = gsl_cdf_gamma_P(b, d, 1.0);
        double c = (m1 - m0) / (m0 * pgamma) + 1;
        double alpha = 1.0 / R(i, 4);
        parms.row(i) << m0, b, c, d, alpha;
        loudOut->BMD(i) = calcLoudBMD(
            model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
            loudIn->tailProb
        );
      }
    }
  } else {
    // NCV
    parms.resize(R.rows(), 6);
    for (int i = 0; i < R.rows(); ++i) {
      double m0 = R(i, 0);
      double m1 = R(i, 1);
      double b = R(i, 2);
      double d = R(i, 3);
      double pgamma = gsl_cdf_gamma_P(b, d, 1.0);
      double c = (m1 - m0) / (m0 * pgamma) + 1;
      double rho = log(R(i, 4) / R(i, 5)) / log(R(i, 1) / R(i, 0));
      double alpha = log(1.0 / (R(i, 4) * pow(R(i, 0), rho)));
      parms.row(i) << m0, b, c, d, rho, alpha;
      loudOut->BMD(i) = calcLoudBMD(
          model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
          loudIn->tailProb
      );
    }
  }

  loudOut->parms = parms;
};

void fit_clms_efsa(
    const struct fitInput *loudIn, struct fitResult *loudOut, const Eigen::MatrixXd &R
) {
  cont_model model = l_lms_efsa;

  Eigen::MatrixXd parms;
  bool suff_stat = loudIn->datatype == loud_datatype::l_summary;
  bool bConstVar = loudIn->dist != distribution::normal_ncv;
  bool isIncreasing = true;
  if (loudIn->sign < 0) isIncreasing = false;
  bool isNormal = true;

  if (bConstVar) {
    parms.resize(R.rows(), 5);
    if (loudIn->dist == distribution::log_normal) {
      // LogCV
      isNormal = false;
      for (int i = 0; i < R.rows(); ++i) {
        double m0 = exp(R(i, 0));
        double m1 = exp(R(i, 1));
        double b = R(i, 2);
        double d = R(i, 3);
        double c = (m1 - m0 * exp(-b - d)) / (m0 - m0 * exp(-b - d));
        double alpha = 1.0 / R(i, 4);
        parms.row(i) << m0, b, c, d, log(alpha);  // return ln(alpha) for log dist
        loudOut->BMD(i) = calcLoudBMD(
            model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
            loudIn->tailProb
        );
      }
    } else {
      // CV
      for (int i = 0; i < R.rows(); ++i) {
        double m0 = R(i, 0);
        double m1 = R(i, 1);
        double b = R(i, 2);
        double d = R(i, 3);
        double c = (m1 - m0 * exp(-b - d)) / (m0 - m0 * exp(-b - d));
        double alpha = 1.0 / R(i, 4);
        parms.row(i) << m0, b, c, d, alpha;
        loudOut->BMD(i) = calcLoudBMD(
            model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
            loudIn->tailProb
        );
      }
    }
  } else {
    // NCV
    parms.resize(R.rows(), 6);
    for (int i = 0; i < R.rows(); ++i) {
      double m0 = R(i, 0);
      double m1 = R(i, 1);
      double b = R(i, 2);
      double d = R(i, 3);
      double c = (m1 - m0 * exp(-b - d)) / (m0 - m0 * exp(-b - d));
      double rho = log(R(i, 4) / R(i, 5)) / log(R(i, 1) / R(i, 0));
      double alpha = log(1.0 / (R(i, 4) * pow(R(i, 0), rho)));
      parms.row(i) << m0, b, c, d, rho, alpha;
      loudOut->BMD(i) = calcLoudBMD(
          model, parms.row(i), loudIn->bmdtype, loudIn->bmr, bConstVar, isNormal, isIncreasing,
          loudIn->tailProb
      );
    }
  }

  loudOut->parms = parms;
};

double calcBMD_hill_efsa(
    cont_model model, Eigen::VectorXd parms, contbmd BMDtype, double bmr, bool constVar,
    bool isNormal, bool isIncreasing, double tailProb
) {
  double m0 = parms(0);
  double b = parms(1);
  double c = parms(2);
  double d = parms(3);
  double alpha;
  double rho;
  double var;
  double dir = 1.0;
  if (!isIncreasing) dir = -1.0;
  if (constVar) {
    alpha = parms(4);
    if (isNormal) {
      var = sqrt(alpha);
    } else {
      alpha = exp(alpha);  // convert log-alpha to alpha
      var = sqrt((exp(alpha) - 1.0) * exp(2.0 * log(m0) + alpha));
    }
  } else {
    rho = parms(4);
    alpha = parms(5);
    var = sqrt(exp(alpha) * pow(m0, rho));
  }
  double bmd = BMDS_MISSING;

  switch (BMDtype) {
    case CONTINUOUS_BMD_ABSOLUTE:
      break;
    case CONTINUOUS_BMD_REL_DEV:
      bmd = pow(-1 * (-1 * c * dir + bmr + dir) / (pow(b, d) * bmr), -1.0 / d);
      break;
    case CONTINUOUS_BMD_STD_DEV:
      bmd =
          pow(-1 * (-1 * dir * c * m0 + dir * m0 + var * bmr) / (pow(b, d) * var * bmr), -1.0 / d);
      break;
    case CONTINUOUS_BMD_POINT:
      break;
    case CONTINUOUS_BMD_EXTRA:
      break;
    case CONTINUOUS_BMD_HYBRID_EXTRA:
      break;
    default:
      std::cout << "Incorrect BMDtype for calcBMD_hill_efsa" << std::endl;
  }

  return bmd;
}

double calcBMD_invexp_efsa(
    cont_model model, Eigen::VectorXd parms, contbmd BMDtype, double bmr, bool constVar,
    bool isNormal, bool isIncreasing, double tailProb
) {
  double m0 = parms(0);
  double b = parms(1);
  double c = parms(2);
  double d = parms(3);
  double alpha;
  double rho;
  double var;
  double dir = 1.0;
  if (!isIncreasing) dir = -1.0;
  if (constVar) {
    alpha = parms(4);
    if (isNormal) {
      var = sqrt(alpha);
    } else {
      alpha = exp(alpha);  // convert log-alpha to alpha
      var = sqrt((exp(alpha) - 1.0) * exp(2.0 * log(m0) + alpha));
    }
  } else {
    rho = parms(4);
    alpha = parms(5);
    var = sqrt(exp(alpha) * pow(m0, rho));
  }
  double bmd = BMDS_MISSING;

  switch (BMDtype) {
    case CONTINUOUS_BMD_ABSOLUTE:
      break;
    case CONTINUOUS_BMD_REL_DEV:
      bmd = pow(b / log(dir * (c / bmr) - dir * (1.0 / bmr)), 1.0 / d);
      break;
    case CONTINUOUS_BMD_STD_DEV:
      bmd = pow(b / log(dir * (m0 * c / (var * bmr)) - dir * (m0 / (var * bmr))), 1.0 / d);
      break;
    case CONTINUOUS_BMD_POINT:
      break;
    case CONTINUOUS_BMD_EXTRA:
      break;
    case CONTINUOUS_BMD_HYBRID_EXTRA:
      break;
    default:
      std::cout << "Incorrect BMDtype for calcBMD_invexp_efsa" << std::endl;
  }

  return bmd;
}

double calcBMD_log_efsa(
    cont_model model, Eigen::VectorXd parms, contbmd BMDtype, double bmr, bool constVar,
    bool isNormal, bool isIncreasing, double tailProb
) {
  double m0 = parms(0);
  double b = parms(1);
  double c = parms(2);
  double d = parms(3);
  double alpha;
  double rho;
  double var;
  double dir = 1.0;
  if (!isIncreasing) dir = -1.0;
  if (constVar) {
    alpha = parms(4);
    if (isNormal) {
      var = sqrt(alpha);
    } else {
      alpha = exp(alpha);  // convert log-alpha to alpha
      var = sqrt((exp(alpha) - 1) * exp(2 * log(m0) + alpha));
    }
  } else {
    rho = parms(4);
    alpha = parms(5);
    var = sqrt(exp(alpha) * pow(m0, rho));
  }
  double bmd = BMDS_MISSING;

  switch (BMDtype) {
    case CONTINUOUS_BMD_ABSOLUTE:
      break;
    case CONTINUOUS_BMD_REL_DEV:
      bmd = exp((gsl_cdf_gaussian_Pinv(dir * bmr / (c - 1), 1.0) - log(b)) / d);
      break;
    case CONTINUOUS_BMD_STD_DEV:
      bmd =
          exp((gsl_cdf_gaussian_Pinv((((dir * bmr * var + m0) / m0) - 1) / (c - 1), 1.0) - log(b)) /
              d);
      break;
    case CONTINUOUS_BMD_POINT:
      break;
    case CONTINUOUS_BMD_EXTRA:
      break;
    case CONTINUOUS_BMD_HYBRID_EXTRA:
      break;
    default:
      std::cout << "Incorrect BMDtype for calcBMD_log_efsa" << std::endl;
      break;
  }

  return bmd;
}

double calcBMD_gamma_efsa(
    cont_model model, Eigen::VectorXd parms, contbmd BMDtype, double bmr, bool constVar,
    bool isNormal, bool isIncreasing, double tailProb
) {
  double m0 = parms(0);
  double b = parms(1);
  double c = parms(2);
  double d = parms(3);
  double alpha;
  double rho;
  double var;
  double dir = 1.0;
  if (!isIncreasing) dir = -1.0;
  if (constVar) {
    alpha = parms(4);
    if (isNormal) {
      var = sqrt(alpha);
    } else {
      alpha = exp(alpha);  // convert log-alpha to alpha
      var = sqrt((exp(alpha) - 1) * exp(2 * log(m0) + alpha));
    }
  } else {
    rho = parms(4);
    alpha = parms(5);
    var = sqrt(exp(alpha) * pow(m0, rho));
  }
  double bmd = BMDS_MISSING;

  switch (BMDtype) {
    case CONTINUOUS_BMD_ABSOLUTE:
      break;
    case CONTINUOUS_BMD_REL_DEV:
      bmd = safe_gamma_pinv(dir * bmr / (c - 1), d, 1.0) / b;
      break;
    case CONTINUOUS_BMD_STD_DEV:
      bmd = safe_gamma_pinv((((dir * bmr * var + m0) / m0) - 1) / (c - 1), d, 1.0) / b;
      break;
    case CONTINUOUS_BMD_POINT:
      break;
    case CONTINUOUS_BMD_EXTRA:
      break;
    case CONTINUOUS_BMD_HYBRID_EXTRA:
      break;
    default:
      std::cout << "Incorrect BMDtype for calcBMD_gamma_efsa" << std::endl;
      break;
  }

  return bmd;
}

double calcBMD_lms_efsa(
    cont_model model, Eigen::VectorXd parms, contbmd BMDtype, double bmr, bool constVar,
    bool isNormal, bool isIncreasing, double tailProb
) {
  double m0 = parms(0);
  double b = parms(1);
  double c = parms(2);
  double d = parms(3);
  double alpha;
  double rho;
  double var;
  double dir = 1.0;
  if (!isIncreasing) dir = -1.0;
  if (constVar) {
    alpha = parms(4);
    if (isNormal) {
      var = sqrt(alpha);
    } else {
      alpha = exp(alpha);  // convert log-alpha to alpha
      var = sqrt((exp(alpha) - 1) * exp(2 * log(m0) + alpha));
    }
  } else {
    rho = parms(4);
    alpha = parms(5);
    var = sqrt(exp(alpha) * pow(m0, rho));
  }
  double bmd = BMDS_MISSING;

  switch (BMDtype) {
    case CONTINUOUS_BMD_ABSOLUTE:
      break;
    case CONTINUOUS_BMD_REL_DEV:
      bmd = (-b + sqrt(pow(b, 2) + 4 * d * log((c - 1) / (c - dir * bmr - 1)))) / (2 * d);
      break;
    case CONTINUOUS_BMD_STD_DEV:
      bmd =
          (-b + sqrt(
                    pow(b, 2) +
                    4 * d * log((dir * m0 - dir * m0 * c) / (-dir * m0 * c + dir * m0 + bmr * var))
                )) /
          (2 * d);
      break;
    case CONTINUOUS_BMD_POINT:
      break;
    case CONTINUOUS_BMD_EXTRA:
      break;
    case CONTINUOUS_BMD_HYBRID_EXTRA:
      break;
    default:
      std::cout << "Incorrect BMDtype for calcBMD_lms_efsa" << std::endl;
      break;
  }

  return bmd;
}

// this is used for non-BMDS models
double calcLoudBMD(
    cont_model model, Eigen::VectorXd parm, contbmd BMDtype, double bmr, bool constVar,
    bool isNormal, bool isIncreasing, double tailProb
) {
  double bmd = BMDS_MISSING;
  switch (model) {
    case l_hill_efsa:
      bmd =
          calcBMD_hill_efsa(model, parm, BMDtype, bmr, constVar, isNormal, isIncreasing, tailProb);
      break;
    case l_invexp_efsa:
      bmd = calcBMD_invexp_efsa(
          model, parm, BMDtype, bmr, constVar, isNormal, isIncreasing, tailProb
      );
      break;
    case l_lognormal_efsa:
      bmd = calcBMD_log_efsa(model, parm, BMDtype, bmr, constVar, isNormal, isIncreasing, tailProb);
      break;
    case l_gamma_efsa:
      bmd =
          calcBMD_gamma_efsa(model, parm, BMDtype, bmr, constVar, isNormal, isIncreasing, tailProb);
      break;
    case l_lms_efsa:
      bmd = calcBMD_lms_efsa(model, parm, BMDtype, bmr, constVar, isNormal, isIncreasing, tailProb);
      break;
    default:
      std::cout << "Incorrect model for calcLoudBMD" << std::endl;
      break;
  }

  return bmd;
}

// bmds normal models
double continuousLoudBmr(contbmd BMDtype, double bmr, bool isIncreasing) {
  if (BMDtype == CONTINUOUS_BMD_REL_DEV && !isIncreasing) {
    return 1.0 - bmr;
  }
  return bmr;
}

double calcLoudBMD(
    normalLLModel &model, Eigen::MatrixXd theta, contbmd BMDtype, double bmr, bool isIncreasing,
    double tailProb
) {
  bmr = continuousLoudBmr(BMDtype, bmr, isIncreasing);
  double bmd = BMDS_MISSING;
  switch (BMDtype) {
    case CONTINUOUS_BMD_ABSOLUTE:
      bmd = model.bmd_absolute(theta, bmr, isIncreasing);
      break;
    case CONTINUOUS_BMD_REL_DEV:
      bmd = model.bmd_reldev(theta, bmr, isIncreasing);
      break;
    case CONTINUOUS_BMD_STD_DEV:
      bmd = model.bmd_stdev(theta, bmr, isIncreasing);
      break;
    case CONTINUOUS_BMD_POINT:
      bmd = model.bmd_point(theta, bmr, isIncreasing);
      break;
    case CONTINUOUS_BMD_EXTRA:
      bmd = model.bmd_extra(theta, bmr, isIncreasing);
      break;
    case CONTINUOUS_BMD_HYBRID_EXTRA:
      bmd = model.bmd_hybrid_extra(theta, bmr, isIncreasing, tailProb);
      break;
    default:
      std::cout << "Incorrect BMDtype for calcLoudBMD" << std::endl;
      break;
  }
  return bmd;
}

// bmds lognormal models
double calcLoudBMD(
    lognormalLLModel &model, Eigen::MatrixXd theta, contbmd BMDtype, double bmr, bool isIncreasing,
    double tailProb
) {
  bmr = continuousLoudBmr(BMDtype, bmr, isIncreasing);
  double bmd = BMDS_MISSING;

  switch (BMDtype) {
    case CONTINUOUS_BMD_ABSOLUTE:
      bmd = model.bmd_absolute(theta, bmr, isIncreasing);
      break;
    case CONTINUOUS_BMD_REL_DEV:
      bmd = model.bmd_reldev(theta, bmr, isIncreasing);
      break;
    case CONTINUOUS_BMD_STD_DEV:
      bmd = model.bmd_stdev(theta, bmr, isIncreasing);
      break;
    case CONTINUOUS_BMD_POINT:
      bmd = model.bmd_point(theta, bmr, isIncreasing);
      break;
    case CONTINUOUS_BMD_EXTRA:
      bmd = model.bmd_extra(theta, bmr, isIncreasing);
      break;
    case CONTINUOUS_BMD_HYBRID_EXTRA:
      bmd = model.bmd_hybrid_extra(theta, bmr, isIncreasing, tailProb);
      break;
    default:
      std::cout << "Incorrect BMDtype for calcLoudBMD" << std::endl;
      break;
  }
  return bmd;
}

// bmds dichotomous models
double calcLoudBMD(
    binomialBMD *model, Eigen::MatrixXd theta, int BMD_type, double bmr, Eigen::MatrixXd X
) {
  double bmd = BMDS_MISSING;

  switch (BMD_type) {
    case 1:  // extra
      bmd = model->compute_BMD_EXTRA_NC(theta, bmr);
      break;
    default:  // added
      bmd = model->compute_BMD_ADDED_NC(theta, bmr);
      break;
  }
  return bmd;
}

double pivotal_pvalue(
    Eigen::MatrixXd &R, const struct fitInput *loudIn, const Eigen::MatrixXd &mu
) {
  int model_typ = getLoudModelType(loudIn->model, loudIn->dist, loudIn->datatype);
  ptr2 model_fun = choose_nonlinearity2(model_typ);

  // R contains keep_samples returned after sampler warm-up/burn-in. Do not
  // discard burn-in a second time, or trim only the first of several combined
  // chains.
  const Eigen::MatrixXd &Ruse = R;
  int S = Ruse.rows();
  Eigen::VectorXd Qvals(S);

  int N = 0;
  if (loudIn->datatype == loud_datatype::l_individual) {
    N = loudIn->Y.rows() - 1;
  } else if (loudIn->datatype == loud_datatype::l_summary) {
    N = loudIn->Y.col(2).sum() - 1;
  } else if (loudIn->datatype == loud_datatype::l_nested) {
    N = loudIn->Y.rows() - 1;
  } else if (loudIn->datatype == loud_datatype::l_dichotomous) {
    N = loudIn->Y.rows() - 1;
  } else {
    std::cout << "Error in datatype in pivotal_pvalue" << std::endl;
  }

  int df_val = N;
  if (loudIn->df_override != BMDS_MISSING) {
    df_val = loudIn->df_override;
  }
  if (df_val <= 0) {
    return BMDS_MISSING;
  }

  // Eigen::VectorXd mu(S);

  for (int i = 0; i < S; ++i) {
    // mu = model_fun(Ruse.row(i), loudIn->doses);
    Qvals(i) = getQVals(loudIn->Y, Ruse.row(i), mu.row(i), loudIn->dist, loudIn->datatype);
  }

  int m = ceil(loudIn->qlev * S) - 1;  //-1 needed due to 0 indexing
  std::nth_element(Qvals.begin(), Qvals.begin() + m, Qvals.end());
  double t_m = Qvals[m];
  // chi-squared distribution is a special case of gamma distribution
  // use gamma distribution in gsl
  // double G = gsl_sf_gamma_inc_P(df_val / 2.0, t_m / 2.0);
  double G = gsl_cdf_chisq_P(t_m, df_val);
  double pval = 1 - max(0.0, (S * G - m) / (S - m));

  return pval;
}

Eigen::MatrixXd expandLoudPrior(std::vector<double> flatPrior, int priorCols) {
  int rows = flatPrior.size() / priorCols;
  Eigen::MatrixXd prior(rows, priorCols);

  prior = Eigen::Map<Eigen::MatrixXd>(flatPrior.data(), rows, priorCols);

  return prior;
}

static void validateLoudSamplingSettings(int samples, int burnin, int chains) {
  if (samples < 1000) {
    throw std::invalid_argument("LOUD requires at least 1000 iterations per chain.");
  }
  if (burnin < 100 || burnin > 20000) {
    throw std::invalid_argument("LOUD burnin must be between 100 and 20000.");
  }
  if (chains < 1 || chains > 4) {
    throw std::invalid_argument("LOUD requires between 1 and 4 chains.");
  }
  if (1LL * samples * chains > 100000) {
    throw std::invalid_argument("LOUD total samples across all chains cannot exceed 100000.");
  }
  if (5LL * burnin > samples) {
    throw std::invalid_argument("LOUD burnin cannot exceed 20% of samples per chain.");
  }
}

// entry point for Loud methods
void BMDS_ENTRY_API __stdcall pythonBMDSLoud(
    struct python_dichotomousMA_analysis *pyMA, struct python_dichotomousMA_result *pyRes
) {
  validateLoudSamplingSettings(pyMA->pyDA.samples, pyMA->pyDA.burnin, pyMA->pyDA.chains);
  Eigen::VectorXd D1 =
      Eigen::Map<Eigen::VectorXd>(pyMA->pyDA.doses.data(), pyMA->pyDA.doses.size());
  Eigen::VectorXd N =
      Eigen::Map<Eigen::VectorXd>(pyMA->pyDA.n_group.data(), pyMA->pyDA.n_group.size());
  Eigen::VectorXd Y1 = Eigen::Map<Eigen::VectorXd>(pyMA->pyDA.Y.data(), pyMA->pyDA.Y.size());

  Eigen::MatrixXd D(D1.size(), 1);
  D.col(0) = D1;
  Eigen::MatrixXd Y(Y1.size(), 2);
  Y.col(0) = Y1;
  Y.col(1) = N;

  // scale dose
  double max_dose = D.maxCoeff();
  D = (1 / max_dose) * D;

  // this is hardcoded since it is the only datatype allowed for dichotomous models
  loud_datatype datatype = loud_datatype::l_dichotomous;
  // set seed from time clock if default seed=0 is specified
  if (pyMA->seed == BMDS_MISSING) {
    pyMA->seed = time(NULL);
  }

  struct fitInput loudIn = createFitInput(
      D, Y, BMDS_MISSING, BMDS_MISSING, BMDS_MISSING, BMDS_MISSING, BMDS_MISSING, BMDS_MISSING,
      BMDS_MISSING, BMDS_MISSING, pyMA->pyDA.samples, pyMA->pyDA.burnin, pyMA->pyDA.BMR,
      BMDS_MISSING, datatype, pyMA->pyDA.BMD_type, true, pyMA->weightOption, BMDS_MISSING
  );

  // required for additional calcs
  int n = D.size();
  struct dichotomous_analysis anal;
  std::vector<double> tmp_Y(n);
  std::vector<double> tmp_doses(n);
  std::vector<double> tmp_n_group(n);
  anal.Y = tmp_Y.data();
  anal.doses = tmp_doses.data();
  anal.n_group = tmp_n_group.data();

  // ensure we are using scaled doses
  for (int i = 0; i < D.rows(); i++) {
    anal.doses[i] = D(i);
  }

  int samples = pyMA->pyDA.samples;
  int chains = pyMA->pyDA.chains;
  // total iterations (combined chains)
  int iter = samples * chains;  // pyMA->pyDA.samples;

  std::vector<bool> isValid(pyMA->models.size(), false);
  int numModels = pyMA->models.size();
  std::vector<Eigen::MatrixXd> expandedPriors(numModels);
  for (int i = 0; i < numModels; i++) {
    expandedPriors[i] = expandLoudPrior(pyMA->priors[i], pyMA->prior_cols[i]);
  }
  long base_seed = pyMA->seed;
  for (int i = 0; i < numModels; i++) {
    std::vector<fitResult> loudRes(pyMA->pyDA.chains);
    pyRes->models[i].loudRes = loudRes;
    for (int chain = 0; chain < chains; chain++) {
      struct fitResult loudOut;
      loudIn.priorr = expandedPriors[i];
      loudIn.model = pyMA->models[i];
      pyRes->models[i].bmdsRes.validResult = false;

      long model_chain_seed =
          stableLoudSeed(base_seed, static_cast<int>(pyMA->models[i]), BMDS_MISSING, chain);
      fit_Loud_dicho(&loudIn, &loudOut, model_chain_seed);

      pyRes->models[i].loudRes[chain] = loudOut;
      pyRes->models[i].nparms = loudOut.parms.cols();
      pyRes->models[i].model = pyMA->models[i];
      pyRes->models[i].dist_numE = 0;

      fitResult *combLoudRes = &pyRes->models[i].combinedLoudRes;
      if (chain == 0) {
        combLoudRes->R.resize(iter, loudOut.R.cols());
        combLoudRes->BMD.resize(iter);
        combLoudRes->parms.resize(iter, loudOut.parms.cols());
      }
      int current_row = chain * samples;
      combLoudRes->R.block(current_row, 0, samples, loudOut.R.cols()) = loudOut.R;
      combLoudRes->BMD.segment(current_row, samples) = loudOut.BMD;
      combLoudRes->parms.block(current_row, 0, samples, loudOut.parms.cols()) = loudOut.parms;
    }
  }

  for (int i = 0; i < numModels; i++) {
    // combine chains by model
    int nparms = pyRes->models[i].nparms;

    fitResult *combLoudRes = &pyRes->models[i].combinedLoudRes;

    markBmdRowsInvalidWhenParmsInvalid(combLoudRes);
    Eigen::Index invalid_count = countInvalidBmdParmRows(combLoudRes);
    if (invalid_count <= combLoudRes->BMD.size() / 2 &&
        hasEnoughAlignedBmdParmDraws(combLoudRes, samples, chains)) {
      pyRes->models[i].bmdsRes.validResult = true;
      isValid[i] = true;
    }

    // bridge sample, pivotal pvalue and loglike calcs for each model (combined chains)
    int ll_type = getLoudLLType(BMDS_MISSING, datatype);
    int model_typ = getLoudModelType(pyRes->models[i].model, BMDS_MISSING, datatype);
    Eigen::VectorXd parmVec = colwise_median(combLoudRes->R);
    LogLikeFunction logli = getLogLikeFunc(ll_type);
    ptr2 model_fun = choose_nonlinearity2(model_typ);

    combLoudRes->ll = logli(parmVec, loudIn.doses, loudIn.Y, model_fun);

    Eigen::MatrixXd &priorr = expandedPriors[i];
    loudIn.model = pyMA->models[i];
    loudIn.priorr = priorr;
    loudIn.iter = iter;
    // isNegative is repeated also
    std::vector<bool> isNegative(priorr.rows());
    for (int i = 0; i < isNegative.size(); i++) {
      isNegative[i] = false;
    }

    int S = combLoudRes->R.rows();
    int N = loudIn.Y.rows();
    Eigen::MatrixXd mu(S, N);
    for (int i = 0; i < S; i++) {
      mu.row(i) = model_fun(combLoudRes->R.row(i), loudIn.doses);
    }

    // loudIn already has priorr, so no need to pass separately
    bridge_sample(combLoudRes->R, mu, &loudIn, combLoudRes, priorr, isNegative, base_seed);
    // Use the conventional Pearson goodness-of-fit residual degrees of
    // freedom, K - p. Use the transformed model parameter count rather than
    // R.cols(), because the LOUD latent parameterization can contain redundant
    // columns (for example, three simplex values representing two logistic
    // parameters).
    loudIn.df_override = loudIn.Y.rows() - nparms;
    combLoudRes->pval = pivotal_pvalue(combLoudRes->R, &loudIn, mu);
    loudIn.df_override = BMDS_MISSING;

    // GOF calcs
    anal.model = pyMA->models[i];
    anal.parms = nparms;
    anal.prior = pyMA->priors[i].data();

    struct dichotomous_model_result res;
    std::vector<double> tmp_parms(nparms);
    std::vector<double> tmp_cov(nparms * nparms);
    std::vector<double> tmp_bmd_dist(1);
    res.nparms = nparms;
    res.parms = tmp_parms.data();
    res.cov = tmp_cov.data();
    res.bmd_dist = tmp_bmd_dist.data();

    convertFromPythonDichoAnalysis(&anal, &pyMA->pyDA);

    // LOUD parameter estimates currently correspond to the scaled dose domain.
    // convertFromPythonDichoAnalysis restores the original doses, so reset them
    // before calculating model-specific goodness of fit.
    for (int j = 0; j < D.rows(); j++) {
      anal.doses[j] = D(j);
    }

    // set res.parms to col means for individual model parms
    // TODO check to make sure we should use mean instead of median
    Eigen::VectorXd retParms = colwise_valid_row_median(combLoudRes->parms);

    // need to rescale for BMDS form
    scale_dichoParms(pyMA->models[i], retParms);

    std::vector<double> retParms2(retParms.data(), retParms.data() + retParms.size());

    pyRes->models[i].parms = retParms2;

    // model and parms must be added
    anal.model = pyMA->models[i];
    anal.parms = pyMA->actual_parms[i];

    // need to resize parms and cov vectors to match res.parms
    pyRes->models[i].cov.assign(res.nparms * res.nparms, BMDS_MISSING);

    convertFromPythonDichoRes(&res, &pyRes->models[i]);
    res.max = combLoudRes->ll;

    bool isLoud = true;
    additional_dicho_calcs(
        &anal, &res, &pyRes->models[i].gof, &pyRes->models[i].bmdsRes, &pyRes->models[i].aod,
        &pyMA->pyDA.countAllParmsOnBoundary, &isLoud
    );

    // add back to python result struct
    convertToPythonDichoRes(&res, &pyRes->models[i]);
  }

  std::vector<double> posterior_probs(pyMA->nmodels);
  std::vector<double> posterior_probs_waic;
  std::vector<double> posterior_probs_int_factor;
  posterior_probs_waic.reserve(pyMA->nmodels);
  posterior_probs_int_factor.reserve(pyMA->nmodels);
  for (int i = 0; i < pyMA->nmodels; i++) {
    posterior_probs_waic.push_back(pyRes->models[i].combinedLoudRes.waic);
    posterior_probs_int_factor.push_back(pyRes->models[i].combinedLoudRes.int_factor);
  }

  calcLoudPosteriors(
      posterior_probs_waic, posterior_probs_int_factor, posterior_probs, pyMA->weightOption,
      isValid, pyMA->modelPriors
  );

  // unscale bmd and parms
  for (int i = 0; i < pyMA->nmodels; i++) {
    fitResult *fitRes = &pyRes->models[i].combinedLoudRes;
    rescaleBmdDraws(&fitRes->BMD, max_dose);
    Eigen::MatrixXd parms = fitRes->parms.transpose();
    // rescale fitResult parms
    for (int j = 0; j < parms.cols(); j++) {
      Eigen::MatrixXd parmCol = parms.col(j);
      rescale(&parmCol, (dich_model)pyRes->models[i].model, max_dose);
      parms.col(j) = parmCol;
    }
    pyRes->models[i].combinedLoudRes.parms = parms.transpose();
  }

  //  calc individual model bmdl, bmd, bmdu
  for (int i = 0; i < pyMA->nmodels; i++) {
    std::vector<double> bmd_dist;
    bmd_dist.resize(pyRes->models[i].combinedLoudRes.BMD.size());
    Eigen::Map<Eigen::VectorXd>(&bmd_dist[0], bmd_dist.size()) =
        pyRes->models[i].combinedLoudRes.BMD;
    std::vector<double> sorted_bmd(bmd_dist);
    filterFiniteAndSort(&sorted_bmd);
    double bmdl = findQuantileVals(sorted_bmd, pyMA->pyDA.alpha);
    double bmdu = findQuantileVals(sorted_bmd, 1.0 - pyMA->pyDA.alpha);
    double bmd = findMedianVal(sorted_bmd);
    pyRes->bmdsRes.BMD[i] = bmd;
    pyRes->bmdsRes.BMDL[i] = bmdl;
    pyRes->bmdsRes.BMDU[i] = bmdu;
    pyRes->models[i].bmdsRes.BMD = bmd;
    pyRes->models[i].bmd = bmd;
    pyRes->models[i].bmdsRes.BMDL = bmdl;
    pyRes->models[i].bmdsRes.BMDU = bmdu;
  }
  // Eigen::MatrixXd lbmd(iter*chains, pyMA->nmodels);
  Eigen::MatrixXd lbmd(iter, pyMA->nmodels);
  for (int i = 0; i < pyMA->nmodels; i++) {
    lbmd.col(i) = pyRes->models[i].combinedLoudRes.BMD;
  }
  // sample from lbmd using posterior_probs
  // seed the generator
  // std::random_device rd;
  // define a random number generator
  // std::mt19937 gen(rd());
  std::mt19937 gen(stableLoudSeed(base_seed, BMDS_MISSING, BMDS_MISSING, 0));
  // define weight distribution
  std::discrete_distribution<> d(posterior_probs.begin(), posterior_probs.end());
  // std::vector<double> bmds_c(iter*chains);
  std::vector<double> bmds_c(iter);
  // for (int i = 0; i < iter*chains; i++) {
  for (int i = 0; i < iter; i++) {
    int result = d(gen);
    bmds_c[i] = lbmd(i, result);
  }

  // save an unaltered copy for return
  std::vector<double> bmd_ma_ret(bmds_c);

  // Calc MA bmdl, bmd, bmdu
  filterFiniteAndSort(&bmds_c);

  // find bmdl, bmdu
  double bmdl = findQuantileVals(bmds_c, pyMA->pyDA.alpha);
  double bmdu = findQuantileVals(bmds_c, 1.0 - pyMA->pyDA.alpha);

  double bmd = findMedianVal(bmds_c);

  pyRes->bmdsRes.BMD_MA = bmd;
  pyRes->bmdsRes.BMDL_MA = bmdl;
  pyRes->bmdsRes.BMDU_MA = bmdu;
  pyRes->bmd_dist = bmd_ma_ret;
  pyRes->post_probs = posterior_probs;

  clean_dicho_MA_results(pyRes);
}

void calcLoudWeights(
    std::vector<double> &weights, const std::vector<bool> &isValid,
    const std::vector<double> &modelPriors
) {
  if (!modelPriors.empty() && modelPriors.size() != weights.size()) {
    throw std::invalid_argument("LOUD model priors must match the number of models.");
  }
  std::vector<bool> usable(weights.size(), false);
  double max_weight = -DBL_MAX;

  for (int i = 0; i < weights.size(); i++) {
    usable[i] = isValid[i] && std::isfinite(weights[i]) && weights[i] != BMDS_MISSING;
    if (!modelPriors.empty()) {
      const double prior = modelPriors[i];
      if (!std::isfinite(prior) || prior < 0.0) {
        throw std::invalid_argument("LOUD model priors must be finite and nonnegative.");
      }
      usable[i] = usable[i] && prior > 0.0;
      if (usable[i]) {
        // Apply the prior before normalizing the log-scale scores.
        weights[i] += std::log(prior);
      }
    }
    if (usable[i] && weights[i] > max_weight) {
      max_weight = weights[i];
    }
  }

  double tmpExpSum = 0;
  for (int i = 0; i < weights.size(); i++) {
    if (usable[i]) {
      weights[i] = exp(weights[i] - max_weight);
    } else {
      weights[i] = 0.0;
    }
    tmpExpSum += weights[i];
  }
  if (tmpExpSum <= 0.0 || !std::isfinite(tmpExpSum)) {
    for (int i = 0; i < weights.size(); i++) {
      weights[i] = BMDS_MISSING;
    }
    return;
  }
  for (int i = 0; i < weights.size(); i++) {
    weights[i] = weights[i] / tmpExpSum;
  }
}

void calcLoudPosteriors(
    std::vector<double> &waic, std::vector<double> &int_factor,
    std::vector<double> &posterior_probs, int weightOption, const std::vector<bool> &isValid,
    const std::vector<double> &modelPriors
) {
  // waic calcs
  if (weightOption != 2) {
    calcLoudWeights(waic, isValid, modelPriors);
  }

  // int_factor calcs
  if (weightOption != 1) {
    calcLoudWeights(int_factor, isValid, modelPriors);
  }

  switch (weightOption) {
    case 1: {
      posterior_probs = waic;
      break;
    }
    case 2: {
      posterior_probs = int_factor;
      break;
    }
    case 3: {
      int nmodels = waic.size();
      double tmpSum = 0;
      for (int i = 0; i < nmodels; i++) {
        double waic_weight = std::isfinite(waic[i]) && waic[i] != BMDS_MISSING ? waic[i] : 0.0;
        double int_factor_weight =
            std::isfinite(int_factor[i]) && int_factor[i] != BMDS_MISSING ? int_factor[i] : 0.0;
        posterior_probs[i] = 0.5 * (waic_weight + int_factor_weight);
        tmpSum += posterior_probs[i];
      }
      if (tmpSum <= 0.0 || !std::isfinite(tmpSum)) {
        for (int i = 0; i < nmodels; i++) {
          posterior_probs[i] = BMDS_MISSING;
        }
        break;
      }
      for (int i = 0; i < nmodels; i++) {
        posterior_probs[i] /= tmpSum;
      }
      break;
    }
    default: {
      throw std::invalid_argument("Invalid LOUD model weighting option.");
    }
  }

  const double total = std::accumulate(posterior_probs.begin(), posterior_probs.end(), 0.0);
  const bool normalized = std::abs(total - 1.0) <= 1e-10;
  const bool validWeights =
      std::all_of(posterior_probs.begin(), posterior_probs.end(), [](double weight) {
        return std::isfinite(weight) && weight >= 0.0 && weight <= 1.0;
      });
  if (!normalized || !validWeights) {
    const char *method = weightOption == 2 ? "Bridge" : "model";
    throw std::runtime_error(
        std::string("LOUD model averaging could not compute valid normalized ") + method +
        " weights."
    );
  }
}

// entry point for continuous Loud methods
namespace {
struct LoudDoseStats {
  int count;
  double mean;
  double variance;
  double logMean;
  double logVariance;
};

using LoudDoseGroups = std::map<double, std::vector<double>>;

LoudDoseGroups groupLoudObservations(const python_continuous_analysis &analysis) {
  if (analysis.n <= 0 || analysis.doses.size() != analysis.n || analysis.Y.size() != analysis.n) {
    throw std::invalid_argument("Invalid continuous individual LOUD data dimensions");
  }

  LoudDoseGroups groups;
  for (int i = 0; i < analysis.n; ++i) {
    if (!std::isfinite(analysis.doses[i]) || !std::isfinite(analysis.Y[i])) {
      throw std::invalid_argument("Continuous individual LOUD doses and responses must be finite");
    }
    groups[analysis.doses[i]].push_back(analysis.Y[i]);
  }
  if (groups.size() < 3) {
    throw std::invalid_argument("Continuous individual LOUD requires at least three dose groups");
  }

  for (auto &[dose, responses] : groups) {
    if (responses.size() < 2) {
      throw std::invalid_argument(
          "Continuous individual LOUD requires at least two responses per dose"
      );
    }
    // Keep the order of sums and likelihood terms the same for every row permutation.
    std::sort(responses.begin(), responses.end());
  }
  return groups;
}

LoudDoseStats loudDoseStats(const std::vector<double> &responses) {
  int count = static_cast<int>(responses.size());
  double mean = std::accumulate(responses.begin(), responses.end(), 0.0) / count;
  double logSum = 0.0;
  for (double response : responses) {
    logSum += std::log(response);
  }
  double logMean = logSum / count;

  double sumSquares = 0.0;
  double logSumSquares = 0.0;
  for (double response : responses) {
    sumSquares += std::pow(response - mean, 2);
    logSumSquares += std::pow(std::log(response) - logMean, 2);
  }
  return {count, mean, sumSquares / (count - 1), logMean, logSumSquares / (count - 1)};
}

LoudDoseStats loudDoseStats(const python_continuous_analysis &analysis, int i) {
  double mean = analysis.Y[i];
  double variance = std::pow(analysis.sd[i], 2);
  return {
      static_cast<int>(analysis.n_group[i]), mean, variance, std::log(mean),
      std::log(1 + variance / std::pow(mean, 2))
  };
}

double pooledLoudVariance(const LoudDoseStats &low, const LoudDoseStats &high, bool logScale) {
  double lowVariance = logScale ? low.logVariance : low.variance;
  double highVariance = logScale ? high.logVariance : high.variance;
  return ((low.count - 1) * lowVariance + (high.count - 1) * highVariance) /
         (low.count + high.count - 2);
}
}  // namespace

void BMDS_ENTRY_API __stdcall pythonBMDSLoud(
    struct python_continuousMA_analysis *pyMA, struct python_continuousMA_result *pyRes
) {
  validateLoudSamplingSettings(pyMA->pyCA.samples, pyMA->pyCA.burnin, pyMA->pyCA.chains);
  // validate models and dist types
  if (pyMA->models.size() != pyMA->loud_dist_type.size()) {
    std::cout
        << "Error in Loud analysis.  Number of models does not equal number of distribution types"
        << std::endl;
    return;
  }

  // set seed from time clock if default seed=0 is specified
  if (pyMA->seed == BMDS_MISSING) {
    pyMA->seed = time(NULL);
  }

  const auto &analysis = pyMA->pyCA;
  bool individual = pyMA->datatype == loud_datatype::l_individual;
  if (!individual && pyMA->datatype != loud_datatype::l_summary) {
    throw std::invalid_argument("Unsupported continuous LOUD data type");
  }
  if (analysis.n <= 0 || analysis.doses.size() != analysis.n || analysis.Y.size() != analysis.n ||
      (!individual && (analysis.n < 3 || analysis.n_group.size() != analysis.n ||
                       analysis.sd.size() != analysis.n))) {
    throw std::invalid_argument("Invalid continuous LOUD data dimensions");
  }

  Eigen::VectorXd doses = Eigen::Map<const Eigen::VectorXd>(analysis.doses.data(), analysis.n);
  Eigen::VectorXd responses = Eigen::Map<const Eigen::VectorXd>(analysis.Y.data(), analysis.n);
  double max_dose = doses.maxCoeff();
  if (!doses.allFinite() || max_dose <= 0.0) {
    throw std::invalid_argument("Continuous LOUD requires finite doses and a positive maximum dose"
    );
  }

  LoudDoseStats low, high;
  if (individual) {
    LoudDoseGroups groups = groupLoudObservations(analysis);
    low = loudDoseStats(groups.begin()->second);
    high = loudDoseStats(groups.rbegin()->second);
    int row = 0;
    for (const auto &[dose, groupResponses] : groups) {
      for (double response : groupResponses) {
        doses[row] = dose;
        responses[row] = response;
        ++row;
      }
    }
  } else {
    low = loudDoseStats(analysis, 0);
    high = loudDoseStats(analysis, analysis.n - 1);
  }
  doses *= 1 / max_dose;

  if (analysis.detectAdvDir) {
    determineAdvDir(&pyMA->pyCA);
  }

  // The endpoint groups inform the priors. The remaining rows inform the likelihood.
  int postStart = individual ? low.count : 1;
  int postSize = analysis.n - postStart - (individual ? high.count : 1);
  Eigen::MatrixXd doses_post = doses.segment(postStart, postSize);
  Eigen::MatrixXd Y_post(postSize, individual ? 1 : 3);
  Y_post.col(0) = responses.segment(postStart, postSize);
  if (!individual) {
    Y_post.col(1) = Eigen::Map<const Eigen::VectorXd>(analysis.sd.data() + postStart, postSize);
    Y_post.col(2) =
        Eigen::Map<const Eigen::VectorXd>(analysis.n_group.data() + postStart, postSize);
  }

  // fits
  double bmr = pyMA->pyCA.BMR;
  int samples = pyMA->pyCA.samples;
  int burnin = pyMA->pyCA.burnin;

  struct fitInput cvInput = createFitInput(
      doses_post, Y_post, low.mean, high.mean, low.count, high.count, low.variance, high.variance,
      low.count + high.count, pooledLoudVariance(low, high, false), samples, burnin, bmr,
      distribution::normal, pyMA->datatype, pyMA->pyCA.BMD_type, pyMA->pyCA.isIncreasing,
      pyMA->weightOption, pyMA->pyCA.tail_prob
  );

  struct fitInput ncvInput = createFitInput(
      doses_post, Y_post, low.mean, high.mean, low.count, high.count, low.variance, high.variance,
      BMDS_MISSING, BMDS_MISSING, samples, burnin, bmr, distribution::normal_ncv, pyMA->datatype,
      pyMA->pyCA.BMD_type, pyMA->pyCA.isIncreasing, pyMA->weightOption, pyMA->pyCA.tail_prob
  );

  struct fitInput logcvInput = createFitInput(
      doses_post, Y_post, low.logMean, high.logMean, low.count, high.count, low.variance,
      high.variance, low.count + high.count, pooledLoudVariance(low, high, true), samples, burnin,
      bmr, distribution::log_normal, pyMA->datatype, pyMA->pyCA.BMD_type, pyMA->pyCA.isIncreasing,
      pyMA->weightOption, pyMA->pyCA.tail_prob
  );

  // add logic here if all model results are not needed
  struct fitResult cvPowerOut;
  struct fitResult ncvPowerOut;
  struct fitResult cvExp3Out;
  struct fitResult ncvExp3Out;
  struct fitResult logcvExp3Out;
  struct fitResult cvExp5Out;
  struct fitResult ncvExp5Out;
  struct fitResult logcvExp5Out;
  struct fitResult cvHillOut;
  struct fitResult ncvHillOut;
  struct fitResult cvEfsaHillOut;
  struct fitResult ncvEfsaHillOut;
  struct fitResult logcvEfsaHillOut;
  struct fitResult cvEfsaInvExpOut;
  struct fitResult ncvEfsaInvExpOut;
  struct fitResult logcvEfsaInvExpOut;
  struct fitResult cvEfsaLogOut;
  struct fitResult ncvEfsaLogOut;
  struct fitResult logcvEfsaLogOut;
  struct fitResult cvEfsaGammaOut;
  struct fitResult ncvEfsaGammaOut;
  struct fitResult logcvEfsaGammaOut;
  struct fitResult cvEfsaLmsOut;
  struct fitResult ncvEfsaLmsOut;
  struct fitResult logcvEfsaLmsOut;

  // required for additional calcs
  continuous_analysis CA;
  std::vector<double> CA_Y(analysis.n);
  std::vector<double> CA_doses(analysis.n);
  std::vector<double> CA_n_group(analysis.n);
  std::vector<double> CA_sd(analysis.n);
  CA.Y = CA_Y.data();
  CA.doses = CA_doses.data();
  CA.n_group = CA_n_group.data();
  CA.sd = CA_sd.data();

  convertFromPythonContAnalysis(&CA, &pyMA->pyCA);

  for (int i = 0; i < analysis.n; ++i) {
    CA.doses[i] = doses[i];
    CA.Y[i] = responses[i];
  }

  int model_typ;
  fitInput loudIn;
  fitResult loudOut;
  int chains = pyMA->pyCA.chains;
  // total iterations (combined chains)
  int iter = samples * chains;

  std::vector<bool> isValid(pyMA->models.size(), false);
  int numModels = pyMA->models.size();
  std::vector<Eigen::MatrixXd> expandedPriors(numModels);
  for (int i = 0; i < numModels; i++) {
    expandedPriors[i] = expandLoudPrior(pyMA->priors[i], pyMA->prior_cols[i]);
  }
  long base_seed = pyMA->seed;
  for (int i = 0; i < numModels; i++) {
    std::vector<fitResult> loudRes(pyMA->pyCA.chains);
    pyRes->models[i].loudRes = loudRes;

    for (int chain = 0; chain < chains; chain++) {
      pyRes->models[i].bmdsRes.validResult = false;
      pyRes->models[i].model = pyMA->models[i];
      pyRes->models[i].dist = pyMA->loud_dist_type[i];
      switch (pyMA->loud_dist_type[i]) {
        case distribution::normal:
          loudIn = cvInput;
          break;
        case distribution::normal_ncv:
          loudIn = ncvInput;
          break;
        case distribution::log_normal:
          loudIn = logcvInput;
          break;
        default:
          std::cout << "error in dist type for priorr" << std::endl;
          return;
          break;
      }
      loudIn.priorr = expandedPriors[i];
      loudIn.model = pyMA->models[i];
      CA.model = static_cast<cont_model>(pyMA->models[i]);

      switch (pyMA->models[i]) {
        case cont_model::power:
          if (pyMA->loud_dist_type[i] == distribution::normal) {
            // pyRes->models[i].nparms = 4;
            loudOut = cvPowerOut;
          } else if (pyMA->loud_dist_type[i] == distribution::normal_ncv) {
            // pyRes->models[i].nparms = 5;
            loudOut = ncvPowerOut;
          }
          break;
        case cont_model::exp_3:
          if (pyMA->loud_dist_type[i] == distribution::normal) {
            // pyRes->models[i].nparms = 4;
            loudOut = cvExp3Out;
          } else if (pyMA->loud_dist_type[i] == distribution::normal_ncv) {
            // pyRes->models[i].nparms = 5;
            loudOut = ncvExp3Out;
          } else {
            // pyRes->models[i].nparms = 4;
            loudOut = logcvExp3Out;
          }
          break;
        case cont_model::exp_5:
          if (pyMA->loud_dist_type[i] == distribution::normal) {
            // pyRes->models[i].nparms = 5;
            loudOut = cvExp5Out;
          } else if (pyMA->loud_dist_type[i] == distribution::normal_ncv) {
            // pyRes->models[i].nparms = 6;
            loudOut = ncvExp5Out;
          } else {
            // pyRes->models[i].nparms = 5;
            loudOut = logcvExp5Out;
          }
          break;
        case cont_model::hill:
          if (pyMA->loud_dist_type[i] == distribution::normal) {
            // pyRes->models[i].nparms = 5;
            loudOut = cvHillOut;
          } else if (pyMA->loud_dist_type[i] == distribution::normal_ncv) {
            // pyRes->models[i].nparms = 6;
            loudOut = ncvHillOut;
          }
          break;
        case cont_model::l_hill_efsa:
          if (pyMA->loud_dist_type[i] == distribution::normal) {
            // pyRes->models[i].nparms = 5;
            loudOut = cvEfsaHillOut;
          } else if (pyMA->loud_dist_type[i] == distribution::normal_ncv) {
            // pyRes->models[i].nparms = 6;
            loudOut = ncvEfsaHillOut;
          } else {
            // pyRes->models[i].nparms = 5;
            loudOut = logcvEfsaHillOut;
          }
          break;
        case cont_model::l_invexp_efsa:
          if (pyMA->loud_dist_type[i] == distribution::normal) {
            // pyRes->models[i].nparms = 5;
            loudOut = cvEfsaInvExpOut;
          } else if (pyMA->loud_dist_type[i] == distribution::normal_ncv) {
            // pyRes->models[i].nparms = 6;
            loudOut = ncvEfsaInvExpOut;
          } else {
            // pyRes->models[i].nparms = 5;
            loudOut = logcvEfsaInvExpOut;
          }
          break;
        case cont_model::l_lognormal_efsa:
          if (pyMA->loud_dist_type[i] == distribution::normal) {
            // pyRes->models[i].nparms = 5;
            loudOut = cvEfsaLogOut;
          } else if (pyMA->loud_dist_type[i] == distribution::normal_ncv) {
            // pyRes->models[i].nparms = 6;
            loudOut = ncvEfsaLogOut;
          } else {
            // pyRes->models[i].nparms = 5;
            loudOut = logcvEfsaLogOut;
          }
          break;
        case cont_model::l_gamma_efsa:
          if (pyMA->loud_dist_type[i] == distribution::normal) {
            // pyRes->models[i].nparms = 5;
            loudOut = cvEfsaGammaOut;
          } else if (pyMA->loud_dist_type[i] == distribution::normal_ncv) {
            // pyRes->models[i].nparms = 6;
            loudOut = ncvEfsaGammaOut;
          } else {
            // pyRes->models[i].nparms = 5;
            loudOut = logcvEfsaGammaOut;
          }
          break;
        case cont_model::l_lms_efsa:
          if (pyMA->loud_dist_type[i] == distribution::normal) {
            // pyRes->models[i].nparms = 5;
            loudOut = cvEfsaLmsOut;
          } else if (pyMA->loud_dist_type[i] == distribution::normal_ncv) {
            // pyRes->models[i].nparms = 6;
            loudOut = ncvEfsaLmsOut;
          } else {
            // pyRes->models[i].nparms = 5;
            loudOut = logcvEfsaLmsOut;
          }
          break;
        default:
          break;
      }
      long model_chain_seed = stableContinuousLoudSeed(
          base_seed, static_cast<int>(pyMA->models[i]), static_cast<int>(pyMA->loud_dist_type[i]),
          chain
      );
      fit_Loud(&loudIn, &loudOut, model_chain_seed);
      pyRes->models[i].loudRes[chain] = loudOut;
      pyRes->models[i].nparms = loudOut.parms.cols();
      pyRes->models[i].model = pyMA->models[i];
      pyRes->models[i].dist_numE = 0;

      fitResult *combLoudRes = &pyRes->models[i].combinedLoudRes;
      if (chain == 0) {
        combLoudRes->R.resize(iter, loudOut.R.cols());
        combLoudRes->BMD.resize(iter);
        combLoudRes->parms.resize(iter, loudOut.parms.cols());
      }
      int current_row = chain * samples;
      combLoudRes->R.block(current_row, 0, samples, loudOut.R.cols()) = loudOut.R;
      combLoudRes->BMD.segment(current_row, samples) = loudOut.BMD;
      combLoudRes->parms.block(current_row, 0, samples, loudOut.parms.cols()) = loudOut.parms;
    }
  }

  // combine chains by model
  for (int i = 0; i < numModels; i++) {
    // Restore the model-specific input configuration. The sampling loop above
    // leaves loudIn configured for the last model, which can otherwise cause
    // every model's WAIC, bridge factor, and pivotal p-value to use the last
    // model's distribution.
    switch (pyMA->loud_dist_type[i]) {
      case distribution::normal:
        loudIn = cvInput;
        break;
      case distribution::normal_ncv:
        loudIn = ncvInput;
        break;
      case distribution::log_normal:
        loudIn = logcvInput;
        break;
      default:
        std::cout << "Unsupported LOUD distribution during model post-processing" << std::endl;
        return;
    }
    loudIn.model = pyMA->models[i];
    loudIn.iter = iter;
    CA.model = static_cast<cont_model>(pyMA->models[i]);

    int nparms = pyRes->models[i].nparms;
    fitResult *combLoudRes = &pyRes->models[i].combinedLoudRes;

    markBmdRowsInvalidWhenParmsInvalid(combLoudRes);
    Eigen::Index invalid_count = countInvalidBmdParmRows(combLoudRes);
    if (invalid_count <= combLoudRes->BMD.size() / 2 &&
        hasEnoughAlignedBmdParmDraws(combLoudRes, samples, chains)) {
      pyRes->models[i].bmdsRes.validResult = true;
      isValid[i] = true;
    }

    // bridge sample, pivotal pvalue and loglike calcs for each model (combined chains)
    int ll_type = getLoudLLType(pyMA->loud_dist_type[i], pyMA->datatype);
    int model_typ =
        getLoudModelType(pyRes->models[i].model, pyMA->loud_dist_type[i], pyMA->datatype);
    if (model_typ == BMDS_MISSING) {
      std::cout << "Unsupported LOUD model/distribution combination during post-processing"
                << std::endl;
      return;
    }
    Eigen::VectorXd parmVec = colwise_median(combLoudRes->R);
    LogLikeFunction logli = getLogLikeFunc(ll_type);
    ptr2 model_fun = choose_nonlinearity2(model_typ);

    combLoudRes->ll = logli(parmVec, loudIn.doses, loudIn.Y, model_fun);

    Eigen::MatrixXd &priorr = expandedPriors[i];
    loudIn.priorr = priorr;
    // isNegative is repeated also
    std::vector<bool> isNegative(priorr.rows());
    for (int i = 0; i < isNegative.size(); i++) {
      isNegative[i] = false;
    }

    int S = combLoudRes->R.rows();
    int N = loudIn.Y.rows();
    Eigen::MatrixXd mu(S, N);
    for (int i = 0; i < S; i++) {
      mu.row(i) = model_fun(combLoudRes->R.row(i), loudIn.doses);
    }

    // loudIn already has priorr, so no need to pass separately
    bridge_sample(combLoudRes->R, mu, &loudIn, combLoudRes, priorr, isNegative, base_seed);
    combLoudRes->pval = pivotal_pvalue(combLoudRes->R, &loudIn, mu);

    // convert python_continuous_analysis to continuous_analysis

    CA.prior = pyMA->priors[i].data();
    CA.parms = pyRes->models[i].nparms;
    CA.disttype = pyMA->loud_dist_type[i];

    continuous_model_result res;
    std::vector<double> temp_parms(CA.parms, BMDS_MISSING);
    std::vector<double> temp_cov(CA.parms * CA.parms, BMDS_MISSING);
    std::vector<double> temp_bmd_dist(1, BMDS_MISSING);
    res.parms = temp_parms.data();
    res.cov = temp_cov.data();
    res.bmd_dist = temp_bmd_dist.data();
    pyRes->models[i].dist_numE = 0;
    convertFromPythonContRes(&res, &pyRes->models[i]);
    res.max = pyRes->models[i].combinedLoudRes.ll;

    // Need R vector from fit_Loud for EFSA models
    // Need colwise median of parms Matrix for BMDS models
    Eigen::VectorXd retParms;

    // logic here to handle log(alpha) return values
    switch (pyMA->models[i]) {
      case cont_model::power:
      case cont_model::exp_3:
      case cont_model::hill:
        retParms = colwise_valid_row_median(pyRes->models[i].combinedLoudRes.parms);
        if (pyMA->loud_dist_type[i] != distribution::log_normal) {
          // BMDS CV and NCV models return exp(ln(alpha))
          // BMDS expects ln(alpha)
          retParms(retParms.size() - 1) = log(retParms(retParms.size() - 1));
        }
        break;
      case cont_model::exp_5:
        retParms = colwise_valid_row_median(pyRes->models[i].combinedLoudRes.parms);
        if (pyMA->loud_dist_type[i] != distribution::log_normal) {
          // BMDS CV and NCV models return exp(ln(alpha))
          // BMDS expects ln(alpha)
          retParms(retParms.size() - 1) = log(retParms(retParms.size() - 1));
        }
        // BMDS expects log(c)
        retParms(2) = log(retParms(2));
        break;
      case cont_model::l_hill_efsa:
      case cont_model::l_invexp_efsa:
      case cont_model::l_lognormal_efsa:
      case cont_model::l_gamma_efsa:
      case cont_model::l_lms_efsa:
        retParms = colwise_valid_row_median(pyRes->models[i].combinedLoudRes.R);
        //    if (loudIn.dist == distribution::log_normal) {
        //      // EFSA lognormal models models return ln(alpha)
        //      // EFSA expects alpha
        //      retParms(retParms.size() - 1) = exp(retParms(retParms.size() - 1));
        //    }
        break;
    }

    std::vector<double> retParms2(retParms.data(), retParms.data() + retParms.size());
    std::copy(retParms2.begin(), retParms2.end(), res.parms);

    bool isLoud = true;
    additional_cont_calcs(
        &CA, &res, &pyRes->models[i].gof, &pyRes->models[i].bmdsRes, &pyRes->models[i].aod,
        &pyMA->pyCA.countAllParmsOnBoundary, &isLoud
    );

    for (int j = 0; j < res.nparms; j++) {
      pyRes->models[i].bmdsRes.stdErr.push_back(BMDS_MISSING);
      pyRes->models[i].bmdsRes.lowerConf.push_back(BMDS_MISSING);
      pyRes->models[i].bmdsRes.upperConf.push_back(BMDS_MISSING);
    }

    //    Eigen::VectorXd retParms = colwise_median(pyRes->models[i].loudRes.parms);
    //    std::vector<double> retParms2(retParms.data(), retParms.data() + retParms.size());
    //    std::copy(retParms2.begin(), retParms2.end(), res.parms);

    // add back to python result struct
    convertToPythonContRes(&res, &pyRes->models[i]);

    // calcParmCIs_cont(&res, &pyRes->models[i].bmdsRes);
  }  /// end of original loop b4 chains addition

  std::vector<double> posterior_probs(pyMA->nmodels);
  std::vector<double> posterior_probs_waic;
  std::vector<double> posterior_probs_int_factor;
  posterior_probs_waic.reserve(pyMA->nmodels);
  posterior_probs_int_factor.reserve(pyMA->nmodels);
  for (int i = 0; i < pyMA->nmodels; i++) {
    posterior_probs_waic.push_back(pyRes->models[i].combinedLoudRes.waic);
    posterior_probs_int_factor.push_back(pyRes->models[i].combinedLoudRes.int_factor);
  }
  calcLoudPosteriors(
      posterior_probs_waic, posterior_probs_int_factor, posterior_probs, pyMA->weightOption,
      isValid, pyMA->modelPriors
  );

  // unscale bmd and parms, etc
  for (int i = 0; i < pyMA->nmodels; i++) {
    fitResult *fitRes = &pyRes->models[i].combinedLoudRes;
    rescaleBmdDraws(&fitRes->BMD, max_dose);
    for (int j = 0; j < pyRes->models[i].gof.dose.size(); j++) {
      pyRes->models[i].gof.dose[j] *= max_dose;
    }
    Eigen::MatrixXd parms = fitRes->parms.transpose();
    for (int j = 0; j < parms.cols(); j++) {
      Eigen::MatrixXd parmCol = parms.col(j);
      // degree is hardcoded as -9999, since there is no poly LOUD model
      parms.col(j) = rescale_parms(
          parmCol, (cont_model)pyRes->models[i].model, max_dose, 1.0, false, BMDS_MISSING
      );
    }
    pyRes->models[i].combinedLoudRes.parms = parms.transpose();
  }

  // calc individual model bmdl, bmd, bmdu
  for (int i = 0; i < pyMA->nmodels; i++) {
    std::vector<double> bmd_dist;
    bmd_dist.resize(pyRes->models[i].combinedLoudRes.BMD.size());
    Eigen::Map<Eigen::VectorXd>(&bmd_dist[0], bmd_dist.size()) =
        pyRes->models[i].combinedLoudRes.BMD;
    std::vector<double> sorted_bmd(bmd_dist);
    filterFiniteAndSort(&sorted_bmd);
    double bmdl = findQuantileVals(sorted_bmd, pyMA->pyCA.alpha);
    double bmdu = findQuantileVals(sorted_bmd, 1.0 - pyMA->pyCA.alpha);
    double bmd = findMedianVal(sorted_bmd);
    pyRes->bmdsRes.BMD[i] = bmd;
    pyRes->bmdsRes.BMDL[i] = bmdl;
    pyRes->bmdsRes.BMDU[i] = bmdu;
    pyRes->models[i].bmdsRes.BMD = bmd;
    pyRes->models[i].bmd = bmd;
    pyRes->models[i].bmdsRes.BMDL = bmdl;
    pyRes->models[i].bmdsRes.BMDU = bmdu;
  }

  Eigen::MatrixXd lbmd(iter, pyMA->nmodels);
  for (int i = 0; i < pyMA->nmodels; i++) {
    lbmd.col(i) = pyRes->models[i].combinedLoudRes.BMD;
  }

  // sample from lbmd using posterior_probs
  // seed the generator
  // std::random_device rd;
  // define a random number generator
  // std::mt19937 gen(rd());
  std::mt19937 gen(stableContinuousLoudSeed(base_seed, BMDS_MISSING, BMDS_MISSING, 0));
  // define weight distribution
  std::discrete_distribution<> d(posterior_probs.begin(), posterior_probs.end());
  std::vector<double> bmds_c(iter);
  for (int i = 0; i < iter; i++) {
    int result = d(gen);
    bmds_c[i] = lbmd(i, result);
  }

  // save an unaltered copy for return
  std::vector<double> bmd_ma_ret(bmds_c);

  // Calc MA bmdl, bmd, bmdu
  filterFiniteAndSort(&bmds_c);

  // find bmdl, bmdu
  double bmdl = findQuantileVals(bmds_c, pyMA->pyCA.alpha);
  double bmdu = findQuantileVals(bmds_c, 1.0 - pyMA->pyCA.alpha);

  double bmd = findMedianVal(bmds_c);

  pyRes->bmdsRes.BMD_MA = bmd;
  pyRes->bmdsRes.BMDL_MA = bmdl;
  pyRes->bmdsRes.BMDU_MA = bmdu;
  pyRes->bmd_dist = bmd_ma_ret;
  pyRes->post_probs = posterior_probs;

  clean_cont_MA_results(pyRes);
  // set unused properties to -9999
  for (int i = 0; i < pyRes->models.size(); i++) {
    pyRes->models[i].model_df = BMDS_MISSING;
    pyRes->models[i].total_df = BMDS_MISSING;
    pyRes->models[i].bmdsRes.chisq = BMDS_MISSING;
    pyRes->models[i].bmdsRes.slopeFactor = BMDS_MISSING;
  }
}

double findMedianVal(std::vector<double> dist) {
  int n = dist.size();
  double median = BMDS_MISSING;
  if (n == 0) {
    return median;
  }
  if (n % 2 != 0) {
    median = dist[n / 2];
  } else {
    median = (dist[n / 2 - 1] + dist[n / 2]) / 2.0;
  }
  return median;
}

void BMDS_ENTRY_API __stdcall pythonBMDSMultitumor(
    struct python_multitumor_analysis *pyAnal, struct python_multitumor_result *pyRes
) {
  // run each individual multistage model
  for (int i = 0; i < pyAnal->ndatasets; i++) {
    // only all individual multistage models if degree == 0
    // else only run the specified model
    if (pyAnal->degree[i] == 0) {
      for (int j = 0; j < pyAnal->nmodels[i]; j++) {
        pythonBMDSDicho(&pyAnal->models[i][j], &pyRes->models[i][j]);
      }
    } else {
      pythonBMDSDicho(&pyAnal->models[i][0], &pyRes->models[i][0]);
    }
  }

  // select best model per dataset
  selectMultitumorModel(pyAnal, pyRes);

  // create new pyAnal and pyRes only containing selected models
  // Note: ndatasets may differ from previous structs (pyAnal & pyRes) depending on whether any
  // datasets were rejected
  struct python_multitumor_analysis anal{};
  struct python_multitumor_result res{};

  // anal.n = pyAnal->n;
  anal.BMD_type = pyAnal->BMD_type;
  anal.BMR = pyAnal->BMR;
  anal.alpha = pyAnal->alpha;
  anal.prior_cols = pyAnal->prior_cols;
  anal.ndatasets = 0;

  pyRes->validResult = false;
  bool validModel = false;  // is a valid model selected for multitumor to run

  for (int dataset = 0; dataset < pyAnal->ndatasets; dataset++) {
    int selIndex = pyRes->selectedModelIndex[dataset];
    if (selIndex >= 0) {
      validModel = true;

      // std::vector<python_dichotomous_analysis> modGroup;
      // std::vector<python_dichotomous_model_result> modResGroup;
      // struct python_dichotomous_analysis modAnal;
      // struct python_dichotomous_model_result modRes;

      const struct python_dichotomous_analysis &modAnal = pyAnal->models[dataset][selIndex];
      const struct python_dichotomous_model_result &modRes = pyRes->models[dataset][selIndex];

      anal.nmodels.push_back(1);
      // modAnal = pyAnal->models[dataset][selIndex];
      // modGroup.push_back(modAnal);
      anal.degree.push_back(modAnal.degree);
      anal.models.push_back({modAnal});
      anal.n.push_back(modAnal.n);
      anal.ndatasets++;

      res.nmodels.push_back(1);
      res.selectedModelIndex.push_back(0);  // selected index is always zero since only one model
      // modRes = pyRes->models[dataset][selIndex];
      // modResGroup.push_back(modRes);
      res.models.push_back({modRes});
    }
  }
  // anal.ndatasets = anal.nmodels.size();
  res.ndatasets = anal.ndatasets;

  if (!validModel) {
    std::cout << "No valid models available for multitumor analysis" << std::endl;
    pyRes->BMD = BMDS_MISSING;
    pyRes->BMDL = BMDS_MISSING;
    pyRes->BMDU = BMDS_MISSING;
    pyRes->slopeFactor = BMDS_MISSING;
    pyRes->combined_LL = BMDS_MISSING;
    pyRes->combined_LL_const = BMDS_MISSING;
    return;
  }

  // run MSCombo
  runMultitumorModel(&anal, &res);

  clean_multitumor_results(&res);

  pyRes->BMD = res.BMD;
  pyRes->BMDL = res.BMDL;
  pyRes->BMDU = res.BMDU;
  pyRes->slopeFactor = res.slopeFactor;
  pyRes->combined_LL = res.combined_LL;
  pyRes->combined_LL_const = res.combined_LL_const;
  pyRes->validResult = std::isfinite(res.BMD) && res.BMD != BMDS_MISSING;
}

void selectMultitumorModel(
    struct python_multitumor_analysis *pyAnal, struct python_multitumor_result *pyRes
) {
  if (pyRes->selectedModelIndex.size() > 0) {
    pyRes->selectedModelIndex.clear();
  }

  for (int i = 0; i < pyAnal->ndatasets; i++) {
    if (pyAnal->degree[i] == 0) {
      int selectedIndex = selectBestMultitumorModel(pyAnal->models[i], pyRes->models[i]);
      pyRes->selectedModelIndex.push_back(selectedIndex);
    } else {
      // in this case the only the user selected model was run
      pyRes->selectedModelIndex.push_back(0);
    }
  }
}

int selectBestMultitumorModel(
    std::vector<python_dichotomous_analysis> &analModels,
    std::vector<python_dichotomous_model_result> &resModels
) {
  if (analModels.empty() || resModels.empty()) {
    return BMDS_MISSING;
  }

  double bmdDoseSRLimit = 2.0;      // scaled residual at BMD dose < value
  double controlDoseSRLimit = 2.0;  // scaled residual at control dose < value
  double pValueMin = 0.05;          // p-value > value

  std::vector<bool> modelHitBoundary(
      analModels.size(), false
  );  // checks whether specific model hit boundary
  std::vector<bool> adequateFit(analModels.size(), false);

  for (size_t i = 0; i < analModels.size(); i++) {
    // check parameter boundaries
    for (bool b : resModels[i].bmdsRes.bounded) {
      if (b) {
        modelHitBoundary[i] = true;
        break;
      }
    }
    // modelHitBoundary.push_back(false);
    // std::vector<bool> bounded = resModels[i].bmdsRes.bounded;
    // for (int j = 0; j < bounded.size(); j++) {
    //   if (bounded[j]) {
    //     modelHitBoundary[i] = true;
    //   }
    // }

    // check adequate fit
    // 1. scaled residual at BMD dose < bmdDoseSRLimit
    // 2. scaled residual at control dose < controlDoseSRLimit
    // 3. If 1 & 2 are met, p-value > pValueMin
    // Note: these values are all currently hardcoded.  Need to account for/allow user changes
    if (resModels[i].bmdsRes.validResult && !resModels[i].gof.residual.empty()) {
      double srAtBmd = resModels[i].getSRAtDose(resModels[i].bmdsRes.BMD, analModels[i].doses);
      double srAtControl = resModels[i].gof.residual[0];
      if (srAtBmd != BMDS_MISSING && std::fabs(srAtBmd) < bmdDoseSRLimit &&
          std::fabs(srAtControl) < controlDoseSRLimit && resModels[i].gof.p_value > pValueMin) {
        adequateFit[i] = true;
      }
    }
    // adequateFit.push_back(false);
    // if (resModels[i].getSRAtDose(resModels[i].bmdsRes.BMD, analModels[i].doses) < bmdDoseSRLimit
    // &&
    //     resModels[i].gof.residual[0] < controlDoseSRLimit && resModels[i].gof.p_value >
    //     pValueMin) {
    //   adequateFit[i] = true;
    // }
  }

  // first only examine models up to k-2 (all except highest-degree model when > 1 models exist)
  size_t limit = (analModels.size() > 1) ? (analModels.size() - 1) : analModels.size();
  bool anyHitBoundary = false;
  bool anyAdequateFit = false;

  for (size_t i = 0; i < limit; i++) {
    if (modelHitBoundary[i]) anyHitBoundary = true;
    if (adequateFit[i]) anyAdequateFit = true;
  }

  if (anyHitBoundary) {
    // at least one model had a parameter that hit a boundary
    // step 2 under SOP instructions
    if (analModels.size() >= 2 && adequateFit[0] && adequateFit[1]) {
      // both linear and quadratic models fit
      if (!modelHitBoundary[0] && !modelHitBoundary[1]) {
        // choose model with lowest AIC
        return (round_to(resModels[1].bmdsRes.AIC, BMDS_EPS) <
                round_to(resModels[0].bmdsRes.AIC, BMDS_EPS))
                   ? 1
                   : 0;
        // if (round_to(resModels[1].bmdsRes.AIC, BMDS_EPS) <
        //     round_to(resModels[0].bmdsRes.AIC, BMDS_EPS)) {
        //   return 1;
        // } else {
        //   return 0;
        // }
      } else {
        // choose model with lowest BMDL
        return (round_to(resModels[1].bmdsRes.BMDL, BMDS_EPS) <
                round_to(resModels[0].bmdsRes.BMDL, BMDS_EPS))
                   ? 1
                   : 0;
        // if (round_to(resModels[1].bmdsRes.BMDL, BMDS_EPS) <
        //     round_to(resModels[0].bmdsRes.BMDL, BMDS_EPS)) {
        //   return 1;
        // } else {
        //   return 0;
        // }
      }
    } else if (adequateFit[0]) {
      // only linear fits
      return 0;
    } else if (analModels.size() >= 2 && adequateFit[1]) {
      // only quadratic fits
      return 1;
    } else {
      // neither fit - refer to SWG
      return BMDS_MISSING;
    }

  } else {
    // no models had a paramter hit the boundary
    // step 1 under SOP instructions
    if (anyAdequateFit) {
      int bestIdx = BMDS_MISSING;
      double bestAIC = std::numeric_limits<double>::infinity();
      // use lowest AIC model that adequately fits up to k-2 model (exclude k-1 model)
      for (size_t i = 0; i < limit; i++) {
        if (adequateFit[i] && resModels[i].bmdsRes.AIC < bestAIC) {
          bestAIC = resModels[i].bmdsRes.AIC;
          bestIdx = static_cast<int>(i);
        }
      }
      return bestIdx;
      // std::vector<double> modelAIC;
      // for (int i = 0; i < resModels.size() - 1; i++) {
      //   modelAIC.push_back(resModels[i].bmdsRes.AIC);
      // }
      //// now find the lowest AIC
      // int index = std::distance(
      //     std::begin(modelAIC), std::min_element(std::begin(modelAIC), std::end(modelAIC))
      //);
      // return index;
    } else {
      // no adequateFit models.  Examine k-1 model
      size_t lastIdx = analModels.size() - 1;
      return adequateFit[lastIdx] ? static_cast<int>(lastIdx) : BMDS_MISSING;
      // if (adequateFit[analModels.size() - 1]) {
      //   return analModels.size() - 1;  // use k-1 model
      // } else {
      //   return BMDS_MISSING;  // no model selected
      // }
    }
  }
}

double calcSlopeFactor(double bmr, double bmdl) {
  if (bmdl > 0.0) {
    return bmr / bmdl;
  } else {
    return BMDS_MISSING;
  }
}

void BMDS_ENTRY_API __stdcall runMultitumorModel(
    struct python_multitumor_analysis *pyAnal, struct python_multitumor_result *pyRes
) {
  // calculate slopeFactor for all individual models
  for (int i = 0; i < pyAnal->ndatasets; i++) {
    for (int j = 0; j < pyAnal->nmodels[i]; j++) {
      double bmr = pyAnal->models[i][j].BMR;
      pyRes->models[i][j].bmdsRes.setSlopeFactor(bmr);
    }
  }

  // calculate combined LL & constant
  pyRes->combined_LL = 0.0;
  pyRes->combined_LL_const = 0.0;
  for (int i = 0; i < pyAnal->ndatasets; i++) {
    int selIndex = pyRes->selectedModelIndex[i];
    pyRes->combined_LL += pyRes->models[i][selIndex].max;
    pyRes->combined_LL_const +=
        LogLik_Constant(pyAnal->models[i][selIndex].Y, pyAnal->models[i][selIndex].n_group);
  }
  pyRes->combined_LL = pyRes->combined_LL * -1;
  pyRes->combined_LL_const = pyRes->combined_LL_const * -1;

  Multistage_ComboBMD(pyAnal, pyRes);

  pyRes->setSlopeFactor(pyAnal->BMR);
}

double PROBABILITY_INRANGE(double ex) {
  if (ex <= 0.00000001) {
    ex = 1.0e-7;
  }
  if (ex >= 0.9999999) {
    ex = 0.9999999;
  }
  return ex;
}

void BMDS_ENTRY_API __stdcall pythonBMDSNested(
    struct python_nested_analysis *pyAnal, struct python_nested_result *pyRes
) {
  //////////////////////////////
  // Parm vector indexes
  // 0 = alpha (intercept or background)
  // 1 = beta
  // 2 = THETA1
  // 3 = THETA2
  // 4 = rho
  // 5 = PHISTART - first PHI parameter
  //
  int BGINDEX = 0;       // location of background parameter in parms vector
  int PHISTART = 5;      // location of first PHI parameter in parms vector
  int THETA1_INDEX = 2;  // location of THETA1 parameter in parms vector
  int THETA2_INDEX = 3;  // location of THETA2 parameter in parms vector
  pyRes->validResult = false;
  pyRes->bmd = BMDS_MISSING;
  pyRes->bmdsRes.BMD = BMDS_MISSING;
  pyRes->bmdsRes.BMDL = BMDS_MISSING;
  pyRes->bmdsRes.BMDU = BMDS_MISSING;

  // set seed from time clock if default seed=0 is specified
  if (pyAnal->seed == BMDS_MISSING) {
    pyAnal->seed = time(NULL);
  }

  int Nobs = pyAnal->doses.size();
  std::vector<double> Xi(Nobs);  // doses (independent data var)
  std::vector<double> Yp(Nobs);  // incidence (positive dependent var)
  std::vector<double> Yn(Nobs);  // negative dependent var
  std::vector<double> Ls(Nobs);  // litter size
  std::vector<double> SR(Nobs);  // scaled residual
  std::vector<double> Lsc(Nobs);
  std::vector<int> Xg(Nobs, BMDS_MISSING);  // markings for group number

  Xi = pyAnal->doses;
  Yp = pyAnal->incidence;
  for (int i = 0; i < Nobs; i++) {
    Yn[i] = pyAnal->litterSize[i] - pyAnal->incidence[i];
  }
  Ls = pyAnal->litterSize;
  Lsc = pyAnal->lsc;

  double junk1 = Xi[0];
  int junk = 1;
  for (int i = 0; i < Nobs; i++) {
    if (Xi[i] == junk1) {
      Xg[i] = junk;
    } else {
      Xg[i] = ++junk;
      junk1 = Xi[i];
    }
  }
  int ngrp = junk;
  // compute the group size
  std::vector<int> grpSize(ngrp);
  for (int i = 0; i < Nobs; i++) {
    grpSize[Xg[i] - 1] += 1;
  }
  SortNestedData(grpSize, Xi, Ls, Yp, Yn, Lsc, false);  // Sort by Xi->Ls->Yp

  // push last group size;
  pyRes->nparms = 5 + ngrp;
  std::vector<bool> Spec(pyRes->nparms, false);

  // create and initialize vectors needed
  pyRes->parms.resize(pyRes->nparms);
  for (int i = 0; i < pyRes->nparms; i++) {
    pyRes->parms[i] = BMDS_MISSING;
  }
  pyRes->bmdsRes.stdErr.resize(pyRes->nparms, BMDS_MISSING);
  pyRes->bmdsRes.bounded.resize(pyRes->nparms, false);
  pyRes->litter.dose.resize(Nobs, BMDS_MISSING);
  pyRes->litter.LSC.resize(Nobs, BMDS_MISSING);
  pyRes->litter.estProb.resize(Nobs, BMDS_MISSING);
  pyRes->litter.litterSize.resize(Nobs, BMDS_MISSING);
  pyRes->litter.expected.resize(Nobs, BMDS_MISSING);
  pyRes->litter.observed.resize(Nobs, static_cast<int>(BMDS_MISSING));
  pyRes->litter.SR.resize(Nobs, BMDS_MISSING);
  pyRes->boot.pVal.resize(pyAnal->numBootRuns + 1, BMDS_MISSING);
  pyRes->boot.perc50.resize(pyAnal->numBootRuns + 1, BMDS_MISSING);
  pyRes->boot.perc90.resize(pyAnal->numBootRuns + 1, BMDS_MISSING);
  pyRes->boot.perc95.resize(pyAnal->numBootRuns + 1, BMDS_MISSING);
  pyRes->boot.perc99.resize(pyAnal->numBootRuns + 1, BMDS_MISSING);
  pyRes->reduced.dose.resize(ngrp, BMDS_MISSING);
  pyRes->reduced.propAffect.resize(ngrp, BMDS_MISSING);
  pyRes->reduced.lowerConf.resize(ngrp, BMDS_MISSING);
  pyRes->reduced.upperConf.resize(ngrp, BMDS_MISSING);

  int knownParms = 0;
  // handle specified parms
  if (!pyAnal->estBackground) {
    // set background to zero
    pyRes->parms[BGINDEX] = 0;
    Spec[BGINDEX] = true;
    knownParms++;
  }
  if (pyAnal->ILC_type == 0) {
    // set phi parm values to zero
    for (int i = PHISTART; i < pyRes->nparms; i++) {
      pyRes->parms[i] = 0.0;
      Spec[i] = true;
    }
    knownParms += ngrp;
  }
  if (pyAnal->LSC_type == 0) {
    // set theta parm values to zero
    for (int i = THETA1_INDEX; i <= THETA2_INDEX; i++) {
      pyRes->parms[i] = 0.0;
      Spec[i] = true;
    }
    knownParms += 2;  // theta1 and theta2
  }

  if (Nobs < pyRes->nparms - knownParms) {
    std::cout << "Error: Fewer observations " << Nobs << " than estimated parameters "
              << pyRes->nparms - knownParms << std::endl;
    return;
  }

  // make sure all litter sizes > 0
  for (int i = 0; i < Nobs; i++) {
    if (pyAnal->litterSize[i] <= 0.0) {
      std::cout << "Error: All litter sizes must be greater than zero." << std::endl;
      return;
    }
  }

  double EPS = 3.0e-8;
  int iter = 0;
  double xlk = 0.0;

  ////////////////////////////////////////////////////
  // START MODEL FIT (NLOGIST_FIT, NCTR_FIT)
  // //////////////////////////////////////////////////

  double sum1 = 0.0;
  double nij = 0.0;
  int index = 0;
  while (Xg[index] == 1) {
    sum1 += Lsc[index];
    nij += 1.0;
    index++;
  }
  double smean1 = sum1 / nij;  // the average lsc in group 1

  sum1 = 0.0;
  nij = 0.0;
  double smax = Lsc[0];
  double smin = Lsc[0];
  double xmax = 0.0;
  double x = 0.0;
  for (int i = 0; i < Nobs; i++) {
    x = Xi[i];
    sum1 += Lsc[i];
    nij += 1.0;
    if (Lsc[i] > smax) smax = Lsc[i];
    if (Lsc[i] < smin) smin = Lsc[i];
    if (x > xmax) xmax = x;
  }
  double smean = sum1 / nij;  // overall average lsc

  double sijfixed = 0;
  // fixedLSC defined to be consistent between models
  if (pyAnal->LSC_type == 2) {  // control group mean
    sijfixed = smean1;
  } else if (pyAnal->LSC_type == 1) {  // overall mean or no LSC
    sijfixed = smean;
  } else {
    sijfixed = 0.0;
    std::fill(Lsc.begin(), Lsc.end(), 0.0);
    smin = 0.0;
    smax = 0.0;
    smean = 0.0;
  }
  pyRes->fixedLSC = sijfixed;

  // need to redefine internally for NCTR
  if (pyAnal->model == nctr) {
    sijfixed -= smean;
  }

  // compute default starting values for all unfixed parameters
  // revisit if we need to fix any parameters

  // Get the starting values in stages
  // First, get starting values for alpha, beta, and rho

  std::vector<double> tmpXi(Nobs);  // doses (independent data var)
  std::vector<double> tmpYp(Nobs);  // incidence (positive dependent var)
  std::vector<double> tmpYn(Nobs);  // negative dependent var
  std::vector<double> tmpy(2);

  index = 0;
  // convert nested data to dichotomous data
  for (int j = 0; j < ngrp; j++) {
    tmpYn[j] = 0;
    tmpYp[j] = 0;
    while (index < Nobs && Xg[index] == (j + 1)
    ) {  // note - index is 1 behind group number (index=0 for group 1)
      tmpYn[j] += Yn[index];
      tmpYp[j] += Yp[index];
      tmpXi[j] = Xi[index];
      index++;
    }
  }

  struct nestedObjData objData;
  objData.model = pyAnal->model;
  double W = 0.0;
  Eigen::MatrixXd vcv(pyRes->nparms, pyRes->nparms);
  std::vector<std::vector<double>> vcv_tmp(pyRes->nparms, std::vector<double>(pyRes->nparms));

  if (pyAnal->model == nlogistic) {
    //  compute initial estimates
    Eigen::Matrix2d tmpvcv = Eigen::Matrix2d::Zero();
    double ymin = 1.0;
    for (int i = 0; i < ngrp; i++) {
      W = tmpYp[i] / (tmpYp[i] + tmpYn[i]);
      probability_inrange(&W);
      if (W < ymin) ymin = W;
    }

    for (int i = 0; i < ngrp; i++) {
      x = tmpXi[i];
      W = log((tmpYp[i] - ymin * (tmpYp[i] + tmpYn[i]) + 0.5) / (tmpYn[i] + 0.5));
      if (x <= CloseToZero) {
        x = Log_zero;
      } else {
        x = log(x);
      }
      tmpvcv(0, 0) += 1.0;
      tmpvcv(0, 1) += x;
      tmpvcv(1, 1) += x * x;
      tmpy[0] += W;
      tmpy[1] += W * x;
    }
    tmpvcv(1, 0) = tmpvcv(0, 1);

    if (!Spec[0]) {
      pyRes->parms[0] = ymin + 0.001;  // in case ymin=0
    }

    if (!Spec[1] && !Spec[4]) {
      if (tmpvcv.determinant() > 0) {
        Eigen::Matrix2d invtmpvcv = tmpvcv.inverse();
        pyRes->parms[1] = invtmpvcv(0, 0) * tmpy[0] + invtmpvcv(0, 1) * tmpy[1];
        pyRes->parms[4] = invtmpvcv(1, 0) * tmpy[0] + invtmpvcv(1, 1) * tmpy[1];
      } else {
        pyRes->parms[1] = -1.0;
        pyRes->parms[4] = 1.001;
      }
    }

    if (!Spec[4] && pyRes->parms[4] < pyAnal->prior[4]) {
      pyRes->parms[4] = 1.0001;
    }

    // initialize unfixed parameters preserving user-specified values when Spec[i] == true
    if (!Spec[2]) pyRes->parms[2] = 0.0;
    if (!Spec[3]) pyRes->parms[3] = 0.0;
    for (int i = 5; i < pyRes->nparms; i++) {
      if (!Spec[i]) {
        pyRes->parms[i] = 0.0;
      }
    }

    // save user-specified fixed values so Pass 1/2 temporary zeros can restore them
    std::vector<double> pUserFixed = pyRes->parms;

    // This first pass has theta1 p[2], theta2 p[3], and phis fixed to zero
    pyRes->parms[2] = 0.0;
    pyRes->parms[3] = 0.0;
    for (int i = 5; i < pyRes->nparms; i++) {
      pyRes->parms[i] = 0.0;
    }

    // Pass 1: simple non-nested log-logistic model
    objData.Ls = Ls;
    objData.Xi = Xi;
    objData.Xg = Xg;
    objData.Yp = Yp;
    objData.Yn = Yn;
    objData.Lsc = Lsc;
    objData.ngrp = ngrp;
    objData.LSC_type = pyAnal->LSC_type;
    objData.ILC_type = pyAnal->ILC_type;
    objData.smax = smax;
    objData.smin = smin;
    objData.isBMDL = false;
    objData.sijfixed = sijfixed;
    objData.riskType = pyAnal->BMD_type;
    objData.BMR = pyAnal->BMR;
    objData.tol = 1e-8;
    objData.prior = pyAnal->prior;
    objData.Spec = Spec;
    objData.Spec[THETA1_INDEX] = true;
    objData.Spec[THETA2_INDEX] = true;
    for (int i = PHISTART; i < pyRes->nparms; i++) {
      objData.Spec[i] = true;
    }

    double retVal = opt_nlogistic(pyRes->parms, &objData);

    if (retVal < 0) return;  // return with validResult = false

    // Now alpha p[0], beta p[1], and rho[4] contain starting estimates
    // Second, get initial values for Phi's
    int count = 0;
    for (int i = PHISTART; i < pyRes->nparms; i++) {
      if (Spec[i]) count++;
    }
    // Currently do not allow specification of Phi values, so this is always true
    if (count < ngrp && pyAnal->ILC_type != 0) {
      // leave theta1 and theta2 = 0.0;
      for (int i = 5; i < pyRes->nparms; i++) {
        if (Spec[i]) {
          pyRes->parms[i] = pUserFixed[i];
        } else {
          pyRes->parms[i] = 0.01;
        }
      }
      for (int i = 5; i < pyRes->nparms; i++) {
        pyRes->parms[i] = pyRes->parms[i] / (1 - pyRes->parms[i]);  // Phi --> Psi
      }

      objData.Spec = Spec;
      objData.Spec[THETA1_INDEX] = true;
      objData.Spec[THETA2_INDEX] = true;

      retVal = opt_nlogistic(pyRes->parms, &objData);
      if (retVal < 0) return;

      // Transform parameters to "external" form
      for (int i = 5; i < pyRes->nparms; i++) {
        pyRes->parms[i] = pyRes->parms[i] / (1 + pyRes->parms[i]);  // Psi --> Phi
      }

    } else {
      // Restore any user-specified fixed phi values when pass 2 is skipped
      for (int i = 5; i < pyRes->nparms; i++) {
        if (Spec[i]) {
          pyRes->parms[i] = pUserFixed[i];
        }
      }
    }

    // Pass 3: full model fit with thetas
    if (Spec[2]) {
      pyRes->parms[2] = pUserFixed[2];
    } else {
      pyRes->parms[2] = 0.0;
    }

    if (Spec[3]) {
      pyRes->parms[3] = pUserFixed[3];
    } else {
      pyRes->parms[3] = 0.0;
    }

    // Transform the parameters to the "internal" form
    for (int i = 5; i < pyRes->nparms; i++) {
      pyRes->parms[i] = pyRes->parms[i] / (1 - pyRes->parms[i]);  // Phi --> Psi
    }

    double sdif = smax - smin;
    double junk3;
    if (Spec[0] == Spec[2] && sdif > 0.0) {
      junk1 = pyRes->parms[0];
      junk3 = pyRes->parms[2];
      pyRes->parms[0] = junk1 + smin * junk3;
      pyRes->parms[2] = junk1 + smax * junk3;
    }

    // ML fit and return log-likelihood value
    objData.Spec = Spec;

    if (!Spec[4]) {
      pyRes->parms[4] = 1.0001;
    }
    objData.tol = 1e-12;
    retVal = opt_nlogistic(pyRes->parms, &objData);
    if (retVal < 0) return;

    objData.BMD_lk = objData.xlk;  // save BMD likelihood
    pyRes->LL = objData.xlk;

    // Transform the parameters to the "external" form
    for (int i = 5; i < pyRes->nparms; i++) {
      pyRes->parms[i] = pyRes->parms[i] / (1 + pyRes->parms[i]);
    }

    if (Spec[0] == Spec[2] && sdif > 0.0) {
      junk1 = pyRes->parms[0];
      junk3 = pyRes->parms[2];
      pyRes->parms[0] = (smax * junk1 - smin * junk3) / sdif;
      pyRes->parms[2] = (junk3 - junk1) / sdif;
    }

    if (retVal > 0) {
      pyRes->validResult = true;
      pyRes->bmdsRes.validResult = true;
    }
    /// END NLOGIST_FIT

    // compute Hessian
    Nlogist_vcv(pyRes->parms, pyRes->bmdsRes.bounded, &objData, vcv_tmp);

  } else if (pyAnal->model == nctr) {
    // smax and smin defined differently for nctr

    smax = smax - smean;
    smin = smin - smean;  // note: smin is negative
    //    if(pyAnal->LSC_type == 1){
    //      sijfixed = smean1-smean;
    //    } else {
    //      sijfixed = 0;
    //    }
    double tmp1 = 0.0;
    double tmp2 = 0.0;
    double ymin = 1.0;
    double rhoInit = Spec[4] ? pyRes->parms[4] : 1.001;
    if (!Spec[4]) {
      pyRes->parms[4] = rhoInit;
    }
    for (int i = 0; i < ngrp; i++) {
      W = tmpYp[i] / (tmpYp[i] + tmpYn[i]);
      probability_inrange(&W);
      if (ymin > W) {
        ymin = W;
      }
      W = -1.0 * log(1.0 - W);
      tmp1 += pow(tmpXi[i], pyRes->parms[4]);
      tmp2 += W;
    }

    if (!Spec[0]) {
      pyRes->parms[0] = ymin + 0.001;  // in case ymin = 0
    }
    if (!Spec[1]) {
      pyRes->parms[1] = (tmp1 > 0.0) ? (tmp2 / tmp1) : 1.0;
    }

    // setup nctr model
    for (int i = 5; i < pyRes->nparms; i++) {
      pyRes->parms[i] = 0.0;
    }
    // initialize unfixed parameters and preserve user-specified values when Spec[i] == true
    if (!Spec[2]) pyRes->parms[2] = 0.0;
    if (!Spec[3]) pyRes->parms[3] = 0.0;
    for (int i = 5; i < pyRes->nparms; i++) {
      if (!Spec[i]) {
        pyRes->parms[i] = 0.0;
      }
    }

    // save user-specified fixed values so Pass 1/2 temporary zeros can restore them
    std::vector<double> pUserFixed = pyRes->parms;

    // Temporarily hold theta1, theta2, and phis at 0.0 for Pass 1 simple model
    pyRes->parms[2] = 0.0;
    pyRes->parms[3] = 0.0;
    for (int i = 5; i < pyRes->nparms; i++) {
      pyRes->parms[i] = 0.0;
    }

    // scale starting values by max dose level
    if (!Spec[1]) {
      pyRes->parms[1] = pyRes->parms[1] * pow(xmax, pyRes->parms[4]);
    }

    objData.Ls = Ls;
    objData.Xi = Xi;
    objData.Xg = Xg;
    objData.Yp = Yp;
    objData.Yn = Yn;
    objData.Lsc = Lsc;
    objData.ngrp = ngrp;
    objData.LSC_type = pyAnal->LSC_type;
    objData.ILC_type = pyAnal->ILC_type;
    objData.smax = smax;
    objData.smin = smin;
    objData.smean = smean;
    objData.isBMDL = false;
    objData.sijfixed = sijfixed;
    objData.riskType = pyAnal->BMD_type;
    objData.BMR = pyAnal->BMR;
    objData.tol = 1e-8;
    objData.prior = pyAnal->prior;
    objData.Spec = Spec;
    objData.Spec[THETA1_INDEX] = true;
    objData.Spec[THETA2_INDEX] = true;
    for (int i = PHISTART; i < pyRes->nparms; i++) {
      objData.Spec[i] = true;
    }

    std::vector<double> pBak = pyRes->parms;

    double retVal = opt_nctr(pyRes->parms, &objData);

    if (retVal < 0) return;  // return with validResult = false

    // Unscale parameter estimates by max dose level
    if (!Spec[1]) {
      pyRes->parms[1] = pyRes->parms[1] / pow(xmax, pyRes->parms[4]);
    }

    // Now alpha p[0], beta p[1], and rho[4] contain starting estimates
    // Second pass, get initial values for Phi's
    int count = 0;
    for (int i = PHISTART; i < pyRes->nparms; i++) {
      if (Spec[i]) count++;
    }

    // Currently do not allow specification of Phi values, so this is always true
    if (count < ngrp && pyAnal->ILC_type != 0) {
      // leave theta1 and theta2 = 0.0;
      for (int i = 5; i < pyRes->nparms; i++) {
        if (Spec[i]) {
          pyRes->parms[i] = pUserFixed[i];
        } else {
          pyRes->parms[i] = 0.01;
        }
      }
      for (int i = 5; i < pyRes->nparms; i++) {
        pyRes->parms[i] = pyRes->parms[i] / (1.0 - pyRes->parms[i]);  // Phi --> Psi
      }

      objData.Spec = Spec;
      objData.Spec[THETA1_INDEX] = true;
      objData.Spec[THETA2_INDEX] = true;
      // pass 2 has thetas set to zero

      // scale starting values by max dose level
      if (!Spec[1]) {
        pyRes->parms[1] = pyRes->parms[1] * pow(xmax, pyRes->parms[4]);
      }

      // allow to continue even if retVal < 0
      retVal = opt_nctr(pyRes->parms, &objData);
      if (retVal < 0) return;

      // Unscale parameter estimates by max dose level
      if (!Spec[1]) {
        pyRes->parms[1] = pyRes->parms[1] / pow(xmax, pyRes->parms[4]);
      }

      // Transform parameters to "external" form
      for (int i = 5; i < pyRes->nparms; i++) {
        pyRes->parms[i] = pyRes->parms[i] / (1 + pyRes->parms[i]);  // Psi --> Phi
      }

      // When theta1 ==0, internal and external forms for alpha are the same,
      // so we do not need to back transform p[0]
    } else {
      // Restore any user-specified fixed Phi values when Pass 2 is skipped
      for (int i = 5; i < pyRes->nparms; i++) {
        if (Spec[i]) {
          pyRes->parms[i] = pUserFixed[i];
        }
      }
    }

    // Restore user-specified fixed Theta values before Pass 3
    if (Spec[2]) pyRes->parms[2] = pUserFixed[2];
    if (Spec[3]) pyRes->parms[3] = pUserFixed[3];

    // Find strating values for theta1 and theta2 but also make sure they stay within the
    // constraint.
    objData.Spec = Spec;

    if (!Spec[2] || !Spec[3]) {
      double meanX = 0.0;
      double meanY = 0.0;
      double sumXY = 0.0;
      double sumX2 = 0.0;

      std::vector<double> newLsc(Nobs, 0.0);
      std::vector<double> newX(Nobs, 0.0);
      std::vector<double> newY(Nobs, 0.0);

      for (int i = 0; i < Nobs; i++) {
        newLsc[i] = Lsc[i] - smean;
        newX[i] = pow(Xi[i], pyRes->parms[4]);
        if (newLsc[i] == 0) {
          newLsc[i] = 1e-8;
        }
        if (Yn[i] > 0) {
          newY[i] = (-1 * log(1 - Yp[i] / (Yp[i] + Yn[i])) - pyRes->parms[0] -
                     pyRes->parms[1] * newX[i]) /
                    newLsc[i];
        } else {
          newY[i] = (-1 * log(1e-8) - pyRes->parms[0] - pyRes->parms[1] * newX[i]) / newLsc[i];
        }
        meanX += newX[i];
        meanY += newY[i];
        sumXY += newX[i] * newY[i];
        sumX2 += pow(newX[i], 2);
      }
      meanX = meanX / Nobs;
      meanY = meanY / Nobs;
      double denomX = sumX2 - Nobs * pow(meanX, 2);
      double initTheta2 = (fabs(denomX) > 1e-12) ? ((sumXY - Nobs * meanX * meanY) / denomX) : 0.0;
      double initTheta1 = meanY - initTheta2 * meanX;

      if (!Spec[2]) {
        pyRes->parms[2] = initTheta1;
        if (smax > 0.0 && pyRes->parms[2] < (-1.0 * pyRes->parms[0] / smax)) {
          pyRes->parms[2] = (-1.0 * pyRes->parms[0] / smax) + 1e-8;
        }
      }

      if (!Spec[3]) {
        pyRes->parms[3] = initTheta2;
        if (smax > 0.0 && pyRes->parms[3] < (-1.0 * pyRes->parms[1] / smax)) {
          pyRes->parms[3] = (-1.0 * pyRes->parms[1] / smax) + 1e-8;
        }
      }
    }

    // Transform the parameters to the internal form
    for (int i = 5; i < pyRes->nparms; i++) {
      pyRes->parms[i] = pyRes->parms[i] / (1 - pyRes->parms[i]);
    }

    // only divide theta1 by alpha when alpha is estimated (!Spec[0])
    if (!Spec[0] && pyRes->parms[0] == 0.0) {
      if (pyRes->parms[0] > 0.0) {
        pyRes->parms[2] = pyRes->parms[2] / pyRes->parms[0];
      } else {
        pyRes->parms[2] = 0.0;
      }
    }

    if (!Spec[1] && pyRes->parms[1] > 0.0) {
      pyRes->parms[3] = pyRes->parms[3] / pyRes->parms[1];
    } else {
      pyRes->parms[3] = 0.0;
    }

    // Scale beta by max dose level (only if beta is not fixed)
    if (!Spec[1]) {
      pyRes->parms[1] = pyRes->parms[1] * pow(xmax, pyRes->parms[4]);
    }

    objData.tol = 1e-12;
    retVal = opt_nctr(pyRes->parms, &objData);
    if (retVal < 0) return;

    objData.BMD_lk = objData.xlk;  // save BMD likelihood
    pyRes->LL = objData.xlk;

    if (!Spec[1]) {
      pyRes->parms[1] = pyRes->parms[1] / pow(xmax, pyRes->parms[4]);
    }

    // Transform the parameters to the external form
    for (int i = 5; i < pyRes->nparms; i++) {
      pyRes->parms[i] = pyRes->parms[i] / (1 + pyRes->parms[i]);  // Psi --> Phi
    }
    if (!(Spec[0] && pyRes->parms[0] == 0.0)) {
      pyRes->parms[2] = pyRes->parms[2] * pyRes->parms[0];  // (theta1/alpha) -> theta1
    }
    if (!(Spec[1] && pyRes->parms[1] == 0.0)) {
      pyRes->parms[3] = pyRes->parms[3] * pyRes->parms[1];  // (theta2/beta) -> theta2
    }

    // compute Hessian
    NCTR_vcv(pyRes->parms, pyRes->bmdsRes.bounded, &objData, vcv_tmp);

    // TODO:  check retVal to make sure convergence was achieved
    if (retVal > 0) {
      pyRes->validResult = true;
      pyRes->bmdsRes.validResult = true;
    }

  } else {
    std::cout << "Invalid nested dichotomous model choice" << std::endl;
  }

  // BACK TO COMMON CODE

  for (int i = 0; i < pyRes->nparms; i++) {
    vcv.row(i) = Eigen::VectorXd::Map(&vcv_tmp[i][0], vcv_tmp[i].size());
  }

  int nparm_prior = pyAnal->prior.size() / 2;
  std::vector<double> lowerBound(pyRes->nparms, 0.0);
  std::vector<double> upperBound(pyRes->nparms, 0.0);
  for (int i = 0; i < pyRes->nparms; i++) {
    int priorIdx = (i < 5) ? i : 5;
    lowerBound[i] = pyAnal->prior[priorIdx];
    upperBound[i] = pyAnal->prior[nparm_prior + priorIdx];
  }

  // TODO:  make sure this catches all parms in Spec vector
  // this sets bmdsRes.bounded
  checkForBoundedParms(
      pyRes->nparms, &pyRes->parms[0], &lowerBound[0], &upperBound[0], &pyRes->bmdsRes
  );

  int numBounded = 0;
  // this now counts bmdsRes.bounded
  for (int i = 0; i < pyRes->nparms; i++) {
    if (Spec[i]) {
      pyRes->bmdsRes.bounded[i] = true;
    }
    if (pyRes->bmdsRes.bounded[i]) {
      numBounded++;
    }
  }

  // remove rows and columns of vcv that correspond to bounded parms
  for (int i = 0; i < pyRes->nparms; i++) {
    if (pyRes->bmdsRes.bounded[i]) {
      vcv.row(i).setZero();
      vcv.col(i).setZero();
    }
  }

  Eigen::MatrixXd red_vcv(pyRes->nparms - numBounded, pyRes->nparms - numBounded);
  int jvar = 0;
  int ivar = 0;
  for (int i = 0; i < vcv.cols(); i++) {
    if (!pyRes->bmdsRes.bounded[i]) {
      for (int j = 0; j < vcv.rows(); j++) {
        if (!pyRes->bmdsRes.bounded[j]) {
          red_vcv(ivar, jvar) = vcv(i, j);
          jvar++;
        }
      }
      ivar++;
      jvar = 0;
    }
  }

  Eigen::MatrixXd inv_vcv(pyRes->nparms, pyRes->nparms);
  if (red_vcv.determinant() > 0) {
    inv_vcv = red_vcv.inverse();
    int j = 0;
    for (int i = 0; i < pyRes->nparms; i++) {
      if (!pyRes->bmdsRes.bounded[i]) {
        if (j < inv_vcv.rows() && inv_vcv(j, j) > 0.0) {
          pyRes->bmdsRes.stdErr[i] = sqrt(inv_vcv(j, j));
        } else {
          pyRes->bmdsRes.stdErr[i] = BMDS_MISSING;
        }
        j++;
      } else {
        pyRes->bmdsRes.stdErr[i] = BMDS_MISSING;
      }
    }
  }

  // compute and output the analysis of deviance

  struct nested_AOD fullAnova;
  struct nested_AOD fittedAnova;
  struct nested_AOD redAnova;

  // compute init_lkf for full model and init_lkr for reduced model
  double lkf = 0.0;   // full model likelihood
  double pdep = 0.0;  // positive response
  double ndep = 0.0;  // negative response

  for (int i = 0; i < Nobs; i++) {
    pdep += Yp[i];
    ndep += Yn[i];
    W = Yp[i] / (Yp[i] + Yn[i]);
    if (W > 0) {
      lkf += Yp[i] * log(W);
    }
    if (W < 1) {
      lkf += Yn[i] * log(1 - W);
    }
  }
  W = pdep / (pdep + ndep);
  double lkr = pdep * log(W) + ndep * log(1 - W);  // reduced model likelihood

  double dev = 2 * (lkf - pyRes->LL);
  int df = pyRes->nparms;
  if (!pyAnal->countAllParmsOnBoundary) {
    df -= numBounded;
  }
  double pv;
  if (!std::isfinite(dev) || dev < 0.0) {
    pv = BMDS_MISSING;
  } else {
    if (df > 0) {
      pv = CHISQ(dev, df);
    } else {
      pv = BMDS_MISSING;
    }
  }

  int numSpec = 0;
  for (int i = 0; i < Spec.size(); i++) {
    if (Spec[i]) numSpec++;
  }

  fullAnova.df = pyRes->nparms - numSpec;
  fullAnova.LL = lkf;

  fittedAnova.LL = pyRes->LL;
  fittedAnova.dev = dev;
  fittedAnova.df = Nobs - df;
  fittedAnova.pv = pv;

  if (Nobs > 1) {
    dev = 2 * (lkf - lkr);
    if (dev <= 0) {
      pv = BMDS_MISSING;
    } else {
      pv = CHISQ(dev, Nobs - 1);
    }
  } else {
    pv = BMDS_MISSING;
  }

  redAnova.LL = lkr;
  redAnova.dev = dev;
  redAnova.df = Nobs - 1;
  redAnova.pv = pv;

  // Vector containing
  std::vector<nested_AOD> anovaVec;
  anovaVec.push_back(fullAnova);
  anovaVec.push_back(fittedAnova);
  anovaVec.push_back(redAnova);

  // do not need to consider countAllParmsOnBoundary because fittedAnova.df already accounts for
  // this
  pyRes->bmdsRes.AIC = calcNestedAIC(fittedAnova.LL, fittedAnova.df, redAnova.df);

  pyRes->model_df = fittedAnova.df;

  // Generate litter data results

  SortNestedData(grpSize, objData.Xi, objData.Ls, objData.Yp, objData.Yn, objData.Lsc, true);
  // THIS SHOULD BE SAME FOR NCTR
  Nested_GOF(pyRes->parms, &objData, &pyRes->litter, grpSize);
  pyRes->bmdsRes.chisq = pyRes->litter.chiSq;

  std::vector<double> GXi(ngrp);
  for (int j = 0; j < Nobs; j++) {
    for (int i = 0; i < ngrp; i++) {
      if (Xg[j] == i + 1) {
        GXi[i] = Xi[j];
      }
    }
  }

  objData.GXi = GXi;

  // THIS SHOULD ALSO BE SAME FOR NCTR
  Nested_reduced(pyAnal->alpha, &objData, &pyRes->reduced);

  // Compute BMD
  // FORK HERE FOR NCTR_BMD
  if (pyAnal->model == nlogistic) {
    Nlogist_BMD(pyAnal, pyRes, smin, smax, sijfixed, xmax, &objData);
  } else if (pyAnal->model == nctr) {
    Nctr_BMD(pyAnal, pyRes, smin, smax, sijfixed, xmax, &objData);
  } else {
    std::cout << "Invalid nested dichotomous model choice" << std::endl;
  }

  Nested_SRoI(&objData, &pyRes->srData, pyRes->litter.SR, grpSize, pyRes->bmd);
  Nested_Bootstrap(&objData, pyAnal, pyRes, pyAnal->seed, pyAnal->iterations, pyAnal->numBootRuns);

  clean_nested_results(pyRes);
}

void Nested_Bootstrap(
    struct nestedObjData *objData, struct python_nested_analysis *pyAnal,
    struct python_nested_result *pyRes, long seed, int iterations, int BSLoops
) {
  int ngrp = objData->ngrp;
  std::vector<double> Yp = objData->Yp;
  std::vector<double> Yn = objData->Yn;
  std::vector<int> Xg = objData->Xg;
  int Nobs = Yp.size();
  std::vector<double> grpSize(ngrp, 0);
  std::vector<double> phi(ngrp);
  std::vector<double> Ep(Nobs);
  std::vector<double> Ysum(Nobs);
  std::vector<double> Ypp(Nobs);
  std::vector<double> var(Nobs);

  // bootstrap variables
  gsl_rng *r;                                                  // random value for beta distribution
  const gsl_rng_type *type;                                    // type for beta distribution
  double urand;                                                /* uniform random value [0,1]  */
  int SRsqCount;                                               // tracks SR^2 >= SR^2 original
  std::vector<double> percentiles = {0.50, 0.90, 0.95, 0.99};  // percentile values to calculate
  std::vector<std::vector<double>> SR_newsqsum(BSLoops, std::vector<double>(iterations, 0));
  std::vector<double> Yp_new(Nobs);  // pseudo-observed values
  std::vector<double> SR_new(Nobs);  // SR values based on new variables
  double cutpoint;                   // cut-off probability for bootstrapping
  double a, b;                       // values for beta distribution function
  double x, cum_beta, cum_beta_comp, cum_beta_comp_low,
      cum_beta_comp_hi;  // cumulative beta variables for NaN method
  std::vector<double> pv(BSLoops);
  double cum_beta_step = 0.00001;  // step size for cumulative beta table
  double eps = 10e-8;              // accuracy to test for est.prob = 0;
  std::vector<double> pctTemp(BSLoops + 1);
  int perloc;

  // compute the # of obs in each group
  for (int i = 0; i < Nobs; i++) grpSize[Xg[i] - 1] += 1;
  // assumes PHI_START = 5
  for (int i = 0; i < ngrp; i++) {
    phi[i] = pyRes->parms[5 + i];
  }

  // compute the estimated probability and expected obs
  if (pyAnal->model == nlogistic) {
    Nlogist_Predict(pyRes->parms, objData, Ep);
  } else if (pyAnal->model == nctr) {
    NCTR_Predict(pyRes->parms, objData, Ep);
  } else {
    std::cout << "Incorrect model selection for Nested_Bootstrap" << std::endl;
  }

  for (int i = 0; i < Nobs; i++) {
    Ysum[i] = Yp[i] + Yn[i];
    Ypp[i] = Ep[i] * Ysum[i];
    var[i] = Ysum[i] * Ep[i] * (1 - Ep[i]) * (1.0 + (Ysum[i] - 1.0) * phi[Xg[i] - 1]);
  }

  double gfit = pyRes->litter.chiSq;
  int df = pyRes->model_df;

  // bootstrap method for nested models

  // set up GSL random number generator
  gsl_rng_env_setup();
  type = gsl_rng_default;
  r = gsl_rng_alloc(type);
  gsl_rng_set(r, seed);

  for (int l = 0; l < BSLoops; l++) {
    SRsqCount = 0;
    for (int i = 0; i < iterations; i++) {
      for (int j = 0; j < Nobs; j++) {  // loop over each line in litter data
        Yp_new[j] = 0;                  // reset pseudo-observed value to zero

        // find cut-off probability (cutpoint)
        if ((phi[Xg[j] - 1] == 0) || (phi[Xg[j] - 1] == 1)) {
          cutpoint = Ep[j];
        } else {
          // find cut-off probability from beta distribution
          // be sure not to evaluate a,b and beta distribution if Ep[j] = 0.  This will skip next if
          // statement also: if (isnan(cutpoint))
          if (Ep[j] <= eps) {
            cutpoint = 0.0;
          } else {
            double tempvalue =
                Ep[j] * (1.0 - Ep[j]) / (Ep[j] * (1.0 - Ep[j]) * phi[Xg[j] - 1]) - 1.0;
            a = Ep[j] * tempvalue;
            b = (1.0 - Ep[j]) * tempvalue;
            validatePositiveInput(a);
            validatePositiveInput(b);
            cutpoint = gsl_ran_beta(r, a, b);
          }
        }
        if (isnan(cutpoint)) {
          cum_beta_comp_low = gsl_cdf_beta_P(cum_beta_step, a, b);  // low end of cumulative scale
          cum_beta_comp_hi =
              gsl_cdf_beta_P(1.0 - cum_beta_step, a, b);  // high end of cumulative scale
          cum_beta = gsl_rng_uniform(r);  // random value to compare to cumulative scale

          if (cum_beta < cum_beta_comp_low) {  // if random value is less than low end
            cutpoint = 0;
          } else if (cum_beta >= cum_beta_comp_hi) {  // if random value is greater than high end
            cutpoint = 1.0 - cum_beta_step;
          } else if (fabs(cum_beta_comp_low - cum_beta) <
                     fabs(cum_beta_comp_hi - cum_beta)) {  // if random value is closer to low end
            cum_beta_comp = 0;
            x = 0;
            while (x <= 1.0 && cum_beta > cum_beta_comp) {
              cutpoint = x;
              x += cum_beta_step;
              validatePositiveInput(a);
              validatePositiveInput(b);
              cum_beta_comp = gsl_cdf_beta_P(x, a, b);
            }
          } else {  // random value is closer to high end
            cum_beta_comp = 1.0;
            x = 1;
            cutpoint = 1.0;
            while (x >= 0.0 && cum_beta < cum_beta_comp) {
              x -= cum_beta_step;
              cutpoint = x;
              validatePositiveInput(a);
              validatePositiveInput(b);
              cum_beta_comp = gsl_cdf_beta_P(x, a, b);
            }
          }
        }
        // calculate pseudo-observed value
        if (Ep[j] <= eps) {  // if est prob = 0, then bootstrap must produce zero responses for this
                             // observation
          Yp_new[j] = 0;
        } else if (phi[Xg[j] - 1] != 1) {
          for (int k = 0; k < Ysum[j]; k++) {
            urand = gsl_rng_uniform(r);  // generate uniform random number
            if (urand <= cutpoint) Yp_new[j]++;
          }
        } else {  // phi = 1 method
          urand = gsl_rng_uniform(r);
          if (urand <= cutpoint) {
            Yp_new[j] = Ysum[j];
          } else {
            Yp_new[j] = 0;
          }
        }

        // calculate scaled residual based on pseudo-observation Yp_new
        SR_new[j] = var[j] > 0 ? (Yp_new[j] - Ypp[j]) / sqrt(var[j]) : 0;
        SR_newsqsum[l][i] += SR_new[j] * SR_new[j];

      }  // end Nobs loop

      if (SR_newsqsum[l][i] >= gfit) SRsqCount++;

    }  // end iterations loop

    pv[l] = (double)SRsqCount / iterations;  // compute p-value for each BS loop

  }  // end BSLoops loop

  // calculate chi-square percentiles for each BS loop
  double pavg = 0;

  for (int l = 0; l < BSLoops; l++) {
    pyRes->boot.pVal[l] = pv[l];
    // compute percentile values of sum of SR^2
    sort(SR_newsqsum[l].begin(), SR_newsqsum[l].end());
    for (int k = 0; k < percentiles.size(); k++) {
      double temp = percentiles[k] * iterations;
      if ((ceilf(temp) == temp) && (floorf(temp) == temp)) {
        perloc = (int)temp;
        pctTemp[k] = SR_newsqsum[l][perloc];
      } else {
        perloc = (int)ceilf(temp);
        pctTemp[k] = (SR_newsqsum[l][perloc] + SR_newsqsum[l][perloc + 1]) / 2.0;
      }
    }
    pyRes->boot.perc50[l] = pctTemp[0];
    pyRes->boot.perc90[l] = pctTemp[1];
    pyRes->boot.perc95[l] = pctTemp[2];
    pyRes->boot.perc99[l] = pctTemp[3];
    pavg += pv[l];
  }

  // combined p-value
  pavg /= BSLoops;
  pyRes->boot.pVal[BSLoops] = pavg;
  pyRes->combPVal = pavg;

  // combined chi-square percentiles
  // 1st flatten the 2d vector
  std::vector<double> combSR(BSLoops * iterations);
  int count = 0;
  for (int i = 0; i < BSLoops; i++) {
    for (int j = 0; j < iterations; j++) {
      combSR[count] = SR_newsqsum[i][j];
      count++;
    }
  }
  sort(combSR.begin(), combSR.end());
  for (int k = 0; k < percentiles.size(); k++) {
    double temp = percentiles[k] * BSLoops * iterations;
    if ((ceilf(temp) == temp) && (floorf(temp) == temp)) {
      perloc = (int)temp;
      pctTemp[k] = combSR[perloc - 1];  // CHECK THIS!!!
    } else {
      perloc = (int)ceilf(temp);
      pctTemp[k] = (combSR[perloc - 1] + combSR[perloc]) / 2.0;
    }
  }
  pyRes->boot.perc50[BSLoops] = pctTemp[0];
  pyRes->boot.perc90[BSLoops] = pctTemp[1];
  pyRes->boot.perc95[BSLoops] = pctTemp[2];
  pyRes->boot.perc99[BSLoops] = pctTemp[3];

  gsl_rng_free(r);  // free memory from random generator
}

void validatePositiveInput(double &val) {
  if (val <= 0) {
    val = BMDS_EPS;
  }
}

void Nested_SRoI(
    struct nestedObjData *objData, struct nestedSRData *srData, std::vector<double> &SR,
    const std::vector<int> &grpSize, double bmd
) {
  int locDose = 0;
  int locLSC = 0;
  double closeDose = 0.0;
  double closeLSC = 0.0;
  int litSR = 1;
  double idiff;

  int ngrp = objData->ngrp;
  std::vector<double> Xi = objData->Xi;
  std::vector<int> Xg = objData->Xg;
  std::vector<double> Lsc = objData->Lsc;
  std::vector<double> Yp = objData->Yp;
  std::vector<double> Yn = objData->Yn;
  std::vector<double> Ls = objData->Ls;
  std::vector<double> GXi = objData->GXi;
  enum nested_model model = objData->model;

  // Need to sort data by Lsc
  SortNestedData(grpSize, Xi, Ls, Yp, Yn, Lsc, true);

  double meanLSC = 0;
  if (model == nlogistic) {
    meanLSC = objData->sijfixed;
  } else if (model == nctr) {
    meanLSC = objData->smean;
  } else {
    std::cout << "Invalid model choice in Nested_SRoI" << std::endl;
  }
  int Nobs = Xi.size();

  // choose dose group closest to BMD
  double diff = DBL_MAX;
  for (int i = 0; i < ngrp; i++) {
    idiff = fabs(bmd - GXi[i]);
    if (idiff < diff) {
      diff = idiff;
      locDose = i;
      closeDose = GXi[i];
    }
  }

  // choose LSC closest to mean LSC
  diff = DBL_MAX;
  for (int i = 0; i < Nobs; i++) {
    if (Xi[i] == closeDose) {
      idiff = fabs(Lsc[i] - meanLSC);
      if (idiff == diff) litSR++;
      if (idiff < diff) {
        litSR = 1;
        diff = idiff;
        closeLSC = Lsc[i];
        locLSC = i;
      }
    }
  }

  // calculate max, min, average SRoI and |SRoI|
  srData->maxSR = SR[locLSC];
  srData->minSR = SR[locLSC];
  srData->avgSR = SR[locLSC];
  srData->maxAbsSR = fabs(SR[locLSC]);
  srData->minAbsSR = fabs(SR[locLSC]);
  srData->avgAbsSR = fabs(SR[locLSC]);

  if (litSR != 1) {
    srData->avgSR = 0;
    srData->avgAbsSR = 0;
    for (int i = locLSC; i <= locLSC + litSR - 1;
         i++) {  // relies on dose groups being sorted by LSC
      if (SR[i] > srData->maxSR) srData->maxSR = SR[i];
      if (SR[i] < srData->minSR) srData->minSR = SR[i];
      if (fabs(SR[i]) > srData->maxAbsSR) srData->maxAbsSR = fabs(SR[i]);
      if (fabs(SR[i]) < srData->minAbsSR) srData->minAbsSR = fabs(SR[i]);
      srData->avgSR += SR[i];
      srData->avgAbsSR += fabs(SR[i]);
    }
    srData->avgSR /= litSR;
    srData->avgAbsSR /= litSR;
  }
}

void Nested_reduced(
    double alpha, struct nestedObjData *objData, struct nestedReducedData *redData
) {
  int ngrp = objData->ngrp;
  std::vector<double> num(ngrp);
  std::vector<double> den(ngrp);
  raoscott(objData, num, den);

  redData->dose = objData->GXi;
  // Quantal_CI requires number pos and number neg
  // after this, den contains the number unaffected (transformed)
  for (int i = 0; i < ngrp; i++) den[i] -= num[i];
  double conf = 1 - alpha;
  Quantal_CI(num, den, conf, redData);
}

void Quantal_CI(
    std::vector<double> &Yp, std::vector<double> &Yn, double conf, struct nestedReducedData *redData
) {
  double n, phat;
  double p = 1.0 - (1.0 - conf) / 2.0;
  double sigma = 1.0;
  double cc = gsl_cdf_gaussian_Pinv(p, sigma);
  double cc2 = cc * cc;
  int Nobs = Yp.size();

  for (int i = 0; i < Nobs; i++) {
    n = Yp[i] + Yn[i];
    redData->propAffect[i] = phat = Yp[i] / n;
    redData->lowerConf[i] =
        (2 * Yp[i] + cc2 - 1.0) - cc * sqrt(cc2 - (2.0 + 1.0 / n) + 4.0 * phat * (Yn[i] + 1.0));
    redData->lowerConf[i] /= 2.0 * (n + cc2);
    redData->upperConf[i] =
        (2 * Yp[i] + cc2 + 1.0) + cc * sqrt(cc2 + (2.0 - 1.0 / n) + 4.0 * phat * (Yn[i] - 1.0));
    redData->upperConf[i] /= 2.0 * (n + cc2);
  }
}

void raoscott(struct nestedObjData *objData, std::vector<double> &num, std::vector<double> &den) {
  int ngrp = objData->ngrp;
  int Nobs = objData->Xi.size();
  std::vector<int> Xg = objData->Xg;
  std::vector<double> Yp = objData->Yp;
  std::vector<double> Yn = objData->Yn;
  double sumnum, sumden, sumsq, phat, rij, vi, di;
  int grpsize;

  for (int j = 1; j <= ngrp; j++) {
    sumnum = sumden = 0.0;
    for (int i = 0; i < Nobs; i++) {
      if (j == Xg[i]) {
        sumnum += Yp[i];
        sumden += (Yp[i] + Yn[i]);
      }
    }
    phat = sumnum / sumden;
    sumsq = 0;
    grpsize = 0;
    for (int i = 0; i < Nobs; i++) {
      if (j == Xg[i]) {
        grpsize++;
        rij = Yp[i] - phat * (Yp[i] + Yn[i]);
        sumsq += rij * rij;
      }
    }
    vi = grpsize * sumsq / ((grpsize - 1) * sumden * sumden);
    if (phat > 0 && phat < 1) {
      di = sumden * vi / (phat * (1.0 - phat));
    } else {
      di = 1.0;
    }
    num[j - 1] = sumnum / di;
    den[j - 1] = sumden / di;
  }
}

void Nested_GOF(
    const std::vector<double> &parms, struct nestedObjData *objData,
    struct nestedLitterData *litterData, const std::vector<int> &grpSize
) {
  std::vector<double> Yp = objData->Yp;
  std::vector<double> Yn = objData->Yn;
  std::vector<double> Ls = objData->Ls;
  std::vector<double> Lsc = objData->Lsc;
  std::vector<double> Xi = objData->Xi;
  std::vector<int> Xg = objData->Xg;
  enum nested_model model = objData->model;
  int ngrp = objData->ngrp;
  int Nobs = Yp.size();
  int nparm = parms.size();
  std::vector<double> Ep(Nobs);
  std::vector<double> phi(ngrp);  // phi parms for each group
  std::vector<double> Ysum(Nobs);
  std::vector<double> Ypp(Nobs);
  std::vector<double> Var(Nobs);
  std::vector<double> SR(Nobs);

  // assumes PHI_START = 5
  for (int i = 1; i <= ngrp; i++) {
    phi[i - 1] = parms[4 + i];
  }

  // Predict
  if (model == nlogistic) {
    Nlogist_Predict(parms, objData, Ep);
  } else if (model == nctr) {
    NCTR_Predict(parms, objData, Ep);
  } else {
    std::cout << "Error in Nested_GOF: invalid model specification" << std::endl;
  }

  // replace objData with sorted values
  objData->Ls = Ls;
  objData->Lsc = Lsc;
  objData->Yp = Yp;
  objData->Yn = Yn;
  for (int i = 0; i < Nobs; i++) {
    Ysum[i] = Yp[i] + Yn[i];
    Ypp[i] = Ep[i] * Ysum[i];
    Var[i] = Ysum[i] * Ep[i] * ((1 - Ep[i]) * (1.0 + (Ysum[i] - 1.0) * phi[Xg[i] - 1]));
  }

  // compute the goodness of fit test for litter data
  double gfit = 0.0;
  for (int i = 0; i < Nobs; i++) {
    if (Var[i] > 0) {
      SR[i] = Var[i] > 0 ? (Yp[i] - Ypp[i]) / sqrt(Var[i]) : 0;
      gfit += SR[i] * SR[i];
    }
  }
  litterData->chiSq = gfit;

  for (int i = 0; i < Nobs; i++) {
    litterData->dose[i] = Xi[i];
    litterData->LSC[i] = Lsc[i];
    litterData->estProb[i] = Ep[i];
    litterData->litterSize[i] = Ysum[i];
    litterData->expected[i] = Ypp[i];
    litterData->observed[i] = Yp[i];
    litterData->SR[i] = (Var[i] > 0 ? (Yp[i] - Ypp[i]) / sqrt(Var[i]) : 0);
  }
}

void SortNestedData(
    const std::vector<int> &grpSize, std::vector<double> &Xi, std::vector<double> &Ls,
    std::vector<double> &Yp, std::vector<double> &Yn, std::vector<double> &Lsc, bool sortByLsc
) {
  // sorts nested data by Xi -> Ls(or Lsc) -> Yp
  std::cout << std::boolalpha;

  int ngrp = grpSize.size();
  int Nobs = Xi.size();

  std::vector<double> origXi = Xi;
  std::vector<double> origLs = Ls;
  std::vector<double> origYp = Yp;
  std::vector<double> origYn = Yn;
  std::vector<double> origLsc = Lsc;

  std::vector<double> newXi(Nobs);
  std::vector<double> newLs(Nobs);
  std::vector<double> newYp(Nobs);
  std::vector<double> newYn(Nobs);
  std::vector<double> newLsc(Nobs);

  // first pull out each dose group, then sort each dose group, then combine back
  int grpStart = 0;
  for (int i = 0; i < ngrp; i++) {
    int thisGrpSize = grpSize[i];

    std::vector<std::vector<double>> sortV;
    for (int j = grpStart; j < grpStart + thisGrpSize; j++) {
      std::vector<double> tmp;
      tmp.push_back(origXi[j]);
      tmp.push_back(origLs[j]);
      tmp.push_back(origYp[j]);
      tmp.push_back(origYn[j]);
      tmp.push_back(origLsc[j]);
      sortV.push_back(tmp);
    }
    // first sort the grouped vector by the 3rd vector Yp
    // then sort the grouped vector by 2nd vector Ls or 5th vector Lsc
    // then sort the grouped vector by 1st vector Xi
    std::sort(
        sortV.begin(), sortV.end(),
        [](const std::vector<double> &a, const std::vector<double> &b) { return a[2] < b[2]; }
    );
    if (sortByLsc) {
      std::sort(
          sortV.begin(), sortV.end(),
          [](const std::vector<double> &a, const std::vector<double> &b) { return a[4] < b[4]; }
      );
    } else {
      std::sort(
          sortV.begin(), sortV.end(),
          [](const std::vector<double> &a, const std::vector<double> &b) { return a[1] < b[1]; }
      );
    }

    // insert into new vector
    for (int i = grpStart; i < grpStart + thisGrpSize; i++) {
      newXi[i] = sortV[i - grpStart][0];
      newLs[i] = sortV[i - grpStart][1];
      newYp[i] = sortV[i - grpStart][2];
      newYn[i] = sortV[i - grpStart][3];
      newLsc[i] = sortV[i - grpStart][4];
    }

    grpStart += grpSize[i];  // set grpStart index for next group
  }

  // replace original with sorted
  Xi = newXi;
  Ls = newLs;
  Yp = newYp;
  Yn = newYn;
  Lsc = newLsc;
}

void Nlogist_Predict(
    const std::vector<double> &parms, struct nestedObjData *objData, std::vector<double> &P
) {
  std::vector<double> Xi = objData->Xi;
  std::vector<double> Lsc = objData->Lsc;

  double bkg;
  int Nobs = Xi.size();
  for (int i = 0; i < Nobs; i++) {
    bkg = parms[0] + parms[2] * Lsc[i];
    if (Xi[i] <= 0.0) {
      P[i] = bkg;
    } else {
      P[i] =
          bkg + (1.0 - bkg) / (1.0 + exp(-(parms[1] + parms[3] * Lsc[i] + parms[4] * log(Xi[i]))));
    }
  }
}

void NCTR_Predict(
    const std::vector<double> &parms, struct nestedObjData *objData, std::vector<double> &P
) {
  std::vector<double> Xi = objData->Xi;
  std::vector<double> Lsc = objData->Lsc;
  double smean = objData->smean;
  double bkg;
  int Nobs = Xi.size();
  for (int i = 0; i < Nobs; i++) {
    bkg = parms[0] + parms[2] * (Lsc[i] - smean);
    if (Xi[i] <= 0.0) {
      P[i] = 1 - exp(-1 * bkg);
    } else {
      P[i] = 1 - exp(-1 * bkg - (parms[1] + parms[3] * (Lsc[i] - smean)) * pow(Xi[i], parms[4]));
    }
  }
}

void NCTR_vcv(
    std::vector<double> &p, std::vector<bool> &bounded, struct nestedObjData *objData,
    std::vector<std::vector<double>> &vcv
) {
  double tmp;
  std::vector<bool> Spec = objData->Spec;
  objData->isBMDL = false;

  double xmax = 0.0;
  for (size_t i = 0; i < objData->Xi.size(); i++) {
    if (objData->Xi[i] > xmax) xmax = objData->Xi[i];
  }
  if (xmax <= 0.0) xmax = 1.0;

  std::vector<double> ptemp = p;
  // keep ptemp[5..nparm-1] in external phi form to match NCTR_grad
  if (!Spec[0] && ptemp[0] == 0.0) {
    ptemp[2] = (ptemp[0] > 0.0) ? (ptemp[2] / ptemp[0]) : 0.0;
  }
  if (!Spec[1] && ptemp[1] == 0.0) {
    ptemp[3] = (ptemp[1] > 0.0) ? (ptemp[3] / ptemp[1]) : 0.0;
  }
  if (!Spec[1]) {
    ptemp[1] = ptemp[1] * pow(xmax, ptemp[4]);  // scale beta by xmax^rho to match NCTR_probs
  }

  // Get a value of h for each parameter
  double hrat = pow(1.0e-16, 0.333333);
  std::vector<double> h(p.size());
  std::vector<double> gradp(p.size());
  std::vector<double> gradm(p.size());

  for (int i = 0; i < ptemp.size(); i++) {
    if (fabs(ptemp[i]) > 1.0e-7) {
      h[i] = hrat * fabs(ptemp[i]);
      tmp = ptemp[i] + h[i];
      h[i] = tmp - ptemp[i];
    } else {
      h[i] = hrat;
    }
  }

  std::vector<double> saveParms = ptemp;
  for (size_t i = 0; i < ptemp.size(); i++) {
    if (i > 0) saveParms[i - 1] = ptemp[i - 1];
    if (!Spec[i]) {
      saveParms[i] = ptemp[i] + h[i];
      NCTR_grad(saveParms, objData, gradp);
      saveParms[i] = ptemp[i] - h[i];
      NCTR_grad(saveParms, objData, gradm);
      // Now compute the 2nd derivative
      for (size_t j = 0; j < ptemp.size(); j++) {
        if (!Spec[j]) {
          vcv[i][j] = -(gradp[j] - gradm[j]) / (2.0 * h[i]);
        }
      }
    }
  }
}

void Nlogist_vcv(
    std::vector<double> &p, std::vector<bool> &bounded, struct nestedObjData *objData,
    std::vector<std::vector<double>> &vcv
) {
  double tmp;
  int jvar;

  std::vector<bool> Spec = objData->Spec;
  double smin = objData->smin;
  double smax = objData->smax;
  objData->isBMDL = false;

  std::vector<double> ptemp = p;

  if (Spec[0] == Spec[2] && (smax - smin) > 0.0) {
    double junk1 = ptemp[0];
    double junk3 = ptemp[2];
    ptemp[0] = junk1 + smin * junk3;
    ptemp[2] = junk1 + smax * junk3;
  }

  // Get a value of h for each parameter
  double hrat = pow(1.0e-16, 0.333333);
  std::vector<double> h(p.size());
  std::vector<double> gradp(p.size());
  std::vector<double> gradm(p.size());

  for (int i = 0; i < ptemp.size(); i++) {
    if (fabs(ptemp[i]) > 1.0e-7) {
      h[i] = hrat * fabs(ptemp[i]);
      tmp = ptemp[i] + h[i];
      h[i] = tmp - ptemp[i];  /// WHY????
    } else {
      h[i] = hrat;
    }
  }

  std::vector<double> saveParms = ptemp;
  // int ivar = 0;
  // int nvar = 0;

  for (int i = 0; i < ptemp.size(); i++) {
    if (i > 0) saveParms[i - 1] = ptemp[i - 1];
    if (!Spec[i]) {
      // nvar++;
      saveParms[i] = ptemp[i] + h[i];
      Nlogist_grad(saveParms, objData, gradp);
      saveParms[i] = ptemp[i] - h[i];
      Nlogist_grad(saveParms, objData, gradm);
      // Now compute the 2nd derivative
      // jvar = 0;
      for (int j = 0; j < ptemp.size(); j++) {
        if (!Spec[j]) {
          vcv[i][j] = -(gradp[j] - gradm[j]) / (2.0 * h[i]);
          // jvar++;
        }
      }
    }
    // ivar++;
    // nvar++;
  }
}

// Computes the gradient of the nested logistic likelihood function with respect to the user form
// (external of the parameters.  This is to be used in Nlogist_vcv to compute a finite difference
// approximation to the hessian of the likelihood function.
void Nlogist_grad(
    std::vector<double> &p, struct nestedObjData *objData, std::vector<double> &grad
) {
  int nparm = p.size();
  std::vector<double> pint = p;
  // transform the parameters to "internal" form
  for (int j = 5; j < nparm; j++) {
    pint[j] = pint[j] / (1 - pint[j]);
  }

  Nlogist_g(pint, grad, objData);

  // Nlogist_g returns the gradient of the negative loglikelihood
  for (int i = 0; i < nparm; i++) {
    grad[i] *= -1.0;
  }
}

// Computes the gradient of the NCTR likelihood function with respect to the user form
// (external of the parameters.  This is to be used in NCTR_vcv to compute a finite difference
// approximation to the hessian of the likelihood function.
void NCTR_grad(std::vector<double> &p, struct nestedObjData *objData, std::vector<double> &grad) {
  int nparm = p.size();
  std::vector<double> pint = p;
  // transform the parameters to "internal" form
  for (int j = 5; j < nparm; j++) {
    pint[j] = pint[j] / (1 - pint[j]);
  }

  NCTR_g(pint, grad, objData);

  // NCTR_g returns the gradient of the negative loglikelihood
  for (int i = 0; i < nparm; i++) {
    grad[i] *= -1.0;
  }
}

double opt_nlogistic(std::vector<double> &p, struct nestedObjData *objData) {
  std::vector<bool> Spec = objData->Spec;
  int nparm_prior = objData->prior.size() / 2;

  double minf = 0.0;
  int nparm = p.size();

  std::vector<double> lb(nparm);
  std::vector<double> ub(nparm);
  // alpha (p[0])
  if (Spec[0]) {
    lb[0] = p[0];
    ub[0] = p[0];
  } else {
    lb[0] = objData->prior[0];            // 0.0;
    ub[0] = objData->prior[nparm_prior];  // 1.0;
  }
  // beta (p[1])
  if (Spec[1]) {
    lb[1] = p[1];
    ub[1] = p[1];
  } else {
    lb[1] = objData->prior[1];                //-1.0*DBL_MAX;
    ub[1] = objData->prior[nparm_prior + 1];  // DBL_MAX;
  }
  // theta1 (p[2])
  if (Spec[2]) {
    lb[2] = p[2];
    ub[2] = p[2];
  } else if (Spec[0] == Spec[2]) {
    lb[2] = objData->prior[2];                // 0.0;
    ub[2] = objData->prior[nparm_prior + 2];  // 1.0;
  } else {
    // alpha is fixed p[0]; ensure 0 <= p[0] + theta1 * Ls[i] <=1 across all [smin, smax]
    double t1_lb = -DBL_MAX;
    double t1_ub = DBL_MAX;
    if (objData->smax > 0.0) {
      t1_lb = std::max(t1_lb, -p[0] / objData->smax);
      t1_ub = std::min(t1_ub, (1.0 - p[0]) / objData->smax);
    }
    if (objData->smin < 0.0) {
      t1_lb = std::max(t1_lb, (1.0 - p[0]) / objData->smin);
      t1_ub = std::min(t1_ub, -p[0] / objData->smin);
    }
    lb[2] = (t1_lb > -DBL_MAX) ? t1_lb : 0.0;
    ub[2] = (t1_ub < DBL_MAX) ? t1_ub : 1.0;
  }
  // theta2 (p[3])
  if (Spec[3]) {
    lb[3] = p[3];
    ub[3] = p[3];
  } else {
    lb[3] = objData->prior[3];                //-1.0*DBL_MAX;
    ub[3] = objData->prior[nparm_prior + 3];  // DBL_MAX;
  }
  // rho (p[4])
  if (Spec[4]) {
    lb[4] = p[4];
    ub[4] = p[4];
  } else {
    lb[4] = objData->prior[4];                // 0.0/1.0 (unrestricted/restricted)
    ub[4] = objData->prior[nparm_prior + 4];  // slopeUpperBound;
  }
  // phi(s) (p[5...nparm-1])
  for (int i = 5; i < nparm; i++) {
    if (Spec[i]) {
      lb[i] = p[i];
      ub[i] = p[i];
    } else {
      lb[i] = objData->prior[5];                // 0.0;
      ub[i] = objData->prior[nparm_prior + 5];  // DBL_MAX;
    }
  }

  int result = nlopt::FAILURE;

  nlopt::opt opt(nlopt::LN_AUGLAG, nparm);

  nlopt::opt local_opt(nlopt::LD_LBFGS, nparm);
  nlopt::opt local_opt2(nlopt::LN_SBPLX, nparm);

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

  // Description of optimization problem
  // minimize -log-likelihood
  // inequality constraints
  //	alpha + theta1*rij >=0
  //	alpha + theta1*rij < 1

  // if (Spec[0] == Spec[3]) {
  // Only needed when alpha and theta1 are not reparameterized (Spec[0] != Spec[2])
  // and at least one of the is free
  if (Spec[0] != Spec[2]) {
    opt.add_inequality_constraint(nestedInequalityConstraint, objData, 1e-8);
  }
  bool good_opt = false;
  int opt_iter = 0;

  std::vector<double> init(nparm, 1e-4);
  opt.set_initial_step(init);
  local_opt.set_initial_step(init);

  opt.set_min_objective(objfunc_nlogistic_ll, objData);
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
    for (int i = 0; i < nparm; i++) {
      if (p[i] < lb[i])
        p[i] = lb[i];
      else if (p[i] > ub[i])
        p[i] = ub[i];
    }  // end for

    try {
      result = opt.optimize(p, minf);
      good_opt = true;  // optimization succeded
    } catch (nlopt::roundoff_limited &exec) {
      good_opt = false;
      std::cout << "Round Off Limited" << std::endl;
    } catch (nlopt::forced_stop &exec) {
      good_opt = false;
      std::cout << "Forced Stop" << std::endl;
    } catch (const std::invalid_argument &exc) {
      std::cout << "Invalid Argument" << std::endl;
      good_opt = false;
    } catch (const std::exception &exc) {
      std::cout << "Std Exception" << std::endl;
      good_opt = false;
    } catch (...) {
      std::cout << "Default Exception" << std::endl;
      good_opt = false;
    }

    if (result > 5 || result < 0) {  // Either 5 =
      good_opt = false;
    }
  }

  objData->xlk = -1.0 * minf;

  return result;
}

double opt_nctr(std::vector<double> &p, struct nestedObjData *objData) {
  std::vector<bool> Spec = objData->Spec;
  int nparm_prior = objData->prior.size() / 2;

  double minf = 0.0;
  int nparm = p.size();

  std::vector<double> lb(nparm, 0.0);
  std::vector<double> ub(nparm, 0.0);
  // alpha (p[0])
  if (Spec[0]) {
    lb[0] = p[0];
    ub[0] = p[0];
  } else {
    lb[0] = objData->prior[0];            // 0.0;
    ub[0] = objData->prior[nparm_prior];  // DBL_MAX;
  }
  // beta (p[1])
  if (Spec[1]) {
    lb[1] = p[1];
    ub[1] = p[1];
  } else {
    lb[1] = objData->prior[1];                // 0;
    ub[1] = objData->prior[nparm_prior + 1];  // DBL_MAX;
  }
  // theta1
  // theta1 (p[2])
  if (Spec[2]) {
    lb[2] = p[2];
    ub[2] = p[2];
  } else if (Spec[0] && p[0] == 0.0) {
    // alpha is fixed at 0; theta1 is additive: 0 + theta1 * sij >= 0
    if (objData->smin < 0.0 && objData->smax > 0.0) {
      lb[2] = 0.0;
      ub[2] = 0.0;
    } else if (objData->smax > 0.0) {
      lb[2] = 0.0;
      ub[2] = 1.0 / objData->smax;
    } else if (objData->smin < 0.0) {
      lb[2] = 1.0 / objData->smin;
      ub[2] = 0.0;
    } else {
      // lb[2] = objData->prior[2];
      // ub[2] = objData->prior[nparm_prior + 2];
      lb[2] = 0.0;
      ub[2] = 0.0;
    }
  } else {
    // reparameterized as theta1_int = theta1/alpha; 1+ theta1_int * sij >=0
    if (objData->smax > 0.0) {
      lb[2] = -1.0 / objData->smax;
    } else {
      lb[2] = objData->prior[2];
    }
    if (objData->smin < 0.0) {
      ub[2] = -1.0 / objData->smin;
    } else {
      ub[2] = objData->prior[nparm_prior + 2];
    }
  }
  // theta2 (p[3])
  if (Spec[3]) {
    lb[3] = p[3];
    ub[3] = p[3];
  } else if (Spec[1] && p[1] == 0.0) {
    if (objData->smin < 0.0 && objData->smax > 0.0) {
      lb[3] = 0.0;
      ub[3] = 0.0;
    } else if (objData->smax > 0.0) {
      lb[3] = 0.0;
      ub[3] = 1.0 / objData->smax;
    } else if (objData->smin < 0.0) {
      lb[3] = 1.0 / objData->smin;
      ub[3] = 0.0;
    } else {
      lb[3] = 0.0;
      ub[3] = 0.0;
    }
  } else {
    if (objData->smax > 0.0) {
      lb[3] = -1.0 / objData->smax;
    } else {
      lb[3] = objData->prior[3];
    }
    if (objData->smin < 0.0) {
      ub[3] = -1.0 / objData->smin;
    } else {
      ub[3] = objData->prior[nparm_prior + 3];
    }
  }

  // rho (p[4])
  if (Spec[4]) {
    lb[4] = p[4];
    ub[4] = p[4];
  } else {
    lb[4] = objData->prior[4];                // 0.0/1.0 (unrestricted/restricted)
    ub[4] = objData->prior[nparm_prior + 4];  // slopeUpperBound;
  }
  // phi(s)
  for (int i = 5; i < nparm; i++) {
    if (Spec[i]) {
      lb[i] = p[i];
      ub[i] = p[i];
    } else {
      lb[i] = objData->prior[5];
      ub[i] = objData->prior[nparm_prior + 5];  // DBL_MAX;
    }
  }

  int result = nlopt::FAILURE;

  nlopt::opt opt(nlopt::LN_AUGLAG, nparm);

  nlopt::opt local_opt(nlopt::LD_LBFGS, nparm);
  nlopt::opt local_opt2(nlopt::LN_SBPLX, nparm);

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

  // Description of optimization problem
  // minimize -log-likelihood
  // inequality constraints
  //	alpha + theta1*rij >=0
  //	alpha + theta1*rij < 1

  bool good_opt = false;
  int opt_iter = 0;

  std::vector<double> init(nparm, 1e-4);
  opt.set_initial_step(init);
  local_opt.set_initial_step(init);

  opt.set_min_objective(objfunc_nctr_ll, objData);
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
    for (int i = 0; i < nparm; i++) {
      if (p[i] < lb[i])
        p[i] = lb[i];
      else if (p[i] > ub[i])
        p[i] = ub[i];
    }  // end for

    try {
      result = opt.optimize(p, minf);
      good_opt = true;  // optimization succeded
    } catch (nlopt::roundoff_limited &exec) {
      good_opt = false;
      std::cout << "Round Off Limited" << std::endl;
    } catch (nlopt::forced_stop &exec) {
      good_opt = false;
      std::cout << "Forced Stop" << std::endl;
    } catch (const std::invalid_argument &exc) {
      std::cout << "Invalid Argument" << std::endl;
      good_opt = false;
    } catch (const std::exception &exc) {
      std::cout << "Std Exception" << std::endl;
      good_opt = false;
    } catch (...) {
      std::cout << "Default Exception" << std::endl;
      good_opt = false;
    }

    if (result > 5 || result < 0) {  // Either 5 =
      good_opt = false;
    }
  }
  objData->xlk = -1.0 * minf;

  return result;
}

void probability_inrange(double *ex) {
  if (*ex < 1.0e-7) *ex = 1.0e-7;
  if (*ex > 0.9999999) *ex = 0.9999999;
}

double objfunc_nlogistic_ll(const std::vector<double> &p, std::vector<double> &grad, void *data) {
  nestedObjData *objData = reinterpret_cast<nestedObjData *>(data);
  // from data struct
  std::vector<double> Ls = objData->Ls;
  std::vector<double> Xi = objData->Xi;
  std::vector<int> Xg = objData->Xg;
  std::vector<double> Yp = objData->Yp;
  std::vector<double> Yn = objData->Yn;
  double smax = objData->smax;
  double smin = objData->smin;
  bool isBMDL = objData->isBMDL;
  double D = objData->tD;
  double sijfixed = objData->sijfixed;
  int riskType = objData->riskType;
  double BMR = objData->BMR;

  if (!grad.empty()) {
    Nlogist_g(p, grad, objData);
  }

  // negative log-likelihood calc
  double loglike = Nlogist_lk(p, objData);

  return loglike;
}

double objfunc_nctr_ll(const std::vector<double> &p, std::vector<double> &grad, void *data) {
  nestedObjData *objData = reinterpret_cast<nestedObjData *>(data);
  // from data struct
  std::vector<double> Ls = objData->Ls;
  std::vector<double> Xi = objData->Xi;
  std::vector<int> Xg = objData->Xg;
  std::vector<double> Yp = objData->Yp;
  std::vector<double> Yn = objData->Yn;
  double smax = objData->smax;
  double smin = objData->smin;
  bool isBMDL = objData->isBMDL;
  double D = objData->tD;
  double sijfixed = objData->sijfixed;
  int riskType = objData->riskType;
  double BMR = objData->BMR;

  if (!grad.empty()) {
    NCTR_g(p, grad, objData);
  }

  // negative log-likelihood calc
  double loglike = NCTR_lk(p, objData);

  return loglike;
}

double nestedInequalityConstraint(
    const std::vector<double> &x, std::vector<double> &grad, void *data
) {
  // alpha + theta1 * sijfixed > = 0
  nestedObjData *objData = reinterpret_cast<nestedObjData *>(data);
  double sijfixed = objData->sijfixed;

  if (!grad.empty()) {
    for (size_t i = 0; i < grad.size(); i++) {
      grad[i] = 0.0;
    }
    // grad[0] = -1.0 * x[2];
    // grad[2] = -1.0 * x[0];
    grad[0] = -1.0;             // * x[2];
    grad[2] = -1.0 * sijfixed;  // x[0];
  }

  double constraint = -1.0 * (x[0] + x[2] * sijfixed);
  return constraint;
}

// Used to comput the log-likelihood for NCTR model
double NCTR_lk(std::vector<double> p, struct nestedObjData *objData) {
  std::vector<double> Yp = objData->Yp;
  std::vector<double> Yn = objData->Yn;
  std::vector<int> Xg = objData->Xg;

  int Nobs = Yp.size();
  int nparms = p.size();
  std::vector<double> probs(Nobs);
  std::vector<std::vector<double>> gradij(Nobs, std::vector<double>(5));

  bool compgrad = false;
  NCTR_probs(probs, p, compgrad, gradij, objData);

  double tm, tm1, tm2, tm3;
  int plus4, j;
  double xlk = 0.0;
  for (int i = 0; i < Nobs; i++) {
    tm1 = 0.0;
    tm2 = 0.0;
    tm3 = 0.0;
    plus4 = 4 + Xg[i];
    j = (int)Yp[i];
    if (probs[i] < CloseToZero && j > 0) {
      tm1 -= 40.0;
    } else {
      for (int k = 1; k <= j; k++) {
        tm = probs[i] + (k - 1) * p[plus4];
        if (tm < CloseToZero) {
          tm1 += (std::numeric_limits<double>::max)();
        } else {
          tm1 += log(tm);
        }
      }
    }
    j = (int)Yn[i];
    if (probs[i] >= 1.0 && j > 0) {
      tm2 -= 40.0;
    } else {
      for (int k = 1; k <= j; k++) {
        tm = 1.0 - probs[i] + (k - 1) * p[plus4];
        if (tm < CloseToZero) {
          tm2 += (std::numeric_limits<double>::max)();
        } else {
          tm2 += log(tm);
        }
      }
    }
    j = (int)(Yn[i] + Yp[i]);
    for (int k = 1; k <= j; k++) {
      tm = 1.0 + (k - 1) * p[plus4];
      if (tm < CloseToZero) {
        tm3 += (std::numeric_limits<double>::max)();
      } else {
        tm3 += log(tm);
      }
    }
    xlk += (tm1 + tm2 - tm3);
  }

  // returns negative log likelihood
  return -1.0 * xlk;
}

// Used to comput the log-likelihood for Nlogistic model
double Nlogist_lk(std::vector<double> p, struct nestedObjData *objData) {
  std::vector<double> Yp = objData->Yp;
  std::vector<double> Yn = objData->Yn;
  std::vector<int> Xg = objData->Xg;

  int Nobs = Yp.size();
  int nparms = p.size();
  std::vector<double> probs(Nobs);
  std::vector<std::vector<double>> gradij(Nobs, std::vector<double>(5));

  bool compgrad = false;
  Nlogist_probs(probs, p, compgrad, gradij, objData);

  double tm, tm1, tm2, tm3;
  int plus4, j;
  double xlk = 0.0;
  for (int i = 0; i < Nobs; i++) {
    tm1 = 0.0;
    tm2 = 0.0;
    tm3 = 0.0;
    plus4 = 4 + Xg[i];
    j = (int)Yp[i];
    if (probs[i] < CloseToZero && j > 0) {
      tm1 -= 40.0;
    } else {
      for (int k = 1; k <= j; k++) {
        tm = probs[i] + (k - 1) * p[plus4];
        tm1 += log(tm);
      }
    }
    j = (int)Yn[i];
    if (probs[i] >= 1.0 && j > 0) {
      tm2 -= 40.0;
    } else {
      for (int k = 1; k <= j; k++) {
        tm = 1.0 - probs[i] + (k - 1) * p[plus4];
        tm2 += log(tm);
      }
    }
    j = (int)(Yn[i] + Yp[i]);
    for (int k = 1; k <= j; k++) {
      tm = 1.0 + (k - 1) * p[plus4];
      tm3 += log(tm);
    }
    xlk += (tm1 + tm2 - tm3);
  }

  // returns negative log likelihood
  return -1.0 * xlk;
}

// Used to compute the gradients for NCTR_model.  Parameters are in "internal" transformed form.
double NCTR_g(std::vector<double> p, std::vector<double> &g, struct nestedObjData *objData) {
  std::vector<double> Yp = objData->Yp;
  std::vector<double> Yn = objData->Yn;
  std::vector<int> Xg = objData->Xg;
  std::vector<bool> Spec = objData->Spec;

  int Nobs = Yp.size();
  int nparm = p.size();
  std::vector<double> probs(Nobs);
  std::vector<std::vector<double>> gradij(Nobs, std::vector<double>(5));
  double ex, tm, tm1, tm2, tm3, tm1a, tm2a, tm3a, tm12;
  int plus5, j;
  std::vector<double> tmp_g(nparm);
  std::vector<double> dd(nparm);

  bool compgrad = true;
  NCTR_probs(probs, p, compgrad, gradij, objData);

  // initial tmp g[j]'s
  for (int i = 0; i < nparm; i++) {
    tmp_g[i] = 0.0;
  }
  for (int i = 0; i < Nobs; i++) {
    ex = probs[i];

    // compute first partial derivatives
    tm1 = tm2 = tm3 = 0.0;
    tm1a = tm2a = tm3a = 0.0;
    for (int j = 5; j < nparm; j++) {
      dd[j] = 0.0;
    }
    plus5 = 4 + Xg[i];
    j = (int)Yp[i];
    if (ex > 0.0) {
      for (int k = 1; k <= j; k++) {
        tm = ex + (k - 1) * p[plus5];
        tm1 += 1.0 / tm;
        tm1a += (1.0 / tm) * (k - 1);
      }
    }
    j = (int)Yn[i];
    if (ex < 1.0) {
      for (int k = 1; k <= j; k++) {
        tm = 1.0 - ex + (k - 1) * p[plus5];
        tm2 += 1.0 / tm;
        tm2a += (1.0 / tm) * (k - 1);
      }
    }
    j = (int)(Yn[i] + Yp[i]);
    for (int k = 1; k <= j; k++) {
      tm = 1.0 + (k - 1) * p[plus5];
      if (tm == 0.0) tm = 0.000001;
      tm3 += 1.0 / tm;
      tm3a += (1.0 / tm) * (k - 1);
    }
    tm12 = (tm1 - tm2);
    for (int j = 0; j < 5; j++) {
      dd[j] = gradij[i][j] * tm12;
    }
    dd[plus5] = (tm1a + tm2a - tm3a);
    for (int j = 0; j < nparm; j++) {
      tmp_g[j] -= dd[j];
    }
  }
  // end of 1st partial derivative
  g = tmp_g;
  for (int j = 0; j < nparm; j++) {
    if (Spec[j]) {
      g[j] = 0.0;
    }
  }

  return 0;
}

// Used to compute the gradients for Nlogist_model.  Parameters are in "internal" transformed form.
double Nlogist_g(std::vector<double> p, std::vector<double> &g, struct nestedObjData *objData) {
  std::vector<double> Yp = objData->Yp;
  std::vector<double> Yn = objData->Yn;
  std::vector<int> Xg = objData->Xg;
  std::vector<bool> Spec = objData->Spec;

  int Nobs = Yp.size();
  int nparm = p.size();
  std::vector<double> probs(Nobs);
  std::vector<std::vector<double>> gradij(Nobs, std::vector<double>(5));
  double ex, tm, tm1, tm2, tm3, tm1a, tm2a, tm3a, tm12;
  int plus5, j;
  std::vector<double> tmp_g(nparm);
  std::vector<double> dd(nparm);

  bool compgrad = true;
  Nlogist_probs(probs, p, compgrad, gradij, objData);

  // initial tmp g[j]'s
  for (int i = 0; i < nparm; i++) {
    tmp_g[i] = 0.0;
  }
  for (int i = 0; i < Nobs; i++) {
    ex = probs[i];

    // compute first partial derivatives
    tm1 = tm2 = tm3 = 0.0;
    tm1a = tm2a = tm3a = 0.0;
    for (int j = 5; j < nparm; j++) {
      dd[j] = 0.0;
    }
    plus5 = 4 + Xg[i];
    j = (int)Yp[i];
    if (ex > 0.0) {
      for (int k = 1; k <= j; k++) {
        tm = ex + (k - 1) * p[plus5];
        tm1 += 1.0 / tm;
        tm1a += (1.0 / tm) * (k - 1);
      }
    }
    j = (int)Yn[i];
    if (ex < 1.0) {
      for (int k = 1; k <= j; k++) {
        tm = 1.0 - ex + (k - 1) * p[plus5];
        tm2 += 1.0 / tm;
        tm2a += (1.0 / tm) * (k - 1);
      }
    }
    j = (int)(Yn[i] + Yp[i]);
    for (int k = 1; k <= j; k++) {
      tm = 1.0 + (k - 1) * p[plus5];
      if (tm == 0.0) tm = 0.000001;
      tm3 += 1.0 / tm;
      tm3a += (1.0 / tm) * (k - 1);
    }
    tm12 = (tm1 - tm2);
    for (int j = 0; j < 5; j++) {
      dd[j] = gradij[i][j] * tm12;
    }
    dd[plus5] = (tm1a + tm2a - tm3a);
    for (int j = 0; j < nparm; j++) {
      tmp_g[j] -= dd[j];
    }
  }
  // end of 1st partial derivative
  g = tmp_g;
  for (int j = 0; j < nparm; j++) {
    if (Spec[j]) {
      g[j] = 0.0;
    }
  }

  return 0;
}

void NCTR_probs(
    std::vector<double> &probs, const std::vector<double> &p, bool compgrad,
    std::vector<std::vector<double>> &gradij, struct nestedObjData *objData
) {
  bool isBMDL = objData->isBMDL;
  double smean = objData->smean;
  std::vector<double> Ls = objData->Ls;
  std::vector<double> Lsc = objData->Lsc;
  std::vector<double> Xi = objData->Xi;
  double sijfixed = objData->sijfixed;
  int riskType = objData->riskType;
  double BMR = objData->BMR;
  double tD = objData->tD;
  std::vector<bool> Spec = objData->Spec;

  double ex, ex1, ex2, ex3, ex4, pwx, lamb, ck;
  double xmax = 0.0;
  int Nobs = Xi.size();

  for (int i = 0; i < Nobs; i++) {
    if (Xi[i] > xmax) xmax = Xi[i];
  }
  if (xmax > 0.0) {
    for (int i = 0; i < Nobs; i++) {
      Xi[i] /= xmax;
    }
  }
  std::vector<double> pint = p;

  std::vector<double> sij(Lsc.size(), 0.0);
  for (size_t i = 0; i < Lsc.size(); i++) {
    sij[i] = Lsc[i] - smean;
  }

  bool alphaFixedZero = (Spec[0] && pint[0] == 0.0);
  lamb = alphaFixedZero ? exp(pint[2] * sijfixed) : exp(pint[0] * (1.0 + pint[2] * sijfixed));

  if (isBMDL) {
    if (riskType == 1) {  // Extra
      pint[1] = -log(1 - BMR) / (1 + pint[3] * sijfixed) / pow(tD, pint[4]);
    } else {  // Added: keep 1.0-BMR * lamb >= 1e-12 so log(...) cannot produce NaN
      if (BMR * lamb > 1.0 - 1e-12) {
        lamb = (1.0 - 1e-12) / BMR;
      }
      pint[1] = -log(1 - BMR * lamb) / (1 + pint[3] * sijfixed) / pow(tD, pint[4]);
    }
  }

  for (int i = 0; i < Nobs; i++) {
    if (Xi[i] > 0) {
      pwx = pow(Xi[i], pint[4]);
    } else {
      pwx = 0.0;
    }
    ex1 = alphaFixedZero ? (pint[2] * sij[i]) : (pint[0] * (1 + pint[2] * sij[i]));
    ex2 = pint[1] * (1 + pint[3] * sij[i]);
    ex = 1.0 - exp(-1.0 * (ex1 + (ex2 * pwx)));

    probability_inrange(&ex);
    probs[i] = ex;

    if (compgrad) {
      if (riskType == 1) {  // Extra
        ck = -1.0 * log(1 - BMR);
      } else {  // Added
        ck = -1.0 * log((1.0 - BMR * lamb));
      }

      if (isBMDL) {
        ex3 = (1.0 - ex);
        if (riskType == 1) {
          ex4 = 0.0;
        } else {
          ex4 = pow(tD, -pint[4]) * (lamb * BMR * (1 + pint[2] * sijfixed) /
                                     ((1 - lamb * BMR) * (1.0 + pint[3] * sijfixed)));
        }
        gradij[i][1] = (ex3 * (1 + pint[3] * sij[i]) * pwx);
        gradij[i][0] = alphaFixedZero ? 0.0 : (ex3 * (1.0 + pint[2] * sij[i]) + gradij[i][1] * ex4);
        if (alphaFixedZero) {
          double ex4_t1 =
              (riskType == 1)
                  ? 0.0
                  : pow(tD, -pint[4]) *
                        (lamb * BMR * sijfixed / ((1.0 - lamb * BMR) * (1.0 + pint[3] * sijfixed)));
          gradij[i][2] = ex3 * sij[i] + gradij[i][1] * ex4_t1;
        } else {
          gradij[i][2] = ex3 * pint[0] * sij[i] + gradij[i][1] * ex4 * pint[0] * sijfixed;
        }
        gradij[i][3] =
            (ex3 * pint[1] * sij[i] * pwx - gradij[i][1] * ck * pow(tD, -pint[4]) * sijfixed /
                                                (1 + pint[3] * sijfixed) /
                                                (1 + pint[3] * sijfixed));
        if (Xi[i] > 0.0) {
          gradij[i][4] =
              (ex3 * ex2 * log(Xi[i]) * pwx -
               gradij[i][1] * ck / (1 + pint[3] * sijfixed) * log(tD) * pow(tD, -pint[4]));
        } else {
          gradij[i][4] =
              0.0 - gradij[i][1] * ck / (1 + pint[3] * sijfixed) * log(tD) * pow(tD, -pint[4]);
        }
      } else {
        ex3 = (1.0 - ex);
        gradij[i][0] = alphaFixedZero ? 0.0 : ex3 * (1 + pint[2] * sij[i]);
        gradij[i][1] = ex3 * (1 + pint[3] * sij[i]) * pwx;
        gradij[i][2] = alphaFixedZero ? (ex3 * sij[i]) : ex3 * sij[i] * pint[0];
        gradij[i][3] = ex3 * sij[i] * pint[1] * pwx;
        if (Xi[i] > 0) {
          gradij[i][4] = ex3 * ex2 * log(Xi[i]) * pwx;
        } else {
          gradij[i][4] = 0.0;
        }
      }
    }
  }
}

void Nlogist_probs(
    std::vector<double> &probs, const std::vector<double> &p, bool compgrad,
    std::vector<std::vector<double>> &gradij, struct nestedObjData *objData
) {
  bool isBMDL = objData->isBMDL;
  double smax = objData->smax;
  double smin = objData->smin;
  std::vector<double> Ls = objData->Ls;
  std::vector<double> Lsc = objData->Lsc;
  std::vector<double> Xi = objData->Xi;
  double sijfixed = objData->sijfixed;
  int riskType = objData->riskType;
  double BMR = objData->BMR;
  double tD = objData->tD;
  std::vector<bool> Spec = objData->Spec;

  int Nobs = Xi.size();
  std::vector<double> pint = p;

  double sdif = smax - smin;
  double spij = 0.0;
  double smij = 0.0;
  double lamb = 0.0;
  double ck = 0.0;

  if (Spec[0] == Spec[2] && sdif > 0.0) {
    spij = (smax - sijfixed) / sdif;
    smij = (sijfixed - smin) / sdif;
    lamb = spij * pint[0] + smij * pint[2];
  } else {
    lamb = pint[0] + sijfixed * pint[2];
  }

  if (isBMDL) {
    if (riskType == 1) {  // extra risk
      ck = log(BMR / (1.0 - BMR));
    } else {  // added risk.  keep lamb strictly below 1.0-BMR so log(...) cannot produce NaN
      if (lamb > 1.0 - BMR - 1e-12) {
        lamb = 1.0 - BMR - 1e-12;
      } else if (lamb < 0.0) {
        lamb = 0.0;
      }
      ck = log(BMR / (1.0 - lamb - BMR));
    }
    if (tD > 0.0) {
      pint[1] = ck - pint[3] * sijfixed - pint[4] * log(tD);
    }
  }

  for (int i = 0; i < Nobs; i++) {
    double ex = 0.0;
    if (Spec[0] == Spec[2] && sdif > 0.0) {
      double sp_i = (smax - Lsc[i]) / sdif;
      double sm_i = (Lsc[i] - smin) / sdif;
      ex = sp_i * pint[0] + sm_i * pint[2];
    } else {
      ex = pint[0] + Lsc[i] * pint[2];
    }
    probability_inrange(&ex);

    double lpart = 0.0;
    if (Xi[i] > 0.0) {
      double dpart = pint[1] + pint[3] * Lsc[i] + pint[4] * log(Xi[i]);
      if (dpart > 700.0) {
        lpart = 1.0;
      } else if (dpart < -700.0) {
        lpart = 0.0;
      } else {
        lpart = 1.0 / (1.0 + exp(-dpart));
      }
    }

    double prob = ex + (1.0 - ex) * lpart;
    probability_inrange(&prob);
    probs[i] = prob;

    if (compgrad) {
      double dldeta = (1.0 - ex) * lpart * (1.0 - lpart);
      double dlamb_dp0 = 0.0;
      double dlamb_dp2 = 0.0;
      double dex_dp0 = 0.0;
      double dex_dp2 = 0.0;

      if (Spec[0] == Spec[2] && sdif > 0.0) {
        dex_dp0 = (smax - Lsc[i]) / sdif;
        dex_dp2 = (Lsc[i] - smin) / sdif;
        dlamb_dp0 = spij;
        dlamb_dp2 = smij;
      } else {
        dex_dp0 = 1.0;
        dex_dp2 = Lsc[i];
        dlamb_dp0 = 1.0;
        dlamb_dp2 = sijfixed;
      }

      double dck_dlamb = 0.0;
      if (isBMDL && riskType != 1) {
        double denom = 1.0 - lamb - BMR;
        if (denom < 1e-12) denom = 1e-12;
        dck_dlamb = 1.0 / denom;
      }

      gradij[i][0] = (1.0 - lpart) * dex_dp0 + (isBMDL ? (dldeta * dck_dlamb * dlamb_dp0) : 0.0);
      gradij[i][1] = isBMDL ? 0.0 : dldeta;
      gradij[i][2] = (1.0 - lpart) * dex_dp2 + (isBMDL ? (dldeta * dck_dlamb * dlamb_dp2) : 0.0);
      gradij[i][3] = isBMDL ? (dldeta * (Lsc[i] - sijfixed)) : (dldeta * Lsc[i]);
      if (Xi[i] > 0.0) {
        gradij[i][4] = isBMDL ? (dldeta * (log(Xi[i]) - log(tD))) : (dldeta * log(Xi[i]));
      } else {
        gradij[i][4] = 0.0;
      }
    }
  }
}

void Nctr_BMD(
    struct python_nested_analysis *pyAnal, struct python_nested_result *pyRes, double smin,
    double smax, double sijfixed, double xmax, struct nestedObjData *objData
) {
  std::vector<double> p = pyRes->parms;
  std::vector<bool> Spec = objData->Spec;
  int nparm = p.size();
  double BMR = pyAnal->BMR;
  int riskType = pyAnal->BMD_type;
  double ck;
  double CL = 1.0 - pyAnal->alpha;

  // If ML is the value of the maximized log-likelihood, then ML - LR is the value log-likehood at
  // the BMDL or BMDU
  if (CL < 0.5) {
    objData->LR = QCHISQ(1.0 - 2 * CL, 1) / 2.0;
  } else {
    objData->LR = QCHISQ(2 * CL - 1.0, 1) / 2.0;
  }

  std::vector<double> pint = p;

  // transform parameters into "internal" form
  for (int i = 5; i < nparm; i++) {
    pint[i] = pint[i] / (1.0 - pint[i]);  // Phi->Psi
  }

  bool alphaFixedZero = (Spec[0] && pint[0] == 0.0);
  if (!alphaFixedZero) {
    if (pint[0] > 0.0) {
      pint[2] = pint[2] / pint[0];
    } else {
      pint[2] = 0.0;
    }
  }
  if (!(Spec[1] && pint[1] == 0.0)) {
    if (pint[1] > 0.0) {
      pint[3] = pint[3] / pint[1];
    } else {
      pint[3] = 0.0;
    }
  }

  double lamb = alphaFixedZero ? exp(pint[2] * sijfixed) : exp(pint[0] * (1 + pint[2] * sijfixed));
  if (riskType == 1) {
    // extra risk
    ck = -1.0 * log(1.0 - BMR);
  } else {
    // added risk
    ck = -1.0 * log(1.0 - BMR * lamb);
  }
  objData->ck = ck;

  double BMD;
  double denom = pint[1] * (1.0 + pint[3] * sijfixed);
  if (denom <= 0.0 || pint[4] <= (log(ck / denom)) / log((std::numeric_limits<double>::max)())) {
    BMD = 100.0 * xmax;
  } else {
    BMD = pow(ck / denom, 1.0 / pint[4]);
  }

  pyRes->bmdsRes.BMD = BMD;
  pyRes->bmd = BMD;

  // Search for BMDL
  objData->isBMDL = true;
  double stepsize = 0.5;  // Start close to the BMD and work downwards
  double xb = BMD;
  double xa = xb * stepsize;
  double tol = max(BMD * 0.001, 0.0000001);
  double fb = DBL_MAX;

  pyRes->bmdsRes.BMDL = calcNCTRCLs(xa, xb, pint, objData, true);

  // Search for BMDU

  // objData->isBMDL must stay true so NCTR_probs contrains beta at tD
  objData->isBMDL = true;
  stepsize = 0.5;  // Start close to the BMD and work upwards
  xb = BMD;
  xa = xb * (1.0 + stepsize);
  tol = max(BMD * 0.001, 0.0000001);
  fb = DBL_MAX;

  pyRes->bmdsRes.BMDU = calcNCTRCLs(xa, xb, pint, objData, false);
  objData->isBMDL = false;
}

void Nlogist_BMD(
    struct python_nested_analysis *pyAnal, struct python_nested_result *pyRes, double smin,
    double smax, double sijfixed, double xmax, struct nestedObjData *objData
) {
  std::vector<double> p = pyRes->parms;
  std::vector<bool> Spec = objData->Spec;
  int nparm = p.size();
  double BMR = pyAnal->BMR;
  int riskType = pyAnal->BMD_type;
  double junk1, junk3, ck;
  double CL = 1.0 - pyAnal->alpha;

  // If ML is the value of the maximized log-likelihood, then ML - LR is the value log-likehood at
  // the BMDL or BMDU
  if (CL < 0.5) {
    objData->LR = QCHISQ(1.0 - 2 * CL, 1) / 2.0;
  } else {
    objData->LR = QCHISQ(2 * CL - 1.0, 1) / 2.0;
  }

  std::vector<double> pint = p;

  // transform parameters into "internal" form
  for (int i = 5; i < nparm; i++) {
    pint[i] = pint[i] / (1 - pint[i]);  // Phi->Psi
  }

  if (Spec[0] == Spec[2] && (smax - smin) > 0.0) {
    junk1 = pint[0];
    junk3 = pint[2];
    pint[0] = junk1 + smin * junk3;
    pint[2] = junk1 + smax * junk3;
  }

  double sdif = smax - smin;

  double spfixed = (smax - sijfixed) / sdif;
  double snfixed = (sijfixed - smin) / sdif;

  if (riskType == 1) {
    // extra risk
    ck = -log((1 - BMR) / BMR);
  } else {
    // added risk
    if (Spec[0] == Spec[2]) {
      ck = -1.0 * log((1 - pint[0] * spfixed - pint[2] * snfixed) / BMR - 1);
    } else {
      ck = -1.0 * log((1 - pint[0] - pint[2] * sijfixed) / BMR - 1);
    }
  }
  objData->ck = ck;

  double BMD;
  if (pint[4] <= (ck - pint[1] - pint[3] * sijfixed) / 250) {
    // Power parameter is essentially zero.  BMD is set to 100  * max(Dose)
    BMD = 100 * xmax;
  } else {
    BMD = exp((ck - pint[1] - pint[3] * sijfixed) / pint[4]);
  }

  pyRes->bmdsRes.BMD = BMD;
  pyRes->bmd = BMD;

  // Search for BMDL
  objData->isBMDL = true;
  double stepsize = 0.5;  // Start close to the BMD and work downwards
  double xb = BMD;
  double xa = xb * stepsize;
  double tol = max(BMD * 0.001, 0.0000001);
  double fb = DBL_MAX;

  pyRes->bmdsRes.BMDL = calcNlogisticCLs(xa, xb, pint, objData, true);

  // Search for BMDU
  // objData->isBMDL must stay true so Nlogist_probs contrains beta at tD
  objData->isBMDL = true;
  stepsize = 0.5;  // Start close to the BMD and work upwards
  xb = BMD;
  xa = xb * (1.0 + stepsize);
  tol = max(BMD * 0.001, 0.0000001);
  fb = DBL_MAX;

  pyRes->bmdsRes.BMDU = calcNlogisticCLs(xa, xb, pint, objData, false);
  objData->isBMDL = false;
}

double calcNCTRCLs(
    double xa, double xb, std::vector<double> &pint, struct nestedObjData *objData, bool isLower
) {
  double xmax = 0.0;
  for (size_t i = 0; i < objData->Xi.size(); i++) {
    if (objData->Xi[i] > xmax) xmax = objData->Xi[i];
  }
  if (xmax <= 0.0) xmax = 1.0;

  double maxDose = 100.0 * xmax;
  double stepsize = 0.5;  // Start close to the BMD and work upwards
  double tol = max(xb * 0.001, 0.0000001);
  double fb = DBL_MAX;

  int nparm = pint.size();
  std::vector<double> pa(nparm);
  std::vector<double> pb(nparm);

  for (int i = 0; i < nparm; i++) {
    pa[i] = pb[i] = pint[i];
  }

  double fa = BMDL_func_nctr(pa, xa, tol, objData);

  // Look for a value of xa on the other side of the BMDL.  We know we're there when fa > 0.
  // Stop if xa gets too small, or the profile likelihood gets flat (fabs(fa - fb) too small).

  while (fa < 0.0 && (isLower ? (xa > 1e-8 * xmax) : (xa < maxDose)) && fabs(fa - fb) > DBL_EPSILON
  ) {
    xb = xa;
    fb = fa;
    for (int i = 0; i < nparm; i++) pb[i] = pa[i];
    if (isLower) {
      xa *= stepsize;
    } else {
      xa *= 1.5;
    }

    fa = BMDL_func_nctr(pa, xa, tol, objData);
    if (!isLower) fa *= -1;
  }

  double val;  // either BMDL or BMDU
  if (fa < 0.0) {
    val = isLower ? BMDS_MISSING : maxDose;
  } else {
    val = zeroin_nested(xa, xb, 1.0e-10, BMDL_func_nctr, pb, 1.0e-14, objData);
  }

  return val;
}

double calcNlogisticCLs(
    double xa, double xb, std::vector<double> &pint, struct nestedObjData *objData, bool isLower
) {
  double xmax = 0.0;
  for (size_t i = 0; i < objData->Xi.size(); i++) {
    if (objData->Xi[i] > xmax) xmax = objData->Xi[i];
  }
  if (xmax <= 0.0) xmax = 1.0;

  double maxDose = 100.0 * xmax;
  double stepsize = 0.5;  // Start close to the BMD and work upwards
  double tol = max(xb * 0.001, 0.0000001);
  double fb = DBL_MAX;

  int nparm = pint.size();
  std::vector<double> pa(nparm);
  std::vector<double> pb(nparm);

  for (int i = 0; i < nparm; i++) {
    pa[i] = pb[i] = pint[i];
  }

  double fa = BMDL_func_nlog(pa, xa, tol, objData);

  // Look for a value of xa on the other side of the BMDL.  We know we're there when fa > 0.
  // Stop if xa gets too small, or the profile likelihood gets flat (fabs(fa - fb) too small).

  while (fa < 0.0 && (isLower ? (xa > 1e-8 * xmax) : (xa < maxDose)) && fabs(fa - fb) > DBL_EPSILON
  ) {
    xb = xa;
    fb = fa;
    for (int i = 0; i < nparm; i++) pb[i] = pa[i];
    if (isLower) {
      xa *= stepsize;
    } else {
      xa *= 1.5;
    }

    fa = BMDL_func_nlog(pa, xa, tol, objData);
    if (!isLower) fa *= -1;
  }

  double val;  // either BMDL or BMDU
  if (fa < 0.0) {
    val = isLower ? BMDS_MISSING : maxDose;
  } else {
    val = zeroin_nested(xa, xb, 1.0e-10, BMDL_func_nlog, pb, 1.0e-14, objData);
  }

  return val;
}

// QCHISQ - inverse chi-square function
double QCHISQ(double p, int m) {
  double df = (double)m;
  double x = gsl_cdf_chisq_Pinv(p, df);
  return x;
}

double CHISQ(double x, int m) {
  double df = (double)m;
  double p = gsl_cdf_chisq_P(x, df);
  return p;
}

void outputObjData(struct nestedObjData *objData) {
  std::cout << "nestedObjData-------------" << std::endl;
  std::cout << "ck:" << objData->ck << std::endl;
  std::cout << "LR:" << objData->LR << std::endl;
  std::cout << "xlk:" << objData->xlk << std::endl;
  std::cout << "BMD_lk:" << objData->BMD_lk << std::endl;
  std::cout << "tD:" << objData->tD << std::endl;
  std::cout << "sijfixed:" << objData->sijfixed << std::endl;
  std::cout << "riskType:" << objData->riskType << std::endl;
  std::cout << "BMR:" << objData->BMR << std::endl;

  for (int i = 0; i < objData->Spec.size(); i++) {
    std::cout << "i:" << i << ", Spec:" << objData->Spec[i] << std::endl;
  }
}

// BMDL_func - used to compare the values of functions BMDL_f (the X^2 value) at the point D,
//    given the parm p[] and the number of parm.  Input parameters are in the "internal" form.
//    This routine is called by zeroin()
double BMDL_func_nlog(
    std::vector<double> &p, double D, double gtol, struct nestedObjData *objData
) {
  double BMD_lk = objData->BMD_lk;
  double LR = objData->LR;

  objData->tD = D;
  objData->tol = gtol;

  std::vector<bool> SpecOrig = objData->Spec;
  objData->isBMDL = true;
  objData->Spec[1] = true;  // beta is contrained by D

  std::vector<double> ptmp = p;
  double retVal = opt_nlogistic(ptmp, objData);
  objData->Spec = SpecOrig;

  if (retVal < 0) {
    return 1e6;  // signal profile log-likehood is well below threshold
  }

  return (BMD_lk - LR) - objData->xlk;
}

double BMDL_func_nctr(
    std::vector<double> &p, double D, double gtol, struct nestedObjData *objData
) {
  double BMD_lk = objData->BMD_lk;
  double LR = objData->LR;
  std::vector<double> Xi = objData->Xi;

  double xmax = 0.0;
  for (size_t i = 0; i < Xi.size(); i++) {
    if (Xi[i] > xmax) xmax = Xi[i];
  }
  if (xmax <= 0.0) xmax = 1.0;

  objData->tD = D / xmax;
  objData->tol = gtol;

  std::vector<bool> SpecOrig = objData->Spec;
  objData->isBMDL = true;
  objData->Spec[1] = true;  // beta is constrained by D

  std::vector<double> ptmp = p;
  ptmp[1] = ptmp[1] * pow(xmax, ptmp[4]);

  double retVal = opt_nctr(ptmp, objData);
  objData->Spec = SpecOrig;

  if (retVal < 0) {
    return 1e6;  // signal profile log-likelhood is well below threshold
  }

  return (BMD_lk - LR) - objData->xlk;
}

double round_to(double value, double precision) {
  double res = std::round(value / precision) * precision;
  return res;
}

/*
 *  ************************************************************************
 *	    		    C math library
 * function ZEROIN_NESTED - obtain a function zero within the given range
 *
 * Input
 *	double zeroin(ax,bx,tol, f,nparm, parm, gtol)
 *	double ax; 			Root will be sought for within
 *	double bx;  			a range [ax,bx]
 *	double (*f)(nparm, parm, double x, double gtol); Name of the function whose zero
 *					will be sought
 *	double tol;			Acceptable tolerance for the root value.
 *					May be specified as 0.0 to cause
 *					the program to find the root as
 *					accurate as possible
 *     int nparm                        length of parameter vector to f
 *     double parm[]                    vector of parameters to f
 *     double gtol                      additional scaler parameter to f
 *
 * Output
 *	Zeroin returns an estimate for the root with accuracy
 *	4*EPSILON*abs(x) + tol
 *
 * Algorithm
 *	G.Forsythe, M.Malcolm, C.Moler, Computer methods for mathematical
 *	computations. M., Mir, 1980, p.180 of the Russian edition
 *
 *	The function makes use of the bissection procedure combined with
 *	the linear or quadric inverse interpolation.
 *	At every step program operates on three abscissae - a, b, and c.
 *	b - the last and the best approximation to the root
 *	a - the last but one approximation
 *	c - the last but one or even earlier approximation than a that
 *		1) |f(b)| <= |f(c)|
 *		2) f(b) and f(c) have opposite signs, i.e. b and c confine the root
 *	At every step Zeroin selects one of the two new approximations, the
 *	former being obtained by the bissection procedure and the latter
 *	resulting in the interpolation (if a,b, and c are all different
 *	the quadric interpolation is utilized, otherwise the linear one).
 *	If the latter (i.e. obtained by the interpolation) point is
 *	reasonable (i.e. lies within the current interval [b,c] not being
 *	too close to the boundaries) it is accepted. The bissection result
 *	is used in the other case. Therefore, the range of uncertainty is
 *	ensured to be reduced at least by the factor 1.6
 *
 ************************************************************************
 */

double zeroin_nested(
    double ax, double bx, double tol,
    double (*f)(std::vector<double> &, double, double, struct nestedObjData *),
    std::vector<double> &Parms, double ck, struct nestedObjData *objData
)
/* ax        Left border | of the range */
/* bx        Right border | the root is sought*/
/* f	  Function under investigation */
/* nparm     number of parameters in Parms */
/* Parms     vector of parameters to pass to f */
/* tol       Acceptable tolerance for the root */
/* gtol      tolerance to pass to f */
// TODO: clean up comments after debugging is complete
{
  double a, b, c; /* Abscissae, descr. see above	*/
  double fa;      /* f(a)				*/
  double fb;      /* f(b)				*/
  double fc;      /* f(c)				*/

  int nparm = Parms.size();

  a = ax;
  b = bx;
  fa = (*f)(Parms, a, ck, objData);
  fb = (*f)(Parms, b, ck, objData);
  c = a;
  fc = fa;
  int pass = 1;
  int maxPass = 10000;
  for (;;) /* Main iteration loop	*/
  {
    double prev_step = b - a; /* Distance from the last but one*/
                              /* to the last approximation	*/
    double tol_act;           /* Actual tolerance		*/
    double p;                 /* Interpolation step is calcu- */
    double q;                 /* lated in the form p/q; divi- */
                              /* sion operations is delayed   */
    /* until the last moment	*/
    double new_step;           /* Step at this iteration       */
    if (fabs(fc) < fabs(fb)) { /* Swap data for b to be the 	*/
      a = b;
      b = c;
      c = a; /* best approximation		*/
      fa = fb;
      fb = fc;
      fc = fa;
    }
    tol_act = 2 * DBL_EPSILON * fabs(b) + tol / 2;
    new_step = (c - b) / 2;

    if (fabs(new_step) <= tol_act || fb == (double)0) {
      return b; /* Acceptable approx. is found	*/
    }

    /* Decide if the interpolation can be tried	*/
    if (fabs(prev_step) >= tol_act /* If prev_step was large enough*/
        && fabs(fa) > fabs(fb))    /* and was in true direction,	*/
    {                              /* Interpolatiom may be tried	*/
      double t1, cb, t2;
      cb = c - b;
      if (a == c)     /* If we have only two distinct	*/
      {               /* points linear interpolation 	*/
        t1 = fb / fa; /* can only be applied		*/
        p = cb * t1;
        q = 1.0 - t1;
      } else /* Quadric inverse interpolation*/
      {
        q = fa / fc;
        t1 = fb / fc;
        t2 = fb / fa;
        p = t2 * (cb * q * (q - t1) - (b - a) * (t1 - 1.0));
        q = (q - 1.0) * (t1 - 1.0) * (t2 - 1.0);
      }
      if (p > (double)0) /* p was calculated with the op-*/
        q = -q;          /* posite sign; make p positive	*/
      else               /* and assign possible minus to	*/
        p = -p;          /* q				*/

      if (p < (0.75 * cb * q - fabs(tol_act * q) / 2) /* If b+p/q falls in [b,c]*/
          && p < fabs(prev_step * q / 2))             /* and isn't too large
                                                       */
        new_step = p / q;                             /* it is accepted
                                                       */
                                                      /* If p/q is too large
                                                       * then the	*/
                                                      /* bissection procedure
                                                       * can 	*/
                                                      /* reduce [b,c] range to
                                                       * more	*/
                                                      /* extent
                                                       * */
    }

    if (fabs(new_step) < tol_act) /* Adjust the step to be not less*/ {
      if (new_step > (double)0) /* than tolerance		*/
        new_step = tol_act;
      else
        new_step = -tol_act;
    }

    a = b;
    fa = fb; /* Save the previous approx.	*/
    b += new_step;
    fb = (*f)(Parms, b, ck, objData);               /* Do step to a new
                                                       approxim.	*/
    if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) { /* Adjust c for it to have a
                                                       sign*/
      c = a;
      fc = fa; /*
                  opposite
                  to
                  that
                  of
                  b
                  */
    }
    pass++;
    if (pass > maxPass) return BMDS_MISSING;
  }
}

std::vector<std::vector<double>> createDefaultPriors(struct python_continuousMA_analysis *pyMA) {
  const auto &analysis = pyMA->pyCA;
  LoudDoseStats low, high;
  if (pyMA->datatype == loud_datatype::l_individual) {
    LoudDoseGroups groups = groupLoudObservations(analysis);
    low = loudDoseStats(groups.begin()->second);
    high = loudDoseStats(groups.rbegin()->second);
  } else if (pyMA->datatype == loud_datatype::l_summary && analysis.n >= 3) {
    low = loudDoseStats(analysis, 0);
    high = loudDoseStats(analysis, analysis.n - 1);
  } else {
    throw std::invalid_argument("Invalid continuous LOUD data for default priors");
  }

  int N0 = low.count;
  int N1 = high.count;
  int N = N0 + N1;
  double s0sq = low.variance;
  double s1sq = high.variance;
  double logmean0 = low.logMean;
  double logmean1 = high.logMean;
  double mean0 = low.mean;
  double mean1 = high.mean;
  double ssq01 = pooledLoudVariance(low, high, false);
  double ssq_log01 = pooledLoudVariance(low, high, true);

  std::vector<double> rowA = {5, N0 - 1.0, mean0, sqrt(s0sq / (N0 - 1)), 1};
  std::vector<double> rowB = {5, N1 - 1.0, mean1, sqrt(s1sq / (N1 - 1)), 1};
  std::vector<double> rowAlog = {5, N0 - 1.0, logmean0, sqrt(ssq_log01 / (N0 - 1)), 1};
  std::vector<double> rowBlog = {5, N1 - 1.0, logmean1, sqrt(ssq_log01 / (N1 - 1)), 1};
  std::vector<double> rowC1 = {2, log(1.6), 0.421, BMDS_MISSING, 1};
  std::vector<double> rowC2 = {2, 0, 2, BMDS_MISSING, 1};
  std::vector<double> rowD1 = {4, (N - 1) / 2.0, N * ssq01 / 2.0, BMDS_MISSING, 1};
  std::vector<double> rowD2 = {4, (N0 - 1) / 2.0, N0 * s0sq / 2.0, BMDS_MISSING, 1};
  std::vector<double> rowD3 = {4, (N1 - 1) / 2.0, N1 * s1sq / 2.0, BMDS_MISSING, 1};
  std::vector<double> rowD4 = {4, (N - 1) / 2.0, N * ssq_log01 / 2.0, BMDS_MISSING, 1};

  std::vector<std::vector<double>> ret;

  for (int i = 0; i < pyMA->models.size(); i++) {
    std::vector<std::vector<double>> tmpPrior;
    int model = pyMA->models[i];
    int dist = pyMA->loud_dist_type[i];
    if (dist == distribution::log_normal) {
      tmpPrior.push_back(rowAlog);
      tmpPrior.push_back(rowBlog);
      switch (model) {
        case (cont_model::power):
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::exp_3):
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::exp_5):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::hill):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_hill_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_invexp_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_lognormal_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_gamma_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_lms_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC2);
          break;
      }
      tmpPrior.push_back(rowD4);
    } else if (dist == distribution::normal) {
      tmpPrior.push_back(rowA);
      tmpPrior.push_back(rowB);
      switch (model) {
        case (cont_model::power):
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::exp_3):
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::exp_5):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::hill):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_hill_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_invexp_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_lognormal_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_gamma_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_lms_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC2);
          break;
      }
      tmpPrior.push_back(rowD1);
    } else if (dist == distribution::normal_ncv) {
      tmpPrior.push_back(rowA);
      tmpPrior.push_back(rowB);
      switch (model) {
        case (cont_model::power):
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::exp_3):
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::exp_5):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::hill):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_hill_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_invexp_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_lognormal_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_gamma_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC1);
          break;
        case (cont_model::l_lms_efsa):
          tmpPrior.push_back(rowC2);
          tmpPrior.push_back(rowC2);
          break;
      }
      tmpPrior.push_back(rowD2);
      tmpPrior.push_back(rowD3);
    } else {
      std::cout << "error in createDefaultPriors for i:" << i << std::endl;
    }
    //    for (int j = 0; j < tmpPrior.size(); j++) {
    //      for (int k = 0; k < tmpPrior[j].size(); k++) {
    //        std::cout << tmpPrior[j][k] << ",";
    //      }
    //      std::cout << std::endl;
    //    }
    // flatten the vector
    int priorCols = pyMA->prior_cols[i];
    int numEntries = priorCols * tmpPrior.size();
    std::vector<double> flatPrior(numEntries);
    int count = 0;
    for (int k = 0; k < priorCols; k++) {
      for (int j = 0; j < tmpPrior.size(); j++) {
        flatPrior[count] = tmpPrior[j][k];
        count++;
      }
    }
    //    for (int j = 0; j < flatPrior.size(); j++) {
    //      std::cout << flatPrior[j] << ",";
    //    }
    //    std::cout << std::endl;
    ret.push_back(flatPrior);
  }

  return ret;
}

std::vector<std::vector<double>> createDefaultDichoPriors(struct python_dichotomousMA_analysis *pyMA
) {
  std::vector<double> rowA = {4, 1.0, 1.0, BMDS_MISSING, 1};
  std::vector<double> rowB = {4, 1.5, 1.0, BMDS_MISSING, 1};
  std::vector<double> rowC = {4, 2.5, 1.0, BMDS_MISSING, 1};
  std::vector<double> rowD = {3, 1, 1, BMDS_MISSING, 1};
  std::vector<double> rowE1 = {2, log(2.0), 0.5, BMDS_MISSING, 1};
  std::vector<double> rowE2 = {2, log(2.0), sqrt(0.18), BMDS_MISSING, 1};
  std::vector<double> rowF = {3, 0.5, 0.5, BMDS_MISSING, 1};
  std::vector<double> rowG = {1, 0, 0.5, BMDS_MISSING, 1};

  std::vector<std::vector<double>> ret;

  for (int i = 0; i < pyMA->models.size(); i++) {
    std::vector<std::vector<double>> tmpPrior;

    switch (pyMA->models[i]) {
      case (dich_model::d_hill):
        tmpPrior.push_back(rowF);
        tmpPrior.push_back(rowF);
        tmpPrior.push_back(rowG);
        tmpPrior.push_back(rowE1);
        break;
      case (dich_model::d_gamma):
      case (dich_model::d_weibull):
        tmpPrior.push_back(rowA);
        tmpPrior.push_back(rowB);
        tmpPrior.push_back(rowC);
        tmpPrior.push_back(rowE2);
        break;
      case (dich_model::d_logistic):
      case (dich_model::d_probit):
      case (dich_model::d_qlinear):
        tmpPrior.push_back(rowA);
        tmpPrior.push_back(rowB);
        tmpPrior.push_back(rowC);
        break;
      case (dich_model::d_loglogistic):
      case (dich_model::d_logprobit):
        tmpPrior.push_back(rowA);
        tmpPrior.push_back(rowB);
        tmpPrior.push_back(rowC);
        tmpPrior.push_back(rowE1);
        break;
      case (dich_model::d_multistage):
        tmpPrior.push_back(rowA);
        tmpPrior.push_back(rowB);
        tmpPrior.push_back(rowC);
        tmpPrior.push_back(rowD);
        break;
    }

    // flatten the vector
    int priorCols = pyMA->prior_cols[i];
    int numEntries = priorCols * tmpPrior.size();
    std::vector<double> flatPrior(numEntries);
    int count = 0;
    for (int k = 0; k < priorCols; k++) {
      for (int j = 0; j < tmpPrior.size(); j++) {
        flatPrior[count] = tmpPrior[j][k];
        count++;
      }
    }
    ret.push_back(flatPrior);
  }

  return ret;
}

template <typename T>
void printElement(std::stringstream &ss, T t, const int &width) {
  const char separator = ' ';
  ss << left << setw(width) << setfill(separator) << t;
}

std::string printBmdsStruct(struct testsOfInterest *TOI, bool print) {
  const int nameWidth = 20;
  const int numWidth = 9;
  std::stringstream ss;

  std::vector<std::string> desc = {
      "Test1: A2 vs R", "Test2: A1 vs R", "Test3: A3 vs A2", "Test4: Fitted vs A3"
  };

  ss << std::endl << "Struct: testsOfInterest" << std::endl;

  printElement(ss, "Desc", nameWidth);
  printElement(ss, "llRatio", numWidth);
  printElement(ss, "DF", numWidth);
  printElement(ss, "pVal", numWidth);
  ss << std::endl;
  for (int i = 0; i < desc.size(); i++) {
    printElement(ss, desc[i], nameWidth);
    printElement(ss, TOI->llRatio[i], numWidth);
    printElement(ss, TOI->DF[i], numWidth);
    printElement(ss, TOI->pVal[i], numWidth);
    ss << std::endl;
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct continuous_AOD *AOD, bool print) {
  const int nameWidth = 13;
  const int numWidth = 10;
  std::stringstream ss;

  std::vector<std::string> desc = {"A1 Model", "A2 Model", "A3 Model", "Fitted Model", "R Model"};

  ss << std::endl << "Struct: continuous_AOD" << std::endl;
  printElement(ss, "Model", nameWidth);
  printElement(ss, "LL", numWidth);
  printElement(ss, "nParms", numWidth);
  printElement(ss, "AIC", numWidth);
  ss << std::endl;
  for (int i = 0; i < desc.size(); i++) {
    printElement(ss, desc[i], nameWidth);
    printElement(ss, AOD->LL[i], numWidth);
    printElement(ss, AOD->nParms[i], numWidth);
    printElement(ss, AOD->AIC[i], numWidth);
    ss << std::endl;
  }
  ss << "addConst:" << AOD->addConst << std::endl;

  ss << printBmdsStruct(&AOD->TOI, false);

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct dicho_AOD *AOD, bool print) {
  const int nameWidth = 13;
  const int numWidth = 10;
  std::stringstream ss;

  std::vector<std::string> desc = {"Full Model", "Fitted Model", "Reduced Model"};

  ss << std::endl << "Struct: dicho_AOD" << std::endl;
  printElement(ss, "Model", nameWidth);
  printElement(ss, "LL", numWidth);
  printElement(ss, "nParms", numWidth);
  printElement(ss, "Deviance", numWidth);
  printElement(ss, "DF", numWidth);
  printElement(ss, "P Value", numWidth);
  ss << std::endl;

  printElement(ss, "Full Model", nameWidth);
  printElement(ss, AOD->fullLL, numWidth);
  printElement(ss, AOD->nFull, numWidth);
  printElement(ss, "-", numWidth);
  printElement(ss, "-", numWidth);
  printElement(ss, "NA", numWidth);
  ss << std::endl;
  printElement(ss, "Fitted Model", nameWidth);
  printElement(ss, AOD->fittedLL, numWidth);
  printElement(ss, AOD->nFit, numWidth);
  printElement(ss, AOD->devFit, numWidth);
  printElement(ss, AOD->dfFit, numWidth);
  printElement(ss, AOD->pvFit, numWidth);
  ss << std::endl;
  printElement(ss, "Reduced Model", nameWidth);
  printElement(ss, AOD->redLL, numWidth);
  printElement(ss, AOD->nRed, numWidth);
  printElement(ss, AOD->devRed, numWidth);
  printElement(ss, AOD->dfRed, numWidth);
  printElement(ss, AOD->pvRed, numWidth);
  ss << std::endl;

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct BMDS_results *bmdsRes, bool print) {
  const int colWidth = 11;

  std::stringstream ss;

  ss << std::endl << "Struct: BMDS_results" << std::endl;
  ss << "BMD:" << bmdsRes->BMD << std::endl;
  ss << "BMDL:" << bmdsRes->BMDL << std::endl;
  ss << "BMDU:" << bmdsRes->BMDU << std::endl;
  ss << "AIC:" << bmdsRes->AIC << std::endl;
  ss << "BIC_equiv:" << bmdsRes->BIC_equiv << std::endl;
  ss << "chisq:" << bmdsRes->chisq << std::endl;

  printElement(ss, "bounded", colWidth);
  printElement(ss, "stdErr", colWidth);
  if (bmdsRes->lowerConf.size() > 0) {
    printElement(ss, "lowerConf", colWidth);
    printElement(ss, "upperConf", colWidth);
  }
  ss << std::endl;

  for (int i = 0; i < bmdsRes->bounded.size(); i++) {
    printElement(ss, (bmdsRes->bounded[i] ? "true" : "false"), colWidth);
    if (bmdsRes->bounded.size() == bmdsRes->stdErr.size()) {
      printElement(ss, bmdsRes->stdErr[i], colWidth);
    } else {
      printElement(ss, "NA", colWidth);
    }
    if (bmdsRes->lowerConf.size() > 0) {
      printElement(ss, bmdsRes->lowerConf[i], colWidth);
      printElement(ss, bmdsRes->upperConf[i], colWidth);
    }
    ss << std::endl;
  }

  ss << "validResult:" << (bmdsRes->validResult ? "true" : "false") << std::endl;
  ss << "slopeFactor:" << bmdsRes->slopeFactor << std::endl;

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct BMDSMA_results *bmdsRes, bool print) {
  const int colWidth = 10;
  std::stringstream ss;

  ss << std::endl << "Struct: BMDSMA_results" << std::endl;
  ss << "BMD_MA:" << bmdsRes->BMD_MA << std::endl;
  ss << "BMDL_MA:" << bmdsRes->BMDL_MA << std::endl;
  ss << "BMDU_MA:" << bmdsRes->BMDU_MA << std::endl;

  printElement(ss, "model", colWidth);
  printElement(ss, "BMD", colWidth);
  printElement(ss, "BMDL", colWidth);
  printElement(ss, "BMDU", colWidth);
  ss << std::endl;
  for (int i = 0; i < bmdsRes->BMD.size(); i++) {
    printElement(ss, i, colWidth);
    printElement(ss, bmdsRes->BMD[i], colWidth);
    printElement(ss, bmdsRes->BMDL[i], colWidth);
    printElement(ss, bmdsRes->BMDU[i], colWidth);
    ss << std::endl;
  }

  ss << "Error bars" << std::endl;
  printElement(ss, "dose grp", colWidth);
  printElement(ss, "ebLower", colWidth);
  printElement(ss, "ebUpper", colWidth);
  ss << std::endl;
  for (int i = 0; i < bmdsRes->ebLower.size(); i++) {
    printElement(ss, i, colWidth);
    printElement(ss, bmdsRes->ebLower[i], colWidth);
    printElement(ss, bmdsRes->ebUpper[i], colWidth);
    ss << std::endl;
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct nestedLitterData *litter, bool print) {
  const int colWidth = 12;
  std::stringstream ss;

  ss << std::endl << "Struct: nestedLitterData" << std::endl;

  printElement(ss, "dose", colWidth);
  printElement(ss, "LSC", colWidth);
  printElement(ss, "estProb", colWidth);
  printElement(ss, "litterSize", colWidth);
  printElement(ss, "expected", colWidth);
  printElement(ss, "observed", colWidth);
  printElement(ss, "SR", colWidth);
  ss << std::endl;
  for (int i = 0; i < litter->dose.size(); i++) {
    printElement(ss, litter->dose[i], colWidth);
    printElement(ss, litter->LSC[i], colWidth);
    printElement(ss, litter->estProb[i], colWidth);
    printElement(ss, litter->litterSize[i], colWidth);
    printElement(ss, litter->expected[i], colWidth);
    printElement(ss, litter->observed[i], colWidth);
    printElement(ss, litter->SR[i], colWidth);
    ss << std::endl;
  }

  ss << "chiSq:" << litter->chiSq << std::endl;

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct nestedBootstrap *boot, bool print) {
  const int colWidth = 10;
  std::stringstream ss;

  ss << std::endl << "Struct: nestedBootstrap" << std::endl;

  printElement(ss, "pVal", colWidth);
  printElement(ss, "perc50", colWidth);
  printElement(ss, "perc90", colWidth);
  printElement(ss, "perc95", colWidth);
  printElement(ss, "perc99", colWidth);
  ss << std::endl;
  for (int i = 0; i < boot->pVal.size(); i++) {
    printElement(ss, boot->pVal[i], colWidth);
    printElement(ss, boot->perc50[i], colWidth);
    printElement(ss, boot->perc90[i], colWidth);
    printElement(ss, boot->perc95[i], colWidth);
    printElement(ss, boot->perc99[i], colWidth);
    ss << std::endl;
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct nestedReducedData *red, bool print) {
  const int colWidth = 12;
  std::stringstream ss;

  ss << std::endl << "Struct: nestedReducedData" << std::endl;

  printElement(ss, "dose", colWidth);
  printElement(ss, "propAffect", colWidth);
  printElement(ss, "lowerConf", colWidth);
  printElement(ss, "upperConf", colWidth);
  ss << std::endl;
  for (int i = 0; i < red->dose.size(); i++) {
    printElement(ss, red->dose[i], colWidth);
    printElement(ss, red->propAffect[i], colWidth);
    printElement(ss, red->lowerConf[i], colWidth);
    printElement(ss, red->upperConf[i], colWidth);
    ss << std::endl;
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct nestedSRData *sr, bool print) {
  std::stringstream ss;

  ss << std::endl << "Struct: nestedSRData" << std::endl;
  ss << "minSR:" << sr->minSR << std::endl;
  ss << "avgSR:" << sr->avgSR << std::endl;
  ss << "maxSR:" << sr->maxSR << std::endl;
  ss << "minAbsSR:" << sr->minAbsSR << std::endl;
  ss << "avgAbsSR:" << sr->avgAbsSR << std::endl;
  ss << "maxAbsSR:" << sr->maxAbsSR << std::endl;

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct continuous_GOF *gof, bool print) {
  const int colWidth = 12;
  std::stringstream ss;

  ss << std::endl << "Struct: continuous_GOF" << std::endl;
  ss << "n:" << gof->n << std::endl;

  printElement(ss, "dose", colWidth);
  printElement(ss, "size", colWidth);
  printElement(ss, "estMean", colWidth);
  printElement(ss, "calcMean", colWidth);
  printElement(ss, "obsMean", colWidth);
  printElement(ss, "estSD", colWidth);
  printElement(ss, "calcSD", colWidth);
  printElement(ss, "obsSD", colWidth);
  printElement(ss, "res", colWidth);
  printElement(ss, "ebLower", colWidth);
  printElement(ss, "ebUpper", colWidth);
  ss << std::endl;

  for (int i = 0; i < gof->dose.size(); i++) {
    printElement(ss, gof->dose[i], colWidth);
    printElement(ss, gof->size[i], colWidth);
    printElement(ss, gof->estMean[i], colWidth);
    printElement(ss, gof->calcMean[i], colWidth);
    printElement(ss, gof->obsMean[i], colWidth);
    printElement(ss, gof->estSD[i], colWidth);
    printElement(ss, gof->calcSD[i], colWidth);
    printElement(ss, gof->obsSD[i], colWidth);
    printElement(ss, gof->res[i], colWidth);
    printElement(ss, gof->ebLower[i], colWidth);
    printElement(ss, gof->ebUpper[i], colWidth);
    ss << std::endl;
  }

  if (print) std::cout << ss.str() << std::endl;
  return ss.str();
}

std::string printBmdsStruct(struct dichotomous_GOF *gof, bool print) {
  const int colWidth = 12;
  std::stringstream ss;

  ss << std::endl << "Struct: dichotomous_GOF" << std::endl;
  ss << "n:" << gof->n << std::endl;

  printElement(ss, "expected", colWidth);
  printElement(ss, "residual", colWidth);
  ss << std::endl;

  for (int i = 0; i < gof->n; i++) {
    printElement(ss, gof->expected[i], colWidth);
    printElement(ss, gof->residual[i], colWidth);
    ss << std::endl;
  }

  ss << "test_statistic:" << gof->test_statistic << std::endl;
  ss << "p_value:" << gof->p_value << std::endl;
  ss << "df:" << gof->df << std::endl;

  ss << "Error bars" << std::endl;
  printElement(ss, "ebUpper", colWidth);
  printElement(ss, "ebLower", colWidth);
  ss << std::endl;
  for (int i = 0; i < gof->ebLower.size(); i++) {
    printElement(ss, gof->ebLower[i], colWidth);
    printElement(ss, gof->ebUpper[i], colWidth);
    ss << std::endl;
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct fitInput *in, bool print) {
  const int colWidth = 10;
  const int largeColWidth = 14;

  std::stringstream ss;
  ss << std::endl << "Struct: fitInput" << std::endl;

  ss << "doses:" << in->doses << std::endl;
  ss << "Y:" << in->Y << std::endl;
  ss << "lmean0:" << in->lmean0 << std::endl;
  ss << "lmean1:" << in->lmean1 << std::endl;
  ss << "N_obs0:" << in->N_obs0 << std::endl;
  ss << "N_obs1:" << in->N_obs1 << std::endl;
  ss << "s0sq:" << in->s0sq << std::endl;
  ss << "s1sq:" << in->s1sq << std::endl;
  ss << "N_obs:" << in->N_obs << std::endl;
  ss << "ssq:" << in->ssq << std::endl;
  ss << "sign:" << (in->sign ? "True" : "False") << std::endl;
  ss << "iter:" << in->iter << std::endl;
  ss << "bmr:" << in->bmr << std::endl;
  ss << "dist:" << in->dist << std::endl;
  ss << "datatype:" << in->datatype << std::endl;

  if (print) std::cout << ss.str() << std::endl;
  return ss.str();
}

std::string printBmdsStruct(struct fitResult *out, bool print) {
  const int colWidth = 10;
  const int largeColWidth = 14;

  std::stringstream ss;
  ss << std::endl << "Struct: fitOutput" << std::endl;

  ss << "parms:" << out->parms << std::endl;
  ss << "int_factor:" << out->int_factor << std::endl;
  ss << "waic:" << out->waic << std::endl;
  ss << "BMD:" << out->BMD << std::endl;
  ss << "ll:" << out->ll << std::endl;
  // ss << "R:" << out->R << std::endl;

  if (print) std::cout << ss.str() << std::endl;
  return ss.str();
}

std::string printBmdsStruct(struct python_continuous_analysis *pyAnal, bool print) {
  const int colWidth = 8;
  std::stringstream ss;

  ss << std::endl << "Struct: python_continuous_analysis" << std::endl;
  ss << "model:" << pyAnal->model << std::endl;
  ss << "n:" << pyAnal->n << std::endl;
  ss << "suff_stat:" << (pyAnal->suff_stat ? "true" : "false") << std::endl;
  ss << "Data:" << std::endl;
  printElement(ss, "doses", colWidth);
  printElement(ss, "Y", colWidth);
  if (pyAnal->suff_stat) {
    printElement(ss, "sd", colWidth);
    printElement(ss, "n_group", colWidth);
  }
  ss << std::endl;
  for (int i = 0; i < pyAnal->doses.size(); i++) {
    printElement(ss, pyAnal->doses[i], colWidth);
    printElement(ss, pyAnal->Y[i], colWidth);
    if (pyAnal->suff_stat) {
      printElement(ss, pyAnal->sd[i], colWidth);
      printElement(ss, pyAnal->n_group[i], colWidth);
    }
    ss << std::endl;
  }

  if (pyAnal->prior_cols > 0 && pyAnal->prior.size() > 0) {
    ss << "prior:" << std::endl;
    for (int i = 0; i < pyAnal->prior.size() / pyAnal->prior_cols; i++) {
      for (int j = 0; j < pyAnal->prior_cols; j++) {
        printElement(ss, pyAnal->prior[i * pyAnal->prior_cols + j], colWidth);
      }
      ss << std::endl;
    }
  }
  ss << "BMD_type:" << pyAnal->BMD_type << std::endl;
  ss << "isIncreasing:" << (pyAnal->isIncreasing ? "true" : "false") << std::endl;
  ss << "BMR:" << pyAnal->BMR << std::endl;
  ss << "tail_prob:" << pyAnal->tail_prob << std::endl;
  ss << "disttype:" << pyAnal->disttype << std::endl;
  ss << "alpha:" << pyAnal->alpha << std::endl;
  ss << "samples:" << pyAnal->samples << std::endl;
  ss << "degree:" << pyAnal->degree << std::endl;
  ss << "burnin:" << pyAnal->burnin << std::endl;
  ss << "parms:" << pyAnal->parms << std::endl;
  ss << "prior_cols:" << pyAnal->prior_cols << std::endl;
  ss << "transform_dose:" << pyAnal->transform_dose << std::endl;
  ss << "restricted:" << (pyAnal->restricted ? "true" : "false") << std::endl;
  ss << "detectAdvDir:" << (pyAnal->detectAdvDir ? "true" : "false") << std::endl;
  ss << "countAllParmsOnBoundary:" << (pyAnal->countAllParmsOnBoundary ? "true" : "false")
     << std::endl;

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_continuous_model_result *pyRes, bool print) {
  const int colWidth = 8;
  const int largeColWidth = 14;

  std::stringstream ss;

  // set boolean for LOUD vs BMDS
  int chains = 1;
  bool isLOUD = false;
  if (!pyRes->loudRes.empty() && pyRes->loudRes[0].parms.rows() > 0) {
    isLOUD = true;
    chains = pyRes->loudRes.size();
  }

  ss << std::endl << "Struct: python_continuous_model_result" << std::endl;
  ss << "model:" << pyRes->model << std::endl;
  ss << "dist:" << pyRes->dist << std::endl;
  ss << "nparms:" << pyRes->nparms << std::endl;
  ss << "parms" << std::endl;
  for (int i = 0; i < pyRes->parms.size(); i++) {
    printElement(ss, "i:", colWidth);
    printElement(ss, pyRes->parms[i], colWidth);
    ss << std::endl;
  }
  ss << "cov" << std::endl;
  int matSize = sqrt(pyRes->cov.size());
  for (int i = 0; i < matSize; i++) {
    for (int j = 0; j < matSize; j++) {
      printElement(ss, pyRes->cov[i * matSize + j], largeColWidth);
    }
    ss << std::endl;
  }
  ss << "max:" << pyRes->max << std::endl;
  ss << "dist_numE:" << pyRes->dist_numE << std::endl;
  ss << "model_df:" << pyRes->model_df << std::endl;
  ss << "total_df:" << pyRes->total_df << std::endl;
  ss << "bmd:" << pyRes->bmd << std::endl;
  ss << printBmdsStruct(&pyRes->bmdsRes, false);
  if (pyRes->gof.dose.size() > 0) {
    ss << printBmdsStruct(&pyRes->gof, false);
  }
  if (pyRes->aod.LL.size() > 0) {
    ss << printBmdsStruct(&pyRes->aod, false);
  }

  if (isLOUD) {
    ss << std::endl << "combined:";
    ss << printBmdsStruct(&pyRes->combinedLoudRes, false);
    for (int chain = 0; chain < chains; chain++) {
      ss << std::endl << "chain:" << chain;
      ss << printBmdsStruct(&pyRes->loudRes[chain], false);
    }
  } else {
    ss << std::endl << "bmd_dist" << std::endl;
    printElement(ss, "Percentile", largeColWidth);
    printElement(ss, "Value", largeColWidth);
    ss << std::endl;
    for (int i = 0; i < pyRes->dist_numE; i++) {
      printElement(ss, pyRes->bmd_dist[i + pyRes->dist_numE], largeColWidth);
      printElement(ss, pyRes->bmd_dist[i], largeColWidth);
      ss << std::endl;
    }
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_dichotomous_analysis *pyAnal, bool print) {
  const int colWidth = 8;
  std::stringstream ss;

  ss << std::endl << "Struct: python_dichotomous_analysis" << std::endl;
  ss << "model:" << pyAnal->model << std::endl;
  ss << "n:" << pyAnal->n << std::endl;
  ss << "Data:" << std::endl;
  printElement(ss, "doses", colWidth);
  printElement(ss, "Y", colWidth);
  printElement(ss, "n_group", colWidth);
  ss << std::endl;
  for (int i = 0; i < pyAnal->doses.size(); i++) {
    printElement(ss, pyAnal->doses[i], colWidth);
    printElement(ss, pyAnal->Y[i], colWidth);
    printElement(ss, pyAnal->n_group[i], colWidth);
    ss << std::endl;
  }

  ss << "prior:" << std::endl;
  if (pyAnal->prior.size() > 0) {
    for (int i = 0; i < pyAnal->prior.size() / pyAnal->prior_cols; i++) {
      for (int j = 0; j < pyAnal->prior_cols; j++) {
        printElement(ss, pyAnal->prior[i * pyAnal->prior_cols + j], colWidth);
      }
      ss << std::endl;
    }
  } else {
    ss << "   prior size is zero" << std::endl;
  }
  ss << "BMR:" << pyAnal->BMR << std::endl;
  ss << "alpha:" << pyAnal->alpha << std::endl;
  ss << "samples:" << pyAnal->samples << std::endl;
  ss << "degree:" << pyAnal->degree << std::endl;
  ss << "burnin:" << pyAnal->burnin << std::endl;
  ss << "parms:" << pyAnal->parms << std::endl;
  ss << "prior_cols:" << pyAnal->prior_cols << std::endl;
  ss << "countAllParmsOnBoundary:" << (pyAnal->countAllParmsOnBoundary ? "true" : "false")
     << std::endl;

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_dichotomous_model_result *pyRes, bool print) {
  const int colWidth = 8;
  const int largeColWidth = 14;
  std::stringstream ss;

  // set boolean for LOUD vs BMDS
  int chains = 1;
  bool isLOUD = false;
  if (!pyRes->loudRes.empty() && pyRes->loudRes[0].parms.rows() > 0) {
    isLOUD = true;
    chains = pyRes->loudRes.size();
  }

  ss << std::endl << "Struct: python_dichotomous_model_result" << std::endl;
  ss << "model:" << pyRes->model << std::endl;
  ss << "nparms:" << pyRes->nparms << std::endl;
  ss << "parms" << std::endl;
  for (int i = 0; i < pyRes->parms.size(); i++) {
    printElement(ss, "i:", colWidth);
    printElement(ss, pyRes->parms[i], colWidth);
    ss << std::endl;
  }
  ss << "cov" << std::endl;
  int matSize = sqrt(pyRes->cov.size());
  for (int i = 0; i < matSize; i++) {
    for (int j = 0; j < matSize; j++) {
      printElement(ss, pyRes->cov[i * matSize + j], largeColWidth);
    }
    ss << std::endl;
  }
  ss << "max:" << pyRes->max << std::endl;
  ss << "dist_numE:" << pyRes->dist_numE << std::endl;
  ss << "model_df:" << pyRes->model_df << std::endl;
  ss << "total_df:" << pyRes->total_df << std::endl;
  ss << "bmd:" << pyRes->bmd << std::endl;
  ss << "gof_p_value:" << pyRes->gof_p_value << std::endl;
  ss << "gof_chi_sqr_statistic:" << pyRes->gof_chi_sqr_statistic << std::endl;
  ss << printBmdsStruct(&pyRes->bmdsRes, false);
  ss << printBmdsStruct(&pyRes->gof, false);
  ss << printBmdsStruct(&pyRes->aod, false);

  if (isLOUD) {
    ss << std::endl << "combined:";
    ss << printBmdsStruct(&pyRes->combinedLoudRes, false);
    for (int chain = 0; chain < chains; chain++) {
      ss << std::endl << "chain:" << chain;
      ss << printBmdsStruct(&pyRes->loudRes[chain], false);
    }
  } else {
    // ss << std::endl << "bmd_dist" << std::endl;
    // ss << std::endl;
    // printElement(ss, "Percentile", largeColWidth);
    // printElement(ss, "Value", largeColWidth);
    // for (int i = 0; i < pyRes->dist_numE; i++) {
    //   printElement(ss, pyRes->bmd_dist[i + pyRes->dist_numE], largeColWidth);
    //   printElement(ss, pyRes->bmd_dist[i], largeColWidth);
    //   ss << std::endl;
    // }
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_dichotomousMA_analysis *pyMA, bool print) {
  const int colWidth = 13;
  std::stringstream ss;

  ss << std::endl << "Struct: python_dichotomousMA_analysis" << std::endl;
  ss << "nmodels:" << pyMA->nmodels << std::endl;

  bool printNparms = false;
  if (pyMA->nparms.size() > 0) {
    printNparms = true;
  }

  printElement(ss, "models", colWidth);
  if (printNparms) {
    printElement(ss, "nparms", colWidth);
  }
  printElement(ss, "actual_parms", colWidth);
  printElement(ss, "prior_cols", colWidth);
  printElement(ss, "modelPriors", colWidth);
  ss << std::endl;

  for (int i = 0; i < pyMA->nmodels; i++) {
    printElement(ss, pyMA->models[i], colWidth);
    if (pyMA->nparms.size() > i) {
      printElement(ss, pyMA->nparms[i], colWidth);
    }
    printElement(ss, pyMA->actual_parms[i], colWidth);
    printElement(ss, pyMA->prior_cols[i], colWidth);
    printElement(ss, pyMA->modelPriors[i], colWidth);
    ss << std::endl;
  }

  ss << "priors:" << std::endl;
  for (int k = 0; k < pyMA->nmodels; k++) {
    ss << "model:" << k << std::endl;
    for (int i = 0; i < pyMA->priors[k].size() / pyMA->prior_cols[k]; i++) {
      for (int j = 0; j < pyMA->prior_cols[k]; j++) {
        printElement(ss, pyMA->priors[k][i * pyMA->prior_cols[k] + j], colWidth);
      }
      ss << std::endl;
    }
  }

  ss << printBmdsStruct(&pyMA->pyDA, false);

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_dichotomousMA_result *pyRes, bool print) {
  const int colWidth = 10;
  const int largeColWidth = 14;
  std::stringstream ss;

  bool isLOUD = false;
  if (pyRes->bmd_dist.size() != 2 * pyRes->dist_numE) {
    isLOUD = true;
  }
  ss << std::endl << "Struct: python_dichotomousMA_result" << std::endl;

  ss << "nmodels:" << pyRes->nmodels << std::endl;
  ss << "dist_numE:" << pyRes->dist_numE << std::endl;

  for (int i = 0; i < pyRes->post_probs.size(); i++) {
    ss << "model:" << i << ", post_probs:" << pyRes->post_probs[i] << std::endl;
  }

  ss << printBmdsStruct(&pyRes->bmdsRes, false);

  if (isLOUD) {
    ss << std::endl << "post_probs" << std::endl;
    for (int i = 0; i < pyRes->post_probs.size(); i++) {
      printElement(ss, pyRes->post_probs[i], largeColWidth);
      ss << std::endl;
    }
    ss << std::endl << "bmd_dist" << std::endl;
    for (int i = 0; i < pyRes->bmd_dist.size(); i++) {
      printElement(ss, pyRes->bmd_dist[i], largeColWidth);
      ss << std::endl;
    }
  } else {
    // bmd_dist
    ss << std::endl << "bmd_dist" << std::endl;
    printElement(ss, "Percentile", largeColWidth);
    printElement(ss, "Value", largeColWidth);
    ss << std::endl;
    for (int i = 0; i < pyRes->dist_numE; i++) {
      printElement(ss, pyRes->bmd_dist[i + pyRes->dist_numE], largeColWidth);
      printElement(ss, pyRes->bmd_dist[i], largeColWidth);
      ss << std::endl;
    }
  }

  // ind model res
  ss << std::endl << "models" << std::endl;
  for (int i = 0; i < pyRes->nmodels; i++) {
    ss << "model:" << i << std::endl;
    ss << printBmdsStruct(&pyRes->models[i], false);
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_continuousMA_analysis *pyMA, bool print) {
  const int colWidth = 13;
  std::stringstream ss;

  ss << std::endl << "Struct: python_continuousMA_analysis" << std::endl;
  ss << "nmodels:" << pyMA->nmodels << std::endl;

  bool printNparms = false;
  if (pyMA->nparms.size() > 0) {
    printNparms = true;
  }

  printElement(ss, "models", colWidth);
  //  if (printNparms) { printElement(ss, "nparms", colWidth); }
  //  printElement(ss, "actual_parms", colWidth); printElement(ss,
  //  "prior_cols", colWidth); printElement(ss, "modelPriors", colWidth);
  printElement(ss, "loud_dist_type", colWidth);
  ss << std::endl;

  for (int i = 0; i < pyMA->nmodels; i++) {
    printElement(ss, pyMA->models[i], colWidth);
    printElement(ss, pyMA->loud_dist_type[i], colWidth);
    //    if (pyMA->nparms.size() > i) { printElement(ss, pyMA->nparms[i],
    //    colWidth); } printElement(ss, pyMA->actual_parms[i], colWidth);
    //    printElement(ss, pyMA->prior_cols[i], colWidth); printElement(ss,
    //    pyMA->modelPriors[i], colWidth);
    ss << std::endl;
  }

  //  ss << "priors:" << std::endl; for (int k = 0; k < pyMA->nmodels; k++) {
  //  ss << "model:" << k << std::endl; for (int i = 0; i <
  //  pyMA->priors[k].size() / pyMA->prior_cols[k]; i++) { for (int j = 0; j <
  //  pyMA->prior_cols[k]; j++) { printElement(ss, pyMA->priors[k][i *
  //  pyMA->prior_cols[k] + j], colWidth); } ss << std::endl; } }

  ss << "weightOption:" << pyMA->weightOption << std::endl;
  ss << "datatype:" << pyMA->datatype << std::endl;

  ss << printBmdsStruct(&pyMA->pyCA, false);

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_continuousMA_result *pyRes, bool print) {
  const int colWidth = 10;
  const int largeColWidth = 14;
  std::stringstream ss;

  ss << std::endl << "Struct: python_continuousMA_result" << std::endl;

  ss << "nmodels:" << pyRes->nmodels << std::endl;

  for (int i = 0; i < pyRes->post_probs.size(); i++) {
    ss << "model:" << i << ", post_probs:" << pyRes->post_probs[i] << std::endl;
  }

  ss << printBmdsStruct(&pyRes->bmdsRes, false);

  // bmd_dist
  ss << std::endl << "post_probs" << std::endl;
  for (int i = 0; i < pyRes->post_probs.size(); i++) {
    printElement(ss, pyRes->post_probs[i], largeColWidth);
    ss << std::endl;
  }
  ss << std::endl << "bmd_dist" << std::endl;
  for (int i = 0; i < pyRes->bmd_dist.size(); i++) {
    printElement(ss, pyRes->bmd_dist[i], largeColWidth);
    ss << std::endl;
  }

  // ind model res
  ss << std::endl << "models" << std::endl;
  for (int i = 0; i < pyRes->nmodels; i++) {
    ss << "model:" << i << std::endl;
    ss << printBmdsStruct(&pyRes->models[i], false);
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_multitumor_analysis *pyAnal, bool print) {
  const int colWidth = 10;
  std::stringstream ss;

  ss << std::endl << "Struct: python_multitumor_analysis" << std::endl;

  ss << "ndatasets:" << pyAnal->ndatasets << std::endl;

  printElement(ss, "model", colWidth);
  printElement(ss, "n", colWidth);
  printElement(ss, "nmodels", colWidth);
  printElement(ss, "degree", colWidth);
  ss << std::endl;
  for (int i = 0; i < pyAnal->ndatasets; i++) {
    printElement(ss, i, colWidth);
    printElement(ss, pyAnal->n[i], colWidth);
    printElement(ss, pyAnal->nmodels[i], colWidth);
    printElement(ss, pyAnal->degree[i], colWidth);
    ss << std::endl;
  }

  ss << "BMD_type:" << pyAnal->BMD_type << std::endl;
  ss << "BMR:" << pyAnal->BMR << std::endl;
  ss << "alpha:" << pyAnal->alpha << std::endl;
  ss << "prior_cols:" << pyAnal->prior_cols << std::endl;

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_multitumor_result *pyRes, bool print) {
  const int colWidth = 10;
  std::stringstream ss;

  ss << std::endl << "Struct: python_multitumor_result" << std::endl;

  ss << "ndatasets:" << pyRes->ndatasets << std::endl;

  printElement(ss, "model", colWidth);
  printElement(ss, "nmodels", colWidth);
  printElement(ss, "selectedModelIndex", colWidth);
  ss << std::endl;
  for (int i = 0; i < pyRes->ndatasets; i++) {
    printElement(ss, i, colWidth);
    printElement(ss, pyRes->nmodels[i], colWidth);
    printElement(ss, pyRes->selectedModelIndex[i], colWidth);
    ss << std::endl;
  }

  ss << "BMD:" << pyRes->BMD << std::endl;
  ss << "BMDL:" << pyRes->BMDL << std::endl;
  ss << "BMDU:" << pyRes->BMDU << std::endl;
  ss << "slopeFactor:" << pyRes->slopeFactor << std::endl;
  ss << "combined_LL:" << pyRes->combined_LL << std::endl;
  ss << "combined_LL_const:" << pyRes->combined_LL_const << std::endl;

  // ind model res
  ss << std::endl << "models" << std::endl;
  for (int j = 0; j < pyRes->ndatasets; j++) {
    ss << "dataset:" << j << std::endl;
    for (int i = 0; i < pyRes->nmodels[j]; i++) {
      ss << "model:" << i << std::endl;
      ss << printBmdsStruct(&pyRes->models[j][i], false);
    }
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_nested_analysis *pyAnal, bool print) {
  const int colWidth = 10;

  std::stringstream ss;

  ss << std::endl << "Struct: python_nested_analysis" << std::endl;

  ss << "Data:" << std::endl;
  printElement(ss, "doses", colWidth);
  printElement(ss, "incidence", colWidth);
  printElement(ss, "litterSize", colWidth);
  printElement(ss, "lsc", colWidth);
  ss << std::endl;
  for (int i = 0; i < pyAnal->doses.size(); i++) {
    printElement(ss, pyAnal->doses[i], colWidth);
    printElement(ss, pyAnal->incidence[i], colWidth);
    printElement(ss, pyAnal->litterSize[i], colWidth);
    printElement(ss, pyAnal->lsc[i], colWidth);
    ss << std::endl;
  }

  ss << "LSC_type:" << pyAnal->LSC_type << std::endl;
  ss << "ILC_type:" << pyAnal->ILC_type << std::endl;
  ss << "BMD_type:" << pyAnal->BMD_type << std::endl;
  ss << "estBackground:" << (pyAnal->estBackground ? "True" : "False") << std::endl;
  ss << "parms:" << pyAnal->parms << std::endl;
  ss << "prior_cols:" << pyAnal->prior_cols << std::endl;
  ss << "BMR:" << pyAnal->BMR << std::endl;
  ss << "alpha:" << pyAnal->alpha << std::endl;
  ss << "numBootRuns:" << pyAnal->numBootRuns << std::endl;
  ss << "iterations:" << pyAnal->iterations << std::endl;
  ss << "seed:" << pyAnal->seed << std::endl;
  ss << "countAllParmsOnBoundary:" << (pyAnal->countAllParmsOnBoundary ? "True" : "False")
     << std::endl;

  ss << "prior:" << std::endl;
  for (int i = 0; i < pyAnal->prior.size() / pyAnal->prior_cols; i++) {
    for (int j = 0; j < pyAnal->prior_cols; j++) {
      printElement(ss, pyAnal->prior[i * pyAnal->prior_cols + j], colWidth);
    }
    ss << std::endl;
  }

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

std::string printBmdsStruct(struct python_nested_result *pyRes, bool print) {
  const int colWidth = 10;
  const int largeColWidth = 14;

  std::stringstream ss;
  ss << std::endl << "Struct: python_nested_result" << std::endl;

  ss << "validResult:" << (pyRes->validResult ? "True" : "False") << std::endl;
  ss << "model:" << pyRes->model << std::endl;
  ss << "nparms:" << pyRes->nparms << std::endl;
  ss << "parms" << std::endl;
  printElement(ss, "parm", colWidth);
  printElement(ss, "value", colWidth);
  ss << std::endl;
  for (int i = 0; i < pyRes->parms.size(); i++) {
    printElement(ss, i, colWidth);
    printElement(ss, pyRes->parms[i], colWidth);
    ss << std::endl;
  }

  ss << "cov" << std::endl;
  int matSize = sqrt(pyRes->cov.size());
  for (int i = 0; i < matSize; i++) {
    for (int j = 0; j < matSize; j++) {
      printElement(ss, pyRes->cov[i * matSize + j], largeColWidth);
    }
    ss << std::endl;
  }

  ss << "dist_numE:" << pyRes->dist_numE << std::endl;
  ss << "model_df:" << pyRes->model_df << std::endl;
  ss << "bmd:" << pyRes->bmd << std::endl;
  ss << "fixedLSC:" << pyRes->fixedLSC << std::endl;
  ss << "LL:" << pyRes->LL << std::endl;
  ss << "combPVal:" << pyRes->combPVal << std::endl;

  // structs
  ss << printBmdsStruct(&pyRes->bmdsRes, false);
  ss << printBmdsStruct(&pyRes->litter, false);
  ss << printBmdsStruct(&pyRes->boot, false);
  ss << printBmdsStruct(&pyRes->reduced, false);
  ss << printBmdsStruct(&pyRes->srData, false);

  if (print) std::cout << ss.str() << std::endl;

  return ss.str();
}

double get_median(Eigen::VectorXd v) {
  // Sort elements using standard library algorithms
  std::sort(v.data(), v.data() + v.size());

  int size = v.size();
  if (size == 0) return 0;
  if (size % 2 == 0) {
    return (v[size / 2 - 1] + v[size / 2]) / 2.0;
  } else {
    return v[size / 2];
  }
}

Eigen::RowVectorXd colwise_median(const Eigen::MatrixXd &mat) {
  Eigen::RowVectorXd medians(mat.cols());
  for (int i = 0; i < mat.cols(); ++i) {
    medians(i) = get_median(mat.col(i));
  }
  return medians;
}

Eigen::RowVectorXd colwise_valid_row_median(const Eigen::MatrixXd &mat) {
  std::vector<int> valid_rows;
  valid_rows.reserve(mat.rows());
  for (int row = 0; row < mat.rows(); ++row) {
    bool valid = true;
    for (int col = 0; col < mat.cols(); ++col) {
      if (!std::isfinite(mat(row, col))) {
        valid = false;
        break;
      }
    }
    if (valid) valid_rows.push_back(row);
  }

  Eigen::RowVectorXd medians(mat.cols());
  if (valid_rows.empty()) {
    medians.setConstant(BMDS_MISSING);
    return medians;
  }

  for (int col = 0; col < mat.cols(); ++col) {
    Eigen::VectorXd values(valid_rows.size());
    for (int row_idx = 0; row_idx < valid_rows.size(); ++row_idx) {
      values(row_idx) = mat(valid_rows[row_idx], col);
    }
    medians(col) = get_median(values);
  }
  return medians;
}
