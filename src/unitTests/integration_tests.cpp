// integration_tests.cpp
//
#include "integration_tests.h"

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "priors.h"

bool showResultsOverride = false;

int run_all_integrationTests() {
  std::cout << "Running integration tests" << std::endl;
  runPythonDichoAnalysis();
  runPythonContAnalysis();
  runPythonMultitumorAnalysis();
  runDichoLoudAnalysis();
  runContLoudAnalysis();
  return 0;
}

void runPythonDichoAnalysis() {
  dich_model model = d_multistage;
  int modelType = 1;
  bool restricted = true;
  int BMD_type = 1;
  int degree = 3;
  double BMR = 0.1;
  double alpha = 0.05;
  bool countAllParmsOnBoundary = false;
  std::vector<double> D{0, 50, 100, 150, 200};
  std::vector<double> Y{0, 5, 30, 65, 90};
  std::vector<double> N{100, 100, 100, 100, 100};

  struct python_dichotomous_analysis anal;
  struct python_dichotomous_model_result res;
  createDichoAnalysisStructs(
      model, modelType, restricted, BMD_type, degree, BMR, alpha, countAllParmsOnBoundary, D, Y, N,
      &anal, &res
  );

  pythonBMDSDicho(&anal, &res);

  //  std::cout<<"BMDL:"<<std::fixed<<std::setprecision(std::numeric_limits<double>::max_digits10)<<res.bmdsRes.BMDL<<std::endl;
  //  std::cout<<"BMDU:"<<std::fixed<<std::setprecision(std::numeric_limits<double>::max_digits10)<<res.bmdsRes.BMDU<<std::endl;
  expect_true(essentiallyEqual(res.bmdsRes.BMD, 63.87112737, 1e-5));
  expect_true(essentiallyEqual(res.bmdsRes.BMDL, 52.25978596, 1e-5));
  expect_true(essentiallyEqual(res.bmdsRes.BMDU, 72.12607466, 1e-5));
  expect_true(essentiallyEqual(res.bmdsRes.AIC, 358.473749, 1e-5));

  //  printDichoModResult(&anal, &res, showResultsOverride);
}

void runPythonContAnalysis() {
  cont_model model = exp_5;
  int modelType = 1;
  bool restricted = true;
  enum distribution dist = normal;
  bool detectAdvDir = true;
  int BMD_type = 2;
  double BMRF = 1.0;
  double alpha = 0.05;

  std::vector<double> D{0, 25, 50, 100, 200};
  std::vector<double> Y{6.0, 5.2, 2.4, 1.1, 0.75};
  std::vector<double> N{20, 20, 19, 20, 20};
  std::vector<double> SD{1.2, 1.1, 0.81, 0.74, 0.66};
  bool suffStat = true;
  bool isIncreasing = false;

  int degree = 2;  // only needed for polynomial

  python_continuous_analysis anal;
  python_continuous_model_result res;

  createContAnalysisStructs(
      model, modelType, restricted, dist, detectAdvDir, isIncreasing, BMD_type, BMRF, degree, alpha,
      suffStat, D, Y, N, SD, &anal, &res
  );

  pythonBMDSCont(&anal, &res);

  expect_true(essentiallyEqual(res.bmdsRes.BMD, 26.24922097, 1e-5));
  expect_true(essentiallyEqual(res.bmdsRes.BMDL, 20.89755113, 1e-5));
  expect_true(essentiallyEqual(res.bmdsRes.BMDU, 32.93440820, 1e-5));
  expect_true(essentiallyEqual(res.bmdsRes.AIC, 272.3713766, 1e-5));
  //  printContModResult(&anal, &res, showResultsOverride);
}

void runPythonMultitumorAnalysis() {
  int BMD_type = 1;  // 1 = extra ; added otherwise
  double BMR = 0.1;
  double alpha = 0.05;

  // data
  std::vector<double> doses1 = {0, 50, 100, 150, 200};
  std::vector<double> Y1 = {0, 5, 30, 65, 90};
  std::vector<double> n_group1 = {100, 100, 100, 100, 100};
  std::vector<double> doses2 = {0, 50, 100, 150, 200};
  std::vector<double> Y2 = {5, 10, 33, 67, 93};
  std::vector<double> n_group2 = {100, 100, 100, 100, 100};
  std::vector<double> doses3 = {0, 50, 100, 150, 200};
  std::vector<double> Y3 = {1, 68, 78, 88, 98};
  std::vector<double> n_group3 = {100, 100, 100, 100, 100};

  std::vector<std::vector<double>> doses;
  std::vector<std::vector<double>> Y;
  std::vector<std::vector<double>> n_group;
  doses.push_back(doses1);
  doses.push_back(doses2);
  doses.push_back(doses3);
  Y.push_back(Y1);
  Y.push_back(Y2);
  Y.push_back(Y3);
  n_group.push_back(n_group1);
  n_group.push_back(n_group2);
  n_group.push_back(n_group3);

  std::vector<int> dataSize = {5, 5, 5};
  std::vector<int> degree = {0, 0, 0};

  struct python_multitumor_analysis anal;
  struct python_multitumor_result res;

  createMultitumorAnalysis(BMD_type, BMR, alpha, doses, n_group, Y, dataSize, degree, &anal, &res);

  // run MSCombo
  pythonBMDSMultitumor(&anal, &res);
}

void runDichoLoudAnalysis() {
  // enum dich_model {
  // d_hill = 1,
  // d_gamma = 2,
  // d_logistic = 3,
  // d_loglogistic = 4,
  // d_logprobit = 5,
  // d_multistage = 6,
  // d_probit = 7,
  // d_qlinear = 8,
  // d_weibull = 9
  std::vector<int> models = {3};

  std::vector<double> D = {0, 50, 100, 150, 200};
  std::vector<double> Y = {0, 5, 30, 65, 90};
  std::vector<double> N = {100, 100, 100, 100, 100};

  int BMD_type = 1;  // 1 = extra ; added otherwise
  double BMR = 0.1;
  double alpha = 0.05;
  int weightOption = 3;  // 1 - WAIC, 2 - int factor, 3 - average of 1 & 2

  int iter = 20000;
  int burnin = 4000;
  int chains = 4;
  long seed = 0;

  struct python_dichotomousMA_analysis ma_info;
  struct python_dichotomousMA_result ma_res;
  createDichoLoudAnalysisStructs(
      models, BMD_type, BMR, alpha, weightOption, iter, burnin, chains, seed, D, Y, N, &ma_info,
      &ma_res
  );

  pythonBMDSLoud(&ma_info, &ma_res);

  expect_true(essentiallyEqual(ma_res.bmdsRes.BMD_MA, 68.1009, 1e-4));
  expect_true(essentiallyEqual(ma_res.bmdsRes.BMDL_MA, 60.3179, 1e-4));
  expect_true(essentiallyEqual(ma_res.bmdsRes.BMDU_MA, 76.1664, 1e-4));
}

void runContLoudAnalysis() {
  // Available models
  // hill = 6,
  // exp_3 = 3,
  // exp_5 = 5,
  // power = 8,
  // funl = 10,
  // polynomial = 666,
  // l_hill_efsa = 20,
  // l_invexp_efsa = 21,
  // l_lognormal_efsa = 22,
  // l_gamma_efsa = 23,
  // l_lms_efsa = 24

  std::vector<int> models = {8, 8, 3, 3, 3, 5, 5, 5, 6, 6};
  std::vector<int> dists = {1, 2, 1, 2, 3, 1, 2, 3, 1, 2};

  std::vector<double> D = {0, 25, 50, 75, 100};
  std::vector<double> Y = {6, 8, 13, 25, 30};
  std::vector<double> N = {20, 20, 20, 20, 20};
  std::vector<double> SD = {4, 4.3, 3.8, 4.4, 3.7};

  bool suffStat = true;
  int datatype = loud_datatype::l_summary;
  bool isIncreasing = false;  // Automatic detection must override this for the increasing means.
  bool detectAdvDir = true;
  double alpha = 0.05;
  int weightOption = 1;  // 1 - WAIC, 2 - int factor, 3 - average of 1 & 2
  int priorCols = 5;
  double BMRF = 1.0;  // 1.0;
  int BMD_type = 2;   // 1=absdev, 2 = stddev, 3 = reldev, 4 = pt, 5 = extra, 6 = hybrid_extra, 7 =
                      // hybrid_added   from src/include/cmodeldefs.h
  int iter = 20000;
  int burnin = 4000;
  int chains = 4;
  long seed = 123456;

  struct python_continuousMA_analysis ma_info;
  struct python_continuousMA_result ma_res;
  createContLoudAnalysisStructs(
      models, dists, BMD_type, BMRF, alpha, weightOption, iter, burnin, chains, seed, suffStat,
      datatype, isIncreasing, detectAdvDir, D, Y, N, SD, &ma_info, &ma_res
  );

  pythonBMDSLoud(&ma_info, &ma_res);

  expect_true(ma_info.pyCA.isIncreasing);
  auto &draws = ma_res.bmd_dist;
  expect_true(draws.size() == iter * chains);
  const bool valid =
      std::all_of(draws.begin(), draws.end(), [](double d) { return std::isfinite(d) && d > 0.0; });
  expect_true(valid);
  if (draws.empty() || !valid) return;
  std::sort(draws.begin(), draws.end());

  // Check interpolation against this run's draws. Seeded model selection and
  // floating-point sampling can produce different draws across toolchains.
  auto check_quantile = [&](const char *name, double q, double reported, double reference) {
    const double index = q * (draws.size() - 1);
    const auto lo = static_cast<size_t>(std::floor(index));
    const auto hi = static_cast<size_t>(std::ceil(index));
    const double expected = draws[lo] + (index - lo) * (draws[hi] - draws[lo]);
    const auto below = std::lower_bound(draws.begin(), draws.end(), reference) - draws.begin();
    const double rank = static_cast<double>(below) / draws.size();
    std::cout << "Continuous LOUD " << name << " = " << reported << ", draw quantile = " << expected
              << ", reference rank = " << rank << std::endl;
    expect_true(essentiallyEqual(reported, expected, 1e-10));
    // The fixed reference must still fall within half a percentile of the target.
    expect_true(std::abs(rank - q) <= 0.005);
  };
  // Continuous LOUD lognormal priors use model-specific bounds.
  check_quantile("BMD", 0.5, ma_res.bmdsRes.BMD_MA, 37.6596);
  check_quantile("BMDL", alpha, ma_res.bmdsRes.BMDL_MA, 28.1941);
  check_quantile("BMDU", 1.0 - alpha, ma_res.bmdsRes.BMDU_MA, 45.1682);
}

// Helper routines

void printDichoModResult(
    struct python_dichotomous_analysis *pyAnal, struct python_dichotomous_model_result *pyRes,
    bool showResultsOverride
) {
  if (pyRes->bmdsRes.validResult && showResultsOverride) {
    std::cout << "Valid Result" << std::endl;
    printf("\nBenchmark Dose\n");
    printf("max: %f\n", pyRes->max);
    printf("BMD: %f\n", pyRes->bmdsRes.BMD);
    printf("BMDL: %f\n", pyRes->bmdsRes.BMDL);
    printf("BMDU: %f\n", pyRes->bmdsRes.BMDU);
    printf("AIC: %f\n", pyRes->bmdsRes.AIC);
    printf("LPP: %f\n", pyRes->bmdsRes.BIC_equiv);
    printf("P-value: %f\n", pyRes->gof.p_value);
    printf("DOF: %f\n", pyRes->gof.df);
    printf("Chi^2: %f\n", pyRes->bmdsRes.chisq);

    printf("\nModel Parameters\n");
    printf("# of parms: %d\n", pyAnal->parms);
    printf("parm, estimate, bounded, std.err., lower conf, upper conf\n");
    for (int i = 0; i < pyAnal->parms; i++) {
      printf(
          "%d, %.10f, %s, %f, %f, %f\n", i, pyRes->parms[i],
          pyRes->bmdsRes.bounded[i] ? "true" : "false", pyRes->bmdsRes.stdErr[i],
          pyRes->bmdsRes.lowerConf[i], pyRes->bmdsRes.upperConf[i]
      );
    }

    printf("\ncov matrix\n");
    for (int i = 0; i < pyAnal->parms * pyAnal->parms; i++) {
      printf("%d, %f\n", i, pyRes->cov[i]);
    }

    printf("\nGoodness of Fit\n");
    printf("Dose, EstProb, Expected, Observed, Size, ScaledRes\n");
    for (int i = 0; i < pyRes->gof.n; i++) {
      printf(
          "%f, %f, %f, %f, %f, %f\n", pyAnal->doses[i], pyRes->gof.expected[i] / pyAnal->n_group[i],
          pyRes->gof.expected[i], pyAnal->Y[i], pyAnal->n_group[i], pyRes->gof.residual[i]
      );
    }
    printf("\nError bars\n");
    for (int i = 0; i < pyRes->gof.n; i++) {
      printf("%f, %f\n", pyRes->gof.ebLower[i], pyRes->gof.ebUpper[i]);
    }

    printf("\nAnalysis of Deviance\n");
    printf("  Model,   LL,    #parms,   deviance,   test DF,  pval\n");
    printf("Full Model,  %f,  %d,  -,  -,  NA\n", pyRes->aod.fullLL, pyRes->aod.nFull);
    printf(
        "Fitted Model,  %f,  %d,  %f,  %d,  %f\n", pyRes->aod.fittedLL, pyRes->aod.nFit,
        pyRes->aod.devFit, pyRes->aod.dfFit, pyRes->aod.pvFit
    );
    printf(
        "Reduced Model,  %f,  %d,  %f,  %d,  %f\n", pyRes->aod.redLL, pyRes->aod.nRed,
        pyRes->aod.devRed, pyRes->aod.dfRed, pyRes->aod.pvRed
    );

    printf("\nBMD Dist:\n");
    for (int i = 0; i < pyRes->dist_numE; i++) {
      printf(
          "i:%d, perc:%f, dist:%f\n", i, pyRes->bmd_dist[i + pyRes->dist_numE], pyRes->bmd_dist[i]
      );
    }
  } else {
    printf("\nModel was not run\n");
  }
}

void printContModResult(
    struct python_continuous_analysis *anal, struct python_continuous_model_result *res,
    bool showResultsOverride
) {
  if (res->bmdsRes.validResult && showResultsOverride) {
    if (anal->detectAdvDir) {
      printf("auto adverse direction: %s\n", anal->isIncreasing ? "increasing" : "decreasing");
    }

    printf("\n\n");
    printf("prior after adj by model code:\n");
    for (int i = 0; i < anal->prior_cols * anal->parms; i++) {
      printf("%.20f\n", anal->prior[i]);
    }

    printf("\n\n----------OUTPUT-----------\n");
    printf("tlink BMDSres.validResult = %s\n", res->bmdsRes.validResult ? "valid" : "invalid");

    printf("\nBenchmark Dose\n");
    printf("max:  %f\n", res->max);
    printf("BMD:  %f\n", res->bmdsRes.BMD);
    printf("Matt's BMD:  %f\n", res->bmd);
    printf("BMDL: %f\n", res->bmdsRes.BMDL);
    printf("BMDU: %f\n", res->bmdsRes.BMDU);
    printf("AIC:  %f\n", res->bmdsRes.AIC);
    printf("LPP: %f\n", res->bmdsRes.BIC_equiv);
    printf("Test 4 P-value: %f\n", res->aod.TOI.pVal[3]);
    printf("DOF: %f\n", res->aod.TOI.DF[3]);
    printf("ChiSq: %f\n", res->bmdsRes.chisq);

    printf("\nModel Parameters\n");
    printf("# of parms: %d\n", anal->parms);
    printf("parm, estimate, bounded, std.err., lower conf, upper conf\n");
    for (int i = 0; i < anal->parms; i++) {
      printf(
          "%d, %.20f, %s, %f, %f, %f\n", i, res->parms[i],
          res->bmdsRes.bounded[i] ? "true" : "false", res->bmdsRes.stdErr[i],
          res->bmdsRes.lowerConf[i], res->bmdsRes.upperConf[i]
      );
      printf("bounded %d = %s\n", i, res->bmdsRes.bounded[i] ? "true" : "false");
    }

    printf("\nGoodness of Fit\n");
    printf("res.gof.n = %d\n", res->gof.n);
    printf("Dose, Size, EstMed, CalcMed, ObsMean, EstSD, CalcSD, ObsSD, SR\n");
    for (int i = 0; i < res->gof.n; i++) {
      printf(
          "%f, %f, %f, %f, %f, %f, %f, %f, %f\n", res->gof.dose[i], res->gof.size[i],
          res->gof.estMean[i], res->gof.calcMean[i], res->gof.obsMean[i], res->gof.estSD[i],
          res->gof.calcSD[i], res->gof.obsSD[i], res->gof.res[i]
      );
    }
    printf("\nError Bars\n");
    for (int i = 0; i < res->gof.n; i++) {
      printf("%f, %f\n", res->gof.ebLower[i], res->gof.ebUpper[i]);
    }

    printf("\nLikelihoods of Interest\n");
    for (int i = 0; i < 5; i++) {
      printf(
          "i:%d, LL:%f, nParms:%d, AIC:%f\n", i, res->aod.LL[i], res->aod.nParms[i], res->aod.AIC[i]
      );
    }
    printf("additive constant:%f\n", res->aod.addConst);

    printf("\nTests of Interest:\n");
    for (int i = 0; i < 4; i++) {
      printf(
          "i:%d, llRatio:%f, DF:%f, pVal:%f\n", i, res->aod.TOI.llRatio[i], res->aod.TOI.DF[i],
          res->aod.TOI.pVal[i]
      );
    }

    printf("\nBMD Dist:\n");
    for (int i = 0; i < res->dist_numE; i++) {
      printf("i:%d, perc:%f, dist:%f\n", i, res->bmd_dist[i + res->dist_numE], res->bmd_dist[i]);
    }
  }
}

std::vector<double> getMultitumorPrior(int degree, int prior_cols) {
  int numParms = 2;  // 2 parameters for multistage cancer G & B
  // initial values for multistage 2
  std::vector<double> prG(prRFreqMultistageCancerG, prRFreqMultistageCancerG + prior_cols);
  std::vector<double> prB(prRFreqMultistageCancerB, prRFreqMultistageCancerB + prior_cols);

  std::vector<double> pr;
  for (int i = 0; i < prior_cols; i++) {
    pr.push_back(prG[i]);
    for (int j = 0; j < degree; j++) {
      pr.push_back(prB[i]);
    }
  }
  return pr;
}

void createDichoAnalysisStructs(
    dich_model model, int modelType, bool restricted, int BMD_type, int degree, double BMR,
    double alpha, bool countAllParmsOnBoundary, std::vector<double> &D, std::vector<double> &Y,
    std::vector<double> &N, python_dichotomous_analysis *anal, python_dichotomous_model_result *res
) {
  int prCols = 5;
  int dist_numE = 200;

  int numDataRows = D.size();
  int numElementsY = Y.size();
  int numElementsN = N.size();
  if (numDataRows != numElementsY || numElementsY != numElementsN) {
    std::cout << "Number of data elements are not consistent" << std::endl
              << "Exiting Code" << std::endl;
    exit(-1);
  }

  // define priors/parameter constraints
  int numParms;
  // printf("model = %d\n",model);
  switch (model) {
    case d_hill:
      numParms = 4;
      break;
    case d_gamma:
      numParms = 3;
      break;
    case d_logistic:
      numParms = 2;
      break;
    case d_loglogistic:
      numParms = 3;
      break;
    case d_logprobit:
      numParms = 3;
      break;
    case d_multistage:
      // numParms = 2 + degree;
      numParms = 1 + degree;
      break;
    case d_probit:
      numParms = 2;
      break;
    case d_qlinear:
      numParms = 2;
      break;
    case d_weibull:
      numParms = 3;
      break;
    default:
      printf("error in numParms\n");
      return;
  }

  // std::vector<double> prior;
  if (modelType == 1) {
    // frequentist
    if (restricted) {
      switch (model) {
        case d_hill:
          anal->model = d_hill;
          anal->prior = prRFreqDHill;
          break;
        case d_gamma:
          anal->model = d_gamma;
          anal->prior = prRFreqGamma;
          break;
        case d_logistic:
          printf("error with restricted logistic model\n");
          return;
          break;
        case d_loglogistic:
          anal->model = d_loglogistic;
          anal->prior = prRFreqLogLogistic;
          break;
        case d_logprobit:
          anal->model = d_logprobit;
          anal->prior = prRFreqLogProbit;
          break;
        case d_multistage:
          anal->model = d_multistage;
          if (degree == 1) {
            anal->prior = prRFreqMulti1;
          } else if (degree == 2) {
            anal->prior = prRFreqMulti2;
          } else if (degree == 3) {
            anal->prior = prRFreqMulti3;
          } else if (degree == 4) {
            anal->prior = prRFreqMulti4;
          } else if (degree == 5) {
            anal->prior = prRFreqMulti5;
          }
          break;
        case d_probit:
          printf("error with restricted probit model\n");
          return;
          break;
        case d_qlinear:
          printf("error with restricted QLinear model\n");
          return;
          break;
        case d_weibull:
          anal->model = d_weibull;
          anal->prior = prRFreqWeibull;
          break;
        default:
          printf("error with restricted models\n");
          return;
      }
    } else {
      // unrestricted
      switch (model) {
        case d_hill:
          anal->model = d_hill;
          anal->prior = prUFreqDHill;
          break;
        case d_gamma:
          anal->model = d_gamma;
          anal->prior = prUFreqGamma;
          break;
        case d_logistic:
          anal->model = d_logistic;
          anal->prior = prUFreqLogistic;
          break;
        case d_loglogistic:
          anal->model = d_loglogistic;
          anal->prior = prUFreqLogLogistic;
          break;
        case d_logprobit:
          anal->model = d_logprobit;
          anal->prior = prUFreqLogProbit;
          break;
        case d_multistage:
          anal->model = d_multistage;
          if (degree == 1) {
            anal->prior = prUFreqMulti1;
          } else if (degree == 2) {
            anal->prior = prUFreqMulti2;
          } else if (degree == 3) {
            anal->prior = prUFreqMulti3;
          } else if (degree == 4) {
            anal->prior = prUFreqMulti4;
          } else if (degree == 5) {
            anal->prior = prUFreqMulti5;
          }
          break;
        case d_probit:
          anal->model = d_probit;
          anal->prior = prUFreqProbit;
          break;
        case d_qlinear:
          anal->model = d_qlinear;
          anal->prior = prUFreqQLinear;
          break;
        case d_weibull:
          anal->model = d_weibull;
          anal->prior = prUFreqWeibull;
          break;
        default:
          printf("error with restricted models\n");
          return;
      }
    }
  } else {
    // bayesian
    switch (model) {
      case d_hill:
        anal->model = d_hill;
        anal->prior = prBayesianDHill;
        break;
      case d_gamma:
        anal->model = d_gamma;
        anal->prior = prBayesianGamma;
        break;
      case d_logistic:
        anal->model = d_logistic;
        anal->prior = prBayesianLogistic;
        return;
        break;
      case d_loglogistic:
        anal->model = d_loglogistic;
        anal->prior = prBayesianLogLogistic;
        break;
      case d_logprobit:
        anal->model = d_logprobit;
        anal->prior = prBayesianLogProbit;
        break;
      case d_multistage:
        anal->model = d_multistage;
        if (degree == 1) {
          anal->prior = prBayesianMulti1;
        } else if (degree == 2) {
          anal->prior = prBayesianMulti2;
        } else if (degree == 3) {
          anal->prior = prBayesianMulti3;
        } else if (degree == 4) {
          anal->prior = prBayesianMulti4;
        } else if (degree == 5) {
          anal->prior = prBayesianMulti5;
        }
        break;
      case d_probit:
        anal->model = d_probit;
        anal->prior = prBayesianProbit;
        break;
      case d_qlinear:
        anal->model = d_qlinear;
        anal->prior = prBayesianQLinear;
        break;
      case d_weibull:
        anal->model = d_weibull;
        anal->prior = prBayesianWeibull;
        break;
      default:
        printf("error with restricted models\n");
        return;
    }
  }

  // declare analysis
  anal->BMD_type = BMD_type;
  anal->BMR = BMR;
  anal->alpha = alpha;
  anal->parms = numParms;
  anal->Y = Y;
  anal->n_group = N;
  anal->doses = D;
  anal->prior_cols = prCols;
  anal->n = numDataRows;
  anal->degree = degree;
  anal->countAllParmsOnBoundary = countAllParmsOnBoundary;

  res->model = anal->model;
  res->dist_numE = dist_numE;
  res->nparms = anal->parms;
  res->parms.assign(res->nparms, BMDS_MISSING);
  res->cov.assign(res->nparms * res->nparms, BMDS_MISSING);
  res->bmd_dist.assign(res->dist_numE * 2, BMDS_MISSING);

  return;
}

void createContAnalysisStructs(
    cont_model model, int modelType, bool restricted, distribution dist, bool detectAdvDir,
    bool isIncreasing, int BMD_type, double BMRF, int degree, double alpha, bool suffStat,
    std::vector<double> &D, std::vector<double> &Y, std::vector<double> &N, std::vector<double> &SD,
    python_continuous_analysis *anal, python_continuous_model_result *res
) {
  int prCols = 5;
  int dist_numE = 200;

  int numDataRows = D.size();
  int numElementsY = Y.size();
  int numElementsN = N.size();
  if (suffStat) {
    int numElementsN = N.size();
    int numElementsSD = SD.size();
    if (numDataRows != numElementsY || numElementsY != numElementsN ||
        numElementsN != numElementsSD) {
      printf("Number of data elements are not consistent\nExiting Code\n");
      exit(-1);
    }
  } else {
    if (numDataRows != numElementsY) {
      printf("Number of data elements are not consistent\nExiting Code\n");
      exit(-1);
    }
  }

  // define priors/parameter constraints
  int numParms;
  switch (model) {
    case hill:
      numParms = 6;
      break;
    case exp_3:
      // numParms = 5;
      // break;
    case exp_5:
      numParms = 6;
      break;
    case power:
      numParms = 5;
      break;
    case funl:
      numParms = 0;  // FIX THIS
      break;
    case polynomial:
      numParms = 3 + degree;
      break;
    default:
      printf("error in numParms\n");
      return;
  }
  if (dist == normal || dist == log_normal) {
    numParms -= 1;
  }

  if (modelType == 1) {
    // frequentist
    if (restricted) {
      switch (model) {
        case hill:
          anal->model = hill;
          if (dist == normal || dist == log_normal) {
            // normal
            anal->prior = prRFreqHillNormal;
          } else {
            //} else if (dist == normal_ncv){
            // normal NCV
            anal->prior = prRFreqHillNormalNCV;
            //} else {
            //  //lognormal
            //  anal.prior = prRFreqHillLognormal;
          }
          break;
        case exp_3:
          anal->model = exp_3;
          //          if (dist == normal || dist == log_normal){
          //            anal.prior = prRFreqExp5Normal;
          //          } else {
          //            anal.prior = prRFreqExp5NormalNCV;
          //          }
          if (dist == normal) {
            anal->prior = prRFreqExp5Normal;
          } else if (dist == normal_ncv) {
            anal->prior = prRFreqExp5NormalNCV;
          } else {
            anal->prior = prRFreqExp5Lognormal;
          }
          break;
        case exp_5:
          anal->model = exp_5;
          //          if (dist == normal || dist == log_normal){
          //            anal.prior = prRFreqExp5Normal;
          //          } else {
          //            anal.prior = prRFreqExp5NormalNCV;
          //          }
          if (dist == normal) {
            anal->prior = prRFreqExp5Normal;
          } else if (dist == normal_ncv) {
            anal->prior = prRFreqExp5NormalNCV;
          } else {
            anal->prior = prRFreqExp5Lognormal;
          }
          break;
        case power:
          anal->model = power;
          if (dist == normal || dist == log_normal) {
            anal->prior = prRFreqPower;
          } else {
            anal->prior = prRFreqPowerNCV;
          }
          break;
        case funl:
          break;
        case polynomial:
          printf("choosing polynomial model\n");
          anal->model = polynomial;
          anal->degree = degree;
          if (detectAdvDir) {
            if (dist == normal || dist == log_normal) {
              printf("using advDir auto normal or log_normal dist priors\n");
              if (degree == 1) {
                anal->prior = prRFreqPoly1;
              } else if (degree == 2) {
                anal->prior = prRFreqPoly2;
              } else if (degree == 3) {
                anal->prior = prRFreqPoly3;
              } else if (degree == 4) {
                anal->prior = prRFreqPoly4;
              } else if (degree == 5) {
                anal->prior = prRFreqPoly5;
              } else {
                printf("poly restricted normal/lognormal degree error\n");
                return;
              }
            } else {
              printf("using advDir auto normal_ncv dist priors\n");
              if (degree == 1) {
                anal->prior = prRFreqPoly1NCV;
              } else if (degree == 2) {
                anal->prior = prRFreqPoly2NCV;
              } else if (degree == 3) {
                anal->prior = prRFreqPoly3NCV;
              } else if (degree == 4) {
                anal->prior = prRFreqPoly4NCV;
              } else if (degree == 5) {
                anal->prior = prRFreqPoly5NCV;
              } else {
                printf("poly restricted normal NCV degree error\n");
                return;
              }
            }
          } else {
            if (anal->isIncreasing) {
              if (dist == normal || dist == log_normal) {
                printf("using advDir up normal or log_normal dist priors\n");
                if (degree == 1) {
                  anal->prior = prRFreqPoly1Up;
                } else if (degree == 2) {
                  anal->prior = prRFreqPoly2Up;
                } else if (degree == 3) {
                  anal->prior = prRFreqPoly3Up;
                } else if (degree == 4) {
                  anal->prior = prRFreqPoly4Up;
                } else if (degree == 5) {
                  anal->prior = prRFreqPoly5Up;
                } else {
                  printf("poly restricted normal/lognormal degree error\n");
                  return;
                }
              } else {
                printf("using advDir up normal_ncv dist priors\n");
                if (degree == 1) {
                  anal->prior = prRFreqPoly1NCVUp;
                } else if (degree == 2) {
                  anal->prior = prRFreqPoly2NCVUp;
                } else if (degree == 3) {
                  anal->prior = prRFreqPoly3NCVUp;
                } else if (degree == 4) {
                  anal->prior = prRFreqPoly4NCVUp;
                } else if (degree == 5) {
                  anal->prior = prRFreqPoly5NCVUp;
                } else {
                  printf("poly restricted normal NCV degree error\n");
                  return;
                }
              }

            } else {
              if (dist == normal || dist == log_normal) {
                printf("using advDir down normal or log_normal dist priors\n");
                if (degree == 1) {
                  anal->prior = prRFreqPoly1Down;
                } else if (degree == 2) {
                  anal->prior = prRFreqPoly2Down;
                } else if (degree == 3) {
                  printf("using prRFreqPoly3Down\n");
                  anal->prior = prRFreqPoly3Down;
                } else if (degree == 4) {
                  anal->prior = prRFreqPoly4Down;
                } else if (degree == 5) {
                  anal->prior = prRFreqPoly5Down;
                } else {
                  printf("poly restricted normal/lognormal degree error\n");
                  return;
                }
              } else {
                printf("using advDir down normal_ncv dist priors\n");
                if (degree == 1) {
                  anal->prior = prRFreqPoly1NCVDown;
                } else if (degree == 2) {
                  anal->prior = prRFreqPoly2NCVDown;
                } else if (degree == 3) {
                  anal->prior = prRFreqPoly3NCVDown;
                } else if (degree == 4) {
                  anal->prior = prRFreqPoly4NCVDown;
                } else if (degree == 5) {
                  anal->prior = prRFreqPoly5NCVDown;
                } else {
                  printf("poly restricted normal NCV degree error\n");
                  return;
                }
              }
            }
          }
          break;
        default:
          printf("error with restricted models\n");
          return;
      }
    } else {
      // unrestricted
      switch (model) {
        case hill:
          anal->model = hill;
          if (dist == normal) {
            // normal
            anal->prior = prUFreqHillNormal;
          } else if (dist == normal_ncv) {
            // normal NCV
            anal->prior = prUFreqHillNormalNCV;
          } else {
            // lognormal
            anal->prior = prUFreqHillLognormal;
          }
          break;
        case exp_3:
          printf("cannot run unrestricted exponential models\n");
          return;
          // break;
        case exp_5:
          printf("cannot run unrestricted exponential models\n");
          return;
          // break;
        case power:
          anal->model = power;
          if (dist == normal || dist == log_normal) {
            anal->prior = prUFreqPower;
          } else {
            anal->prior = prUFreqPowerNCV;
          }
          break;

        case funl:
          break;
        case polynomial:
          printf("choosing polynomial model\n");
          anal->model = polynomial;
          anal->degree = degree;
          // if (detectAdvDir){
          if (dist == normal || dist == log_normal) {
            printf("anal->prior with normal or lognormal dist\n");
            if (degree == 1) {
              anal->prior = prUFreqPoly1;
            } else if (degree == 2) {
              anal->prior = prUFreqPoly2;
            } else if (degree == 3) {
              anal->prior = prUFreqPoly3;
            } else if (degree == 4) {
              anal->prior = prUFreqPoly4;
            } else if (degree == 5) {
              anal->prior = prUFreqPoly5;
            } else {
              printf("poly unrestricted normal/lognormal degree error\n");
              return;
            }
          } else {
            if (degree == 1) {
              anal->prior = prUFreqPoly1NCV;
            } else if (degree == 2) {
              anal->prior = prUFreqPoly2NCV;
            } else if (degree == 3) {
              anal->prior = prUFreqPoly3NCV;
            } else if (degree == 4) {
              anal->prior = prUFreqPoly4NCV;
            } else if (degree == 5) {
              anal->prior = prUFreqPoly5NCV;
            } else {
              printf("poly restricted normal NCV degree error\n");
              return;
            }
          }
          //}
          break;
        default:
          printf("error with unrestricted model\n");
          return;
      }
    }
  } else {
    // bayesian
    switch (model) {
      case hill:
        anal->model = hill;
        if (dist == normal || dist == log_normal) {
          // normal
          anal->prior = prBayesianHill;
        } else {
          // normal NCV
          anal->prior = prBayesianHillNCV;
        }
        break;
      case exp_3:
        anal->model = exp_3;
        if (dist == normal || dist == log_normal) {
          // normal
          anal->prior = prBayesianExp5;
        } else {
          // normal NCV
          anal->prior = prBayesianExp5NCV;
        }
        break;
      case exp_5:
        anal->model = exp_5;
        if (dist == normal || dist == log_normal) {
          // normal
          anal->prior = prBayesianExp5;
        } else {
          // normal NCV
          anal->prior = prBayesianExp5NCV;
        }
        break;
      case power:
        anal->model = power;
        if (dist == normal || dist == log_normal) {
          // normal
          anal->prior = prBayesianPower;
        } else {
          // normal NCV
          anal->prior = prBayesianPowerNCV;
        }
        break;
      case funl:
        anal->model = funl;
        printf("FUNL model has not been implemented in BMDS\n");
        break;
      case polynomial:
        anal->model = polynomial;
        anal->degree = degree;
        if (dist == normal || dist == log_normal) {
          // normal
          printf("using Bayesian normal or log_normal dist priors\n");
          if (degree == 1) {
            anal->prior = prBayesianPoly1;
          } else if (degree == 2) {
            anal->prior = prBayesianPoly2;
          } else if (degree == 3) {
            anal->prior = prBayesianPoly3;
          } else if (degree == 4) {
            anal->prior = prBayesianPoly4;
          } else if (degree == 5) {
            anal->prior = prBayesianPoly5;
          } else {
            printf("poly restricted normal/lognormal degree error\n");
            return;
          }
        } else {
          // normal NCV
          printf("using Bayesian normal_ncv dist priors\n");
          if (degree == 1) {
            anal->prior = prBayesianPoly1NCV;
          } else if (degree == 2) {
            anal->prior = prBayesianPoly2NCV;
          } else if (degree == 3) {
            anal->prior = prBayesianPoly3NCV;
          } else if (degree == 4) {
            anal->prior = prBayesianPoly4NCV;
          } else if (degree == 5) {
            anal->prior = prBayesianPoly5NCV;
          } else {
            printf("poly restricted normal/lognormal degree error\n");
            return;
          }
        }
        break;
    }
  }

  // declare analysis
  anal->Y = Y;
  anal->n = numDataRows;
  if (suffStat) {
    anal->n_group = N;
    anal->sd = SD;
  }
  anal->doses = D;
  anal->disttype = dist;
  if (!detectAdvDir) {
    anal->isIncreasing = isIncreasing;
  }

  anal->alpha = alpha;
  anal->BMD_type = BMD_type;  // 1=absdev, 2 = stddev, 3 = reldev, 4 = pt, 5 = extra, 6 =
                              // hybrid_extra. See src/include/cmodeldefs.h.
  anal->BMR = BMRF;
  anal->samples = 0;  // num MCMC samples
  anal->tail_prob = 0.01;
  anal->suff_stat = suffStat;
  anal->parms = numParms;
  anal->prior_cols = prCols;
  anal->transform_dose = 0;
  anal->restricted = restricted;
  anal->detectAdvDir = detectAdvDir;

  res->model = anal->model;
  res->nparms = anal->parms;
  res->dist_numE = dist_numE;
  res->parms.assign(res->nparms, BMDS_MISSING);
  res->cov.assign(res->nparms * res->nparms, BMDS_MISSING);
  res->bmd_dist.assign(res->dist_numE * 2, BMDS_MISSING);

  struct BMDS_results BMDSres;
  // set all parms as unbounded initially
  for (int i = 0; i < anal->parms; i++) {
    BMDSres.bounded.push_back(false);
    ;
    BMDSres.stdErr.push_back(BMDS_MISSING);
    BMDSres.lowerConf.push_back(BMDS_MISSING);
    BMDSres.upperConf.push_back(BMDS_MISSING);
  }
  BMDSres.BMD = BMDS_MISSING;
  BMDSres.BMDU = BMDS_MISSING;
  BMDSres.BMDL = BMDS_MISSING;
  BMDSres.AIC = BMDS_MISSING;
  res->bmdsRes = BMDSres;

  struct continuous_GOF gof;
  int nGOF;
  if (anal->suff_stat) {
    nGOF = anal->n;
  } else {
    // determine number of unique dose groups
    nGOF = 1;
    for (int i = 1; i < anal->n; i++) {
      int j = 0;
      for (j = 0; j < i; j++) {
        if (anal->doses[i] == anal->doses[j]) break;
      }
      if (i == j) nGOF++;
    }
  }
  res->gof = gof;

  struct continuous_AOD aod;
  std::vector<double> LL(5);
  std::vector<int> nParms(5);
  std::vector<double> AIC(5);
  double addConst;
  aod.LL = LL;
  aod.nParms = nParms;
  aod.AIC = AIC;
  aod.addConst = addConst;

  std::vector<double> llRatio(4);
  std::vector<double> DF(4);
  std::vector<double> pVal(4);
  struct testsOfInterest TOI;

  TOI.llRatio = llRatio;
  TOI.DF = DF;
  TOI.pVal = pVal;
  aod.TOI = TOI;
  res->aod = aod;

  return;
}

void createDichoLoudAnalysisStructs(
    std::vector<int> &models, int BMD_type, double BMR, double alpha, int weightOption, int iter,
    int burnin, int chains, long seed, std::vector<double> &D, std::vector<double> &Y,
    std::vector<double> &N, python_dichotomousMA_analysis *ma_info,
    python_dichotomousMA_result *ma_res
) {
  int datatype = l_dichotomous;
  int numDataRows = D.size();
  int nmodels = models.size();

  struct python_dichotomous_analysis anal{};
  anal.BMR = BMR;
  anal.alpha = alpha;
  anal.Y = Y;
  anal.n_group = N;
  anal.doses = D;
  anal.n = numDataRows;
  anal.samples = iter;
  anal.burnin = burnin;
  anal.chains = chains;

  int prCols = 5;

  std::vector<int> priorCols(nmodels, prCols);
  std::vector<int> numParms;
  std::vector<std::vector<double>> pr;
  double *prArray;

  std::vector<double> curPR;
  int prSize;
  ma_info->prior_cols = priorCols;
  ma_info->models = models;
  // ma_info->datatype = datatype;
  ma_info->weightOption = weightOption;
  ma_info->seed = seed;
  ma_info->nmodels = nmodels;
  ma_info->pyDA = anal;
  // assign default priors
  ma_info->priors = createDefaultDichoPriors(ma_info);
  for (int i = 0; i < nmodels; i++) {
    int prSize = ma_info->priors[i].size();
    numParms.push_back(prSize / prCols);
  }

  ma_info->actual_parms = numParms;

  // std::vector<python_dichotomous_model_result> res(numModels);
  std::vector<python_dichotomous_model_result> res(nmodels);
  for (int i = 0; i < nmodels; i++) {
    res[i].model = models[i];
    res[i].nparms = numParms[i];
    res[i].parms.assign(res[i].nparms, BMDS_MISSING);
  }

  // struct python_dichotomousMA_result ma_res;
  ma_res->nmodels = nmodels;
  ma_res->models = res;

  struct BMDSMA_results bmdsRes;
  bmdsRes.BMD.assign(nmodels, BMDS_MISSING);
  bmdsRes.BMDL.assign(nmodels, BMDS_MISSING);
  bmdsRes.BMDU.assign(nmodels, BMDS_MISSING);
  bmdsRes.ebLower.assign(anal.n, BMDS_MISSING);
  bmdsRes.ebUpper.assign(anal.n, BMDS_MISSING);
  bmdsRes.BMD_MA = BMDS_MISSING;
  bmdsRes.BMDL_MA = BMDS_MISSING;
  bmdsRes.BMDU_MA = BMDS_MISSING;

  ma_res->bmdsRes = bmdsRes;
}

void createContLoudAnalysisStructs(
    std::vector<int> &models, std::vector<int> &dists, int BMD_type, double BMRF, double alpha,
    int weightOption, int iter, int burnin, int chains, long seed, bool suffStat, int datatype,
    bool isIncreasing, bool detectAdvDir, std::vector<double> &D, std::vector<double> &Y,
    std::vector<double> &N, std::vector<double> &SD, python_continuousMA_analysis *ma_info,
    python_continuousMA_result *ma_res
) {
  size_t numDataRows = D.size();
  int nmodels = models.size();

  // check data array sizes for consistency
  if (suffStat) {
    if (numDataRows != Y.size() || Y.size() != N.size() || N.size() != SD.size()) {
      printf("Number of data elements are not consistent\nExiting Code\n");
      exit(-1);
    }
  } else {
    if (numDataRows != Y.size()) {
      printf("Number of data elements are not consistent\nExiting Code\n");
      exit(-1);
    }
  }

  struct python_continuous_analysis anal;
  anal.Y = Y;
  anal.n = numDataRows;
  if (suffStat) {
    anal.n_group = N;
    anal.sd = SD;
  }
  anal.doses = D;
  if (!detectAdvDir) {
    anal.isIncreasing = isIncreasing;
  }

  anal.n = numDataRows;
  anal.detectAdvDir = detectAdvDir;
  anal.BMD_type = BMD_type;
  anal.BMR = BMRF;
  anal.suff_stat = suffStat;
  anal.isIncreasing = isIncreasing;
  anal.detectAdvDir = detectAdvDir;
  anal.samples = iter;
  anal.burnin = burnin;
  anal.chains = chains;
  anal.alpha = alpha;
  anal.Y = Y;
  anal.n_group = N;
  anal.sd = SD;
  anal.doses = D;

  int prCols = 5;
  anal.prior_cols = prCols;
  anal.parms = 0;  // this is not used, but needed to pass validation checks

  std::vector<int> priorCols(nmodels, prCols);
  std::vector<int> numParms;
  std::vector<std::vector<double>> pr;
  double *prArray;

  std::vector<double> curPR;
  int prSize;
  ma_info->prior_cols = priorCols;
  ma_info->models = models;
  ma_info->loud_dist_type = dists;
  ma_info->seed = seed;
  ma_info->nmodels = nmodels;
  ma_info->pyCA = anal;
  ma_info->datatype = datatype;
  ma_info->weightOption = weightOption;

  // assign default priors
  ma_info->priors = createDefaultPriors(ma_info);
  for (int i = 0; i < nmodels; i++) {
    int prSize = ma_info->priors[i].size();
    numParms.push_back(prSize / prCols);
  }

  ma_info->actual_parms = numParms;

  std::vector<python_continuous_model_result> res(nmodels);
  for (int i = 0; i < nmodels; i++) {
    res[i].model = models[i];
    res[i].nparms = numParms[i];
    res[i].parms.assign(res[i].nparms, BMDS_MISSING);
    res[i].cov.assign(res[i].nparms * res[i].nparms, BMDS_MISSING);
  }

  ma_res->nmodels = nmodels;
  ma_res->models = res;

  struct BMDSMA_results bmdsRes;
  bmdsRes.BMD.assign(nmodels, BMDS_MISSING);
  bmdsRes.BMDL.assign(nmodels, BMDS_MISSING);
  bmdsRes.BMDU.assign(nmodels, BMDS_MISSING);
  bmdsRes.ebLower.assign(anal.n, BMDS_MISSING);
  bmdsRes.ebUpper.assign(anal.n, BMDS_MISSING);
  bmdsRes.BMD_MA = BMDS_MISSING;
  bmdsRes.BMDL_MA = BMDS_MISSING;
  bmdsRes.BMDU_MA = BMDS_MISSING;

  ma_res->bmdsRes = bmdsRes;
}

void createMultitumorAnalysis(
    int BMD_type, double BMR, double alpha, std::vector<std::vector<double>> doses,
    std::vector<std::vector<double>> N, std::vector<std::vector<double>> Y,
    std::vector<int> dataSize, std::vector<int> degree, python_multitumor_analysis *anal,
    python_multitumor_result *res
) {
  enum dich_model model = d_multistage;
  bool restricted = true;
  int dist_numE = 200;
  int prCols = 5;

  int numDatasets = Y.size();
  anal->ndatasets = numDatasets;
  anal->n = dataSize;
  anal->degree = degree;
  anal->BMR = BMR;
  anal->BMD_type = BMD_type;
  anal->alpha = alpha;
  anal->prior_cols = prCols;

  res->ndatasets = anal->ndatasets;

  // create individual models analyses
  std::vector<std::vector<python_dichotomous_analysis>> models;
  int count = 0;

  for (int dataset = 0; dataset < numDatasets; dataset++) {
    int numDataRows = Y[dataset].size();
    struct python_dichotomous_analysis modAnal;
    modAnal.model = d_multistage;
    modAnal.BMD_type = BMD_type;
    modAnal.BMR = BMR;
    modAnal.alpha = alpha;
    modAnal.prior_cols = prCols;

    struct python_dichotomous_model_result modRes;
    modRes.model = modAnal.model;
    modRes.dist_numE = dist_numE;

    std::vector<python_dichotomous_analysis> modGroup;
    std::vector<python_dichotomous_model_result> modResGroup;

    // Individual model construction
    // declare analysis
    modAnal.parms = 1 + degree[dataset];
    modAnal.Y = Y[dataset];
    modAnal.n_group = N[dataset];
    modAnal.doses = doses[dataset];
    modAnal.n = numDataRows;

    if (degree[dataset] == 0) {
      // handle autoselect degree
      count = 0;
      // run models from degree = 1 to k-1, where k=number of dose groups
      for (int deg = 1; deg < anal->n[dataset]; deg++) {
        modAnal.degree = deg;
        modAnal.prior = getMultitumorPrior(modAnal.degree, modAnal.prior_cols);
        modAnal.parms = modAnal.degree + 1;
        modRes.nparms = modAnal.parms;
        modRes.parms.assign(modRes.nparms, BMDS_MISSING);
        modRes.cov.assign(modRes.nparms * modRes.nparms, BMDS_MISSING);
        modRes.bmd_dist.assign(modRes.dist_numE * 2, BMDS_MISSING);
        modGroup.push_back(modAnal);
        modResGroup.push_back(modRes);
        count++;
      }
    } else {
      modAnal.degree = degree[dataset];
      modAnal.prior = getMultitumorPrior(modAnal.degree, modAnal.prior_cols);
      modRes.nparms = modAnal.parms;
      modRes.parms.assign(modRes.nparms, BMDS_MISSING);
      modRes.cov.assign(modRes.nparms * modRes.nparms, BMDS_MISSING);
      modRes.bmd_dist.assign(modRes.dist_numE * 2, BMDS_MISSING);
      modGroup.push_back(modAnal);
      modResGroup.push_back(modRes);
      count = 1;
    }

    anal->nmodels.push_back(count);
    anal->models.push_back(modGroup);
    res->nmodels.push_back(count);
    res->models.push_back(modResGroup);
  }

  return;
}
