#pragma once

#include <cmath>
#include <iomanip>
#include <iostream>

inline int test_failures = 0;

#define expect_true(arg)                                                                      \
  do {                                                                                        \
    if (!(arg)) {                                                                             \
      ++test_failures;                                                                        \
      std::cout << "Unexpected false at " << __FILE__ << ", " << __LINE__ << ", " << __func__ \
                << ": " << #arg << std::endl;                                                 \
    }                                                                                         \
  } while (false);

bool essentiallyEqual(double a, double b, double epsilon);
