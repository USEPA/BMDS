#include "test_func.h"

bool essentiallyEqual(double a, double b, double epsilon) {
  double diff = std::fabs(a - b);
  double threshold = (std::fabs(a) > std::fabs(b) ? std::fabs(b) : std::fabs(a)) * epsilon;
  bool equal = diff <= threshold;

  if (!equal) {
    std::cerr << std::setprecision(15) << "essentiallyEqual failed:\n"
              << "  actual (a):   " << a << "\n"
              << "  expected (b): " << b << "\n"
              << "  diff:         " << diff << " (threshold: " << threshold << ")\n";
  }

  return equal;
}
