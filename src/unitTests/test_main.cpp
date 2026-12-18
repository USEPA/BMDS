// test_main.cpp

#include "test_main.h"

#include <cstdlib>

#include "integration_tests.h"
#include "unit_tests.h"

int main() {
  const int unit_status = run_all_unitTests();
  const int integration_status = run_all_integrationTests();
  if (test_failures || unit_status || integration_status) {
    std::cerr << "Failed checks: " << test_failures << std::endl;
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
