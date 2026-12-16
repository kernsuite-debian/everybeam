#include <aocommon/matrix2x2.h>
#include <iostream>

int main(int argc, char* argv[]) {
#ifdef USE_AVX_MATRIX
  std::cout << "1";
#else
  std::cout << "0";
#endif
  return 0;
}
