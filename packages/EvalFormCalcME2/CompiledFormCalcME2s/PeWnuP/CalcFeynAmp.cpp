#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>

#include "../FormCalc.hpp"

// |M_1|^2 of gamma e- -> W- nu_e gamma for the phase-space point given on the command line
int main(int argc, char **argv) {
  const int n = 5;
  if (argc != 6 + 4 * n) {
    std::cerr << "usage: CalcFeynAmp m_W m_Z m_H m_e alpha p1^0 p1^1 p1^2 p1^3 ... p5^3" << std::endl;
    return 1;
  }
  setSMParameters(atof(argv[1]), atof(argv[2]), atof(argv[3]), atof(argv[4]), atof(argv[5]));

  double masses[n] = {0., smpara_.Mf[0][1], smpara_.MW, 0., 0.};
  for (int k = 0; k < n; k++) {
    double p[3];
    for (int j = 0; j < 3; j++) {
      p[j] = atof(argv[6 + 4 * k + 1 + j]);
    }
    double length = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    double direction[3] = {p[0] / length, p[1] / length, p[2] / length};
    int index = k + 1;
    vecset_(&index, &masses[k], &length, &direction[0], &direction[1], &direction[2]);
  }

  // flags: reset and loop bit; helicities: five bits per particle, 01110 = unpolarized
  const int flags = 0b110;
  const long long int helicities = 0b0111001110011100111001110;
  double result[2] = {0., 0.};
  squaredme_(&result[0], &helicities, &flags);
  std::cout << std::setprecision(16) << result[0] << std::endl;
  return 0;
}
