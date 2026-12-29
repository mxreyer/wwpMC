#ifndef FORMCALC_HPP
#define FORMCALC_HPP

#include <complex>

// interface of the FormCalc-generated code (squaredme.a, util.a)
extern "C" {
void squaredme_(double *result, const long long int *helicities, const int *flags);
void vecset_(const int *index, const double *mass, const double *length,
             const double *ex, const double *ey, const double *ez);

// parameters of the FormCalc SM model as declared in model_sm.h; Mf[generation][type] with
// type = neutrino, charged lepton, up-type quark, down-type quark
extern struct SMParameters {
  std::complex<double> CKM[3][3];
  double Mf[3][4], Mf2[3][4];
  double MW, MZ, MH, Alfa;
} smpara_;

// Fortran common block /momspec/ filled by VecSet. util.a declares it for a single particle only,
// so it has to be defined here with the size needed for all 5 particles.
double momspec_[5][12];
}

// all fermions are massless except the electron and the top quark (MT in model_sm.h)
inline void setSMParameters(double mW, double mZ, double mH, double mE, double alpha) {
  for (int g = 0; g < 3; g++) {
    smpara_.CKM[g][g] = 1.;
  }
  smpara_.Mf[0][1] = mE;
  smpara_.Mf[2][2] = 172.;
  for (int g = 0; g < 3; g++) {
    for (int t = 0; t < 4; t++) {
      smpara_.Mf2[g][t] = smpara_.Mf[g][t] * smpara_.Mf[g][t];
    }
  }
  smpara_.MW = mW;
  smpara_.MZ = mZ;
  smpara_.MH = mH;
  smpara_.Alfa = alpha;
}

#endif
