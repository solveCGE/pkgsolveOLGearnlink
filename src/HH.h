#pragma once

struct HHCohortCache {
  ___COLVECFIXED___ lambda_prof;
  ___COLVECFIXED___ Cons_prof;
  ___COLVECFIXED___ ell_prof;
  ___COLVECFIXED___ gp_over_g;
  ___COLVECFIXED___ earn_coeff;
  ___COLVECFIXED___ r_over_g;
};

void HHall(int starttime, bool calibinit, double scaleA, int nthrds, DataOLG& dataOLG);
void HHfinalize(int starttime, int nthrds, DataOLG& dataOLG);
void HH(int sage0, int z0, int maxiter, double stol, double atol, DataOLG& dataOLG);
double HH_root(double lambdain, int sage0, int z0, DataOLG& dataOLG, const HHCohortCache& cache);
