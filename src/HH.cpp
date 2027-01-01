#include <RcppEigen.h>
// [[Rcpp::depends(RcppEigen)]]

#include <omp.h>
// [[Rcpp::plugins(openmp)]]

#include "support.h"
#include "HH.h"

void HHall(int starttime, bool calibinit, double scaleA, int nthrds, DataOLG& dataOLG) {
#include "auto/dataOLG_unpack.h"

#pragma omp parallel for num_threads(nthrds) schedule(dynamic, 16)
  for (int z0 = starttime; z0 <= ncoh; ++z0) {
    if (z0 <= nag - fag + starttime - 1) {
      if (calibinit) {
        Az.col(z0 - 1) = Av0;
      }
      Az(nag - 1 - (z0 - starttime), z0 - 1) *= scaleA;
      HH(nag - (z0 - starttime), z0, 30, 1e-10, 0.1, dataOLG);
    } else {
      HH(fag, z0, 30, 1e-10, 0.1, dataOLG);
    }
  }
}

// Compute post-convergence labor disutility once after solveOLG converges
void HHfinalize(int starttime, int nthrds, DataOLG& dataOLG) {
#include "auto/dataOLG_unpack.h"

#pragma omp parallel for num_threads(nthrds) schedule(static)
  for (int z0 = starttime; z0 <= ncoh; ++z0) {
    const int z    = z0 - 1;
    const int sage = (z0 <= nag - fag + starttime - 1) ? (nag - (z0 - starttime) - 1) : (fag - 1);
    const auto s   = Eigen::seq(sage, nag - 1);

#include "auto/dataOLG_unpack_coh.h"

    // ell^((1 + sigL) / sigL) = ell * ell^(1 / sigL) = ell * (w * (1 - tauW + penslink) * theta * lambda / parlv0)
    dis_totz(s) = (sigL / (1.0 + sigL)) * (ellz(s) * wz(s) * (1.0 - tauWz(s) + penslinkz(s)) * thetaz(s) * lambdaz(s)) - parlv1(s);
  }
}

void HH(int sage0, int z0, int maxiter, double stol, double atol, DataOLG& dataOLG) {
  const int sage = sage0 - 1;
  const int z    = z0 - 1;

#include "auto/dataOLG_unpack_coh.h"

  const auto s      = Eigen::seq(sage, nag - 1);
  const double beta = 1.0 / (1.0 + rho);

  // Precompute lambdain-independent cohort profiles once per cohort per outer iteration
  pcz(s) = 1.0 + tauCz(s);

  // PENSION POINTS SHADOW PRICE: solve backward in age
  eta_tilz(nag - 1) = (1.0 - notretz(nag - 1)) * (1.0 - tauWz(nag - 1)) * sigcutz(nag - 1);
  for (int a = nag - 2; a >= sage; --a) {
    eta_tilz(a) = (1.0 - notretz(a)) * (1.0 - tauWz(a)) * sigcutz(a) +
                  Gpz(a) / (1.0 + rz(a)) * eta_tilz(a + 1);
  }
  if (sage < nag - 1) {
    const auto s_prev = Eigen::seq(sage, nag - 2);
    const auto s_next = Eigen::seq(sage + 1, nag - 1);
    penslinkz(s_prev) = Gpz(s_prev) / (1.0 + rz(s_prev)) * mz(s_prev) * eta_tilz(s_next);
  }
  penslinkz(nag - 1) = 0.0;

  // EFFECTIVE TAX ON LABOR
  efftax_ellz(s) = (tauCz(s) + tauWz(s) - penslinkz(s)) / pcz(s);

  // Precompute relative Euler, consumption, hours, pension, and asset factors
  HHCohortCache cache;
  cache.lambda_prof(sage) = 1.0;
  if (sage < nag - 1) {
    const auto s_prev = Eigen::seq(sage, nag - 2);
    ___COLVECFIXED___ euler_step;
    euler_step(s_prev) = 1.0 / (beta * gamz(s_prev) * fast_pow(Gz(s_prev), -1.0 / sigma) * (1.0 + rz(s_prev)));
    for (int a = sage; a < nag - 1; ++a) {
      cache.lambda_prof(a + 1) = cache.lambda_prof(a) * euler_step(a);
    }
    cache.gp_over_g(s_prev)  = Gpz(s_prev) / Gz(s_prev);
    cache.earn_coeff(s_prev) = mz(s_prev) * notretz(s_prev) * thetaz(s_prev) * wz(s_prev);
    cache.r_over_g(s_prev)   = (1.0 + rz(s_prev)) / Gz(s_prev);
  }
  cache.Cons_prof(s) = fast_pow(pcz(s) * cache.lambda_prof(s), -sigma);
  cache.ell_prof(s)  = fast_pow((wz(s) * (1.0 - tauWz(s) + penslinkz(s)) * thetaz(s) * cache.lambda_prof(s)) / parlv0(s), sigL);

  double err            = std::numeric_limits<double>::infinity();
  int iter              = 0;
  int trys              = 0;
  const double stepsize = 1e-6;  // for numerical gradient

  static constexpr double lambdatrys[7] = {1.0, 0.5, 1.5, 0.25, 1.25, 0.1, 1.0};
  static constexpr int maxtrys          = 7;
  bool while_continue                   = true;

  double lambdazsave, lambdaz0 = 0.0, lambdaz1 = 0.0, lambdaz2 = 0.0, f0 = 0.0, f1 = 0.0, f2 = 0.0;
  bool breakwhile;
  int iterpertry;

  while (while_continue) {
    while_continue = false;
    lambdazsave    = lambdaz(sage);

    while (((err > stol) || (std::abs(Savz(nag - 1)) > atol)) && (trys < maxtrys)) {
      trys++;
      iterpertry = 0;
      lambdaz1   = lambdazsave * lambdatrys[trys - 1];

      breakwhile = false;
      while ((err > stol) && (iterpertry < maxiter) && (!breakwhile)) {
        if (iterpertry == 0) {  // Newton step for first iteration
          f2 = HH_root(lambdaz1 + stepsize, sage0, z0, dataOLG, cache);
          iter++;

          if (!std::isfinite(f2)) {
            breakwhile = true;
            break;
          }
          f1 = HH_root(lambdaz1, sage0, z0, dataOLG, cache);
          iter++;

          if (!std::isfinite(f1)) {
            breakwhile = true;
            break;
          }
          lambdaz2 = lambdaz1 - f1 * stepsize / (f2 - f1);
          if (!std::isfinite(lambdaz2) || (lambdaz2 < 0)) {
            breakwhile = true;
            break;
          }
        } else {  // Secant method
          f1 = HH_root(lambdaz1, sage0, z0, dataOLG, cache);
          iter++;

          if (!std::isfinite(f1)) {
            breakwhile = true;
            break;
          }
          lambdaz2 = lambdaz1 - f1 * (lambdaz1 - lambdaz0) / (f1 - f0);
          if (!std::isfinite(lambdaz2) || (lambdaz2 < 0)) {
            breakwhile = true;
            break;
          }
        }
        err      = std::abs(lambdaz2 - lambdaz1);
        lambdaz0 = lambdaz1;
        lambdaz1 = lambdaz2;
        f0       = f1;
        iterpertry++;
      }
    }
  }

  if (std::abs(Savz(nag - 1)) > atol) {
    HH_nonconvz(nag - 1) = 1;  // counter
  }
}

double HH_root(double lambdain, int sage0, int z0, DataOLG& dataOLG, const HHCohortCache& cache) {
  if (!(lambdain > 0.0)) return std::numeric_limits<double>::quiet_NaN();

  const int sage = sage0 - 1;
  const int z    = z0 - 1;

#include "auto/dataOLG_unpack_coh.h"

  const auto s            = Eigen::seq(sage, nag - 1);
  const double cons_scale = std::pow(lambdain, -sigma);
  const double ell_scale  = std::pow(lambdain, sigL);

  // EULER EQUATION, CONSUMPTION & HOURS SUPPLY
  lambdaz(s) = lambdain * cache.lambda_prof(s);
  Consz(s)   = cons_scale * cache.Cons_prof(s);
  ellz(s)    = ell_scale * cache.ell_prof(s);

  // PENSION POINTS: solve forward in age
  for (int a = sage; a < nag - 1; ++a) {
    pearnz(a + 1) = cache.gp_over_g(a) * (pearnz(a) + cache.earn_coeff(a) * ellz(a));
  }
  pz(s) = sigcutz(s) * pearnz(s) + pflatz(s);

  // NET LABOR AND PENSION INCOME
  yz(s) = notretz(s) * (wz(s) * (1.0 - tauWz(s)) * ellz(s) * thetaz(s)) +
          (1.0 - notretz(s)) * (1.0 - tauWz(s)) * pz(s) - taulz(s);

  // ASSETS & SAVINGS: solve forward in age
  Az(0) = 0.0;
  for (int a = sage; a < nag - 1; ++a) {
    Savz(a)   = Az(a) + yz(a) + ivz(a) + abz(a) - pcz(a) * Consz(a);
    Az(a + 1) = cache.r_over_g(a) * Savz(a);
  }
  Savz(nag - 1) = Az(nag - 1) + yz(nag - 1) + ivz(nag - 1) + abz(nag - 1) - pcz(nag - 1) * Consz(nag - 1);

  return Savz(nag - 1);
}
