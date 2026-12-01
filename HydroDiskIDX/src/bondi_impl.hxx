/* bondi_impl.hxx
 *
 * Relativistic Bondi accretion onto a single Schwarzschild black hole: the
 * spherically symmetric, isentropic, hydrostationary solution of
 *
 *     d (rho u^r) / dr = 0
 *
 * with  P = K rho^Gamma  and  P = (Gamma-1) u , where K is fixed by the
 * location of the sonic point. There is no Bondi solution for a spinning hole,
 * so the geometry is implicitly assumed to be non-spinning.
 *
 * Ported from src/old_carpet_code/Hydro_Bondi.c. The per-radius Newton-Raphson
 * solve keeps all of its original fallbacks (retry from the sonic-point value,
 * then creep outwards from the sonic point), so these routines are host only
 * and the Bondi grid loop runs on the host.
 */

#ifndef HYDRODISK_BONDI_IMPL_HXX
#define HYDRODISK_BONDI_IMPL_HXX

#include <cctk.h>

#include <cmath>

#include "diskid.hxx"

namespace HydroDisk {

/* Newton-Raphson parameters */
constexpr int MAX_NEWT_ITER_B = 30;
constexpr int EXTRA_NEWT_ITER_B = 2;
constexpr CCTK_REAL NEWT_TOL_B = 1.0e-15;
constexpr CCTK_REAL MIN_NEWT_TOL_B = 1.0e-10;
/* Relative residual that counts as a root even if the Newton step has stopped
   shrinking; see the comment at the end of gnr_bondi(). */
constexpr CCTK_REAL RESID_TOL_B = 1.0e-12;
constexpr CCTK_REAL SMALL_BONDI = 1.0e-20;

/* Solution-determining parameters plus the sonic-point reference values that
   the conservation equations (Shapiro & Teukolsky G.21, G.22) are written
   against. */
struct bondi_params {
  CCTK_REAL M;
  CCTK_REAL Mdot;
  CCTK_REAL rs; /* radius of the sonic point */
  CCTK_REAL gam;
  CCTK_REAL cs_sq, cs;
  CCTK_REAL vs_sq, vs;
  CCTK_REAL rhos;
  CCTK_REAL hs;
  CCTK_REAL K;    /* P = K rho^gam */
  CCTK_REAL Qdot; /* Bernoulli constant */
};

/***************************************************************************
 set_bondi_parameters():
   -- values of the hydrodynamic quantities at the sonic point, which serve as
      the reference point for the conservation equations.
***************************************************************************/
inline bondi_params set_bondi_parameters(const CCTK_REAL M,
                                        const CCTK_REAL Mdot,
                                        const CCTK_REAL rs_in,
                                        const CCTK_REAL gam,
                                        const bool verbose) {
  bondi_params bp;

  bp.M = M;
  bp.Mdot = Mdot;
  bp.rs = rs_in;
  bp.gam = gam;

  bp.cs_sq = M / (2.0 * bp.rs - 3.0 * M);

  if (bp.cs_sq > (gam - 1.0)) {
    bp.cs_sq = gam - 1.0;
    bp.rs = 0.5 * M * (3.0 + 1.0 / bp.cs_sq);
    CCTK_VWARN(CCTK_WARN_ALERT,
               "HydroDiskIDX: r_sonicpt_bondi is too small for this adiabatic "
               "index; moving the sonic point from %.15e to %.15e",
               rs_in, bp.rs);
  }

  bp.cs = sqrt(bp.cs_sq);
  bp.vs_sq = M / (2.0 * bp.rs);
  bp.vs = sqrt(bp.vs_sq);
  bp.rhos = bp.Mdot / (4.0 * M_PI * bp.vs * bp.rs * bp.rs);
  bp.hs = 1.0 / (1.0 - bp.cs_sq / (gam - 1.0));
  bp.K = bp.hs * bp.cs_sq * pow(bp.rhos, -(gam - 1.0)) / gam;
  bp.Qdot = bp.hs * bp.hs * (1.0 - 3.0 * bp.vs_sq);

  if (verbose) {
    CCTK_VINFO("HydroDiskIDX: Bondi solution parameters");
    CCTK_VINFO("  M = %.16e, Mdot = %.16e, rs = %.16e", bp.M, bp.Mdot, bp.rs);
    CCTK_VINFO("  vs = %.16e, cs = %.16e, rhos = %.16e", bp.vs, bp.cs, bp.rhos);
    CCTK_VINFO("  hs = %.16e, K = %.16e, Qdot = %.16e", bp.hs, bp.K, bp.Qdot);
    CCTK_VINFO("  Gamma = %.16e", bp.gam);
  }

  return bp;
}

/******************************************************************************
 bondi_resid():
   -- residual and Jacobian of the second Bondi conservation equation at fixed
      radius, solved for rho.
***********************************************************************************/
inline void bondi_resid(const CCTK_REAL rho, const CCTK_REAL r,
                        const bondi_params &bp, CCTK_REAL &resid,
                        CCTK_REAL &jac, CCTK_REAL &dx, CCTK_REAL &f,
                        CCTK_REAL &df) {
  const CCTK_REAL hp = bp.K * bp.gam * pow(rho, bp.gam - 2.0); /* dh/drho */
  const CCTK_REAL h = 1.0 + hp * rho / (bp.gam - 1.0);
  const CCTK_REAL v = bp.Mdot / (4.0 * M_PI * r * r * rho);
  const CCTK_REAL vp = -v / rho; /* dv/drho */
  const CCTK_REAL term = 1.0 - 2.0 * bp.M / r + v * v;

  resid = -bp.Qdot + h * h * term;
  jac = 2.0 * h * (hp * term + h * v * vp);
  dx = -resid / jac;
  f = 0.5 * resid * resid;
  df = -2.0 * f;
}

/************************************************************
  gnr_bondi():
    -- Newton-Raphson iteration for rho at a fixed radius, with the same
       "physicality" condition (rho > 0) as the original.
*****************************************************************/
inline int gnr_bondi(CCTK_REAL &rho, const CCTK_REAL r,
                     const bondi_params &bp) {
  CCTK_REAL errx = 1.0;
  CCTK_REAL f = 1.0;
  CCTK_REAL df = 1.0;
  CCTK_REAL resid = 0.0;
  CCTK_REAL jac = 0.0;
  CCTK_REAL dx = 0.0;

  int i_extra = 0;
  int doing_extra = 0;
  int n_iter = 0;

  bool keep_iterating = true;
  while (keep_iterating) {

    bondi_resid(rho, r, bp, resid, jac, dx, f, df);

    /* no line search */
    rho += dx;

    /* always measure the relative error in the independent variable */
    errx = (rho == 0.0) ? fabs(dx) : fabs(dx / rho);

    /* keep the new value physical */
    rho = (rho == 0.0) ? SMALL_BONDI : fabs(rho);

    /* once converged, do a couple of extra iterations before stopping */
    if ((fabs(errx) <= NEWT_TOL_B) && (doing_extra == 0) &&
        (EXTRA_NEWT_ITER_B > 0)) {
      doing_extra = 1;
    }

    if (doing_extra == 1) {
      i_extra++;
    }

    if (((fabs(errx) <= NEWT_TOL_B) && (doing_extra == 0)) ||
        (i_extra > EXTRA_NEWT_ITER_B) || (n_iter >= (MAX_NEWT_ITER_B - 1))) {
      keep_iterating = false;
    }

    n_iter++;
  }

  /* residual at the value of rho we ended up with */
  bondi_resid(rho, r, bp, resid, jac, dx, f, df);

  /* check for untrapped divergences */
  if (!std::isfinite(f) || !std::isfinite(df) || !std::isfinite(rho)) {
    return 2;
  }

  /* At the sonic point the Jacobian of the Bernoulli residual vanishes -- that
     is what makes the point sonic -- so the Newton step stops shrinking while
     the residual is already at round-off, and the step-size test above can
     never be satisfied. Accept the root whenever the residual itself is
     converged; note that rho can only be determined to sqrt(machine epsilon)
     there, since the residual is quadratically flat in rho. */
  if (fabs(resid) <= RESID_TOL_B * (fabs(bp.Qdot) + 1.0e-100)) {
    return 0;
  }

  if (fabs(errx) > MIN_NEWT_TOL_B) {
    return 1;
  }

  return 0;
}

/***************************************************************************
 find_bondi_solution():
   -- density, internal energy density and the magnitude of the radial
      component of the 4-velocity at radius r. Note that v is a magnitude, so
      the caller has to set u^r = -v.

   -- rho is used as the initial guess on input if it is positive. Returns the
      error status of the root finder (0 on success).
***************************************************************************/
inline int find_bondi_solution(const CCTK_REAL r, CCTK_REAL &rho, CCTK_REAL &u,
                               CCTK_REAL &v, const bondi_params &bp) {
  constexpr int ntries = 10000;

  /* analytic estimate, used as the initial guess and as the first retry */
  CCTK_REAL ur;
  if (r < bp.rs) {
    ur = pow(r, -0.5);
  } else {
    ur = 0.5 * pow(r, -1.5);
  }
  const CCTK_REAL rho_guess = bp.Mdot / (4.0 * M_PI * r * r * ur);

  /* take the sonic-point value near the sonic point, the estimate elsewhere */
  if (rho < 0.0) {
    if (r > 0.9 * bp.rs && r < 1.1 * bp.rs) {
      rho = bp.rhos;
    } else {
      rho = rho_guess;
    }
  }

  int retval = gnr_bondi(rho, r, bp);

  /* retry from the analytic guess */
  if (retval) {
    rho = rho_guess;
    retval = gnr_bondi(rho, r, bp);
  }

  /* still no luck: creep from the known sonic-point solution to the point we
     actually want */
  if (retval) {
    const CCTK_REAL dr = (r - bp.rs) / (1.0 * (ntries - 1));

    rho = bp.rhos;
    CCTK_REAL r_sol = bp.rs;

    for (int itry = 1; itry < ntries; itry++) {
      r_sol += dr;

      retval = gnr_bondi(rho, r_sol, bp);

      if (retval) {
        return 10;
      }
    }

    retval = gnr_bondi(rho, r, bp);

    if (retval) {
      return 11;
    }
  }

  u = bp.K * pow(rho, bp.gam) / (bp.gam - 1.0);
  v = bp.Mdot / (4.0 * M_PI * r * r * rho);

  if (u <= 0.0) {
    retval = -1;
  }

  return retval;
}

/***********************************************************************************
  calc_vel_bondi():
   -- 4-velocity in the Cartesian coordinates of the grid, built from the
      magnitude of the radial component of the 4-velocity in Boyer-Lindquist
      coordinates.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
calc_vel_bondi(const coord_t coords, const CCTK_REAL vtmp,
               const CCTK_REAL x[NDIM], const CCTK_REAL x_spher[NDIM],
               CCTK_REAL ucon[NDIM], const bh_params &bh) {
  CCTK_REAL ucon_bl[NDIM] = {0.0, 0.0, 0.0, 0.0};
  CCTK_REAL ucon_ks[NDIM];
  CCTK_REAL gcov[NDIM][NDIM];
  CCTK_REAL dxc_dxs[NDIM][NDIM];

  ucon_bl[RR] = -vtmp;

  /* time component of the 4-velocity from the normalization u.u = -1 */
  bl_gcov_func(x_spher, gcov, bh);
  setutcon(ucon_bl, gcov);

  for (int i = 0; i < NDIM; ++i) {
    ucon[i] = 0.0;
  }

  switch (coords) {

  case coord_t::boyer_lindquist: {
    dxc_dxs_bl_calc(x, x_spher, dxc_dxs, bh);
    for (int i = 0; i < NDIM; ++i) {
      for (int j = 0; j < NDIM; ++j) {
        ucon[i] += dxc_dxs[i][j] * ucon_bl[j];
      }
    }
    break;
  }

  case coord_t::kerr_schild: {
    bl_to_ks_con(x_spher, ucon_bl, ucon_ks, bh);
    dxc_dxs_ks_calc(x, x_spher, dxc_dxs, bh);
    for (int i = 0; i < NDIM; ++i) {
      for (int j = 0; j < NDIM; ++j) {
        ucon[i] += dxc_dxs[i][j] * ucon_ks[j];
      }
    }
    break;
  }

  case coord_t::isotropic: {
    /* Boyer-Lindquist -> isotropic radial coordinate transformation */
    const CCTK_REAL r_iso = x_spher[TT];
    ucon_bl[RR] /= 1.0 + 0.25 * (bh.asq - bh.Msq) / (r_iso * r_iso);
    dxc_dxs_iso_calc(x, x_spher, dxc_dxs, bh);
    for (int i = 0; i < NDIM; ++i) {
      for (int j = 0; j < NDIM; ++j) {
        ucon[i] += dxc_dxs[i][j] * ucon_bl[j];
      }
    }
    break;
  }
  }
}

} // namespace HydroDisk

#endif // HYDRODISK_BONDI_IMPL_HXX
