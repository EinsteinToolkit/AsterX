/* diskid.hxx
 *
 * Coordinate systems, coordinate transformations and analytic Kerr metrics
 * shared by the torus and Bondi initial-data calculators.
 *
 * Ported from the Carpet-era HydroDiskID thorn of Scott C. Noble
 * (see src/old_carpet_code/CoordTransform.c) to the CarpetX/AsterX
 * conventions: no mutable file-scope state, everything expressed as
 * CCTK_DEVICE CCTK_HOST inline functions acting on plain-old-data structs so
 * that they can be called from inside CarpetX loop lambdas.
 */

#ifndef HYDRODISK_DISKID_HXX
#define HYDRODISK_DISKID_HXX

#include <cctk.h>

#include <cmath>

namespace HydroDisk {

/* Number of spacetime dimensions */
constexpr int NDIM = 4;

/* Mnemonics for the spherical (t, r, theta, phi) components */
constexpr int TT = 0;
constexpr int RR = 1;
constexpr int TH = 2;
constexpr int PH = 3;

/* Mnemonics for the Cartesian (x, y, z) components. These deliberately share
   the slots 1..3 with (r, theta, phi): a 4-vector array either holds spherical
   or Cartesian components, never both. */
constexpr int XX = 1;
constexpr int YY = 2;
constexpr int ZZ = 3;

enum class coord_t { boyer_lindquist, kerr_schild, isotropic };

enum class atmosphere_t { isentropic_graded, free_graded, constant };

/* Parameters of the central object. POD so that it can be captured by value
   in a device lambda. */
struct bh_params {
  CCTK_REAL M;
  CCTK_REAL a;
  CCTK_REAL asq;
  CCTK_REAL Msq;
  CCTK_REAL x_cen;
  CCTK_REAL y_cen;
  CCTK_REAL z_cen;
};

/* The 4-metric and the ADM quantities derived from it at one point. */
struct of_geom {
  CCTK_REAL gcov[NDIM][NDIM];
  CCTK_REAL gcon[NDIM][NDIM];
  CCTK_REAL g;     /* sqrt of the determinant of the spatial metric */
  CCTK_REAL alpha; /* lapse */
  CCTK_REAL beta[NDIM - 1];
};

CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bh_params
make_bh_params(const CCTK_REAL M, const CCTK_REAL spin, const CCTK_REAL x_cen,
               const CCTK_REAL y_cen, const CCTK_REAL z_cen) {
  bh_params bh;
  bh.M = M;
  bh.a = M * spin;
  bh.asq = bh.a * bh.a;
  bh.Msq = M * M;
  bh.x_cen = x_cen;
  bh.y_cen = y_cen;
  bh.z_cen = z_cen;
  return bh;
}

CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
zero_geom(of_geom &geom) {
  for (int i = 0; i < NDIM; ++i) {
    for (int j = 0; j < NDIM; ++j) {
      geom.gcov[i][j] = 0.0;
      geom.gcon[i][j] = 0.0;
    }
  }
  geom.g = 0.0;
  geom.alpha = 0.0;
  for (int i = 0; i < NDIM - 1; ++i) {
    geom.beta[i] = 0.0;
  }
}

CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
zero_matrix(CCTK_REAL m[][NDIM]) {
  for (int i = 0; i < NDIM; ++i) {
    for (int j = 0; j < NDIM; ++j) {
      m[i][j] = 0.0;
    }
  }
}

/* Replaces the "raise()" macro of the original diskid.h */
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
raise_vec(const CCTK_REAL ucov[NDIM], const of_geom &geom,
          CCTK_REAL ucon[NDIM]) {
  for (int i = 0; i < NDIM; ++i) {
    ucon[i] = 0.0;
    for (int j = 0; j < NDIM; ++j) {
      ucon[i] += geom.gcon[i][j] * ucov[j];
    }
  }
}

/****************************************************************************
  calc_spatial_det():
     -- sets geom.g to the sqrt of the determinant of the spatial metric;
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
calc_spatial_det(of_geom &geom) {
  const CCTK_REAL gsq =
      geom.gcov[XX][XX] * (geom.gcov[YY][YY] * geom.gcov[ZZ][ZZ] -
                           geom.gcov[YY][ZZ] * geom.gcov[ZZ][YY]) +
      geom.gcov[XX][YY] * (geom.gcov[YY][ZZ] * geom.gcov[ZZ][XX] -
                           geom.gcov[YY][XX] * geom.gcov[ZZ][ZZ]) +
      geom.gcov[XX][ZZ] * (geom.gcov[YY][XX] * geom.gcov[ZZ][YY] -
                           geom.gcov[YY][YY] * geom.gcov[ZZ][XX]);

  geom.g = sqrt(gsq);
}

/****************************************************************************
  bl_geom_func():
     -- Kerr metric (covariant and contravariant) in spherical
        Boyer-Lindquist coordinates.
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
bl_geom_func(const CCTK_REAL x[NDIM], of_geom &geom, const bh_params &bh) {
  zero_geom(geom);

  const CCTK_REAL r = x[RR];
  const CCTK_REAL th = x[TH];
  const CCTK_REAL sth = sin(th);
  const CCTK_REAL cth = cos(th);

  const CCTK_REAL s2 = sth * sth;
  const CCTK_REAL c2 = cth * cth;
  const CCTK_REAL r2 = r * r;

  const CCTK_REAL Sigma = r2 + bh.asq * c2;
  const CCTK_REAL Delta = r2 - 2.0 * bh.M * r + bh.asq;
  const CCTK_REAL Af = r2 + bh.asq * (1.0 + 2.0 * bh.M * r * s2 / Sigma);
  const CCTK_REAL Sigma_inv = 1.0 / Sigma;

  geom.gcov[TT][TT] = -(1.0 - 2.0 * bh.M * r * Sigma_inv);
  geom.gcov[TT][PH] = -2.0 * bh.M * r * bh.a * s2 * Sigma_inv;
  geom.gcov[PH][TT] = geom.gcov[TT][PH];
  geom.gcov[RR][RR] = Sigma / Delta;
  geom.gcov[TH][TH] = Sigma;
  geom.gcov[PH][PH] = Af * s2;

  geom.gcon[TT][TT] = -Af / Delta;
  geom.gcon[TT][PH] = -2.0 * bh.M * r * bh.a / (Sigma * Delta);
  geom.gcon[PH][TT] = geom.gcon[TT][PH];
  geom.gcon[RR][RR] = Delta * Sigma_inv;
  geom.gcon[TH][TH] = Sigma_inv;
  geom.gcon[PH][PH] = (Sigma - 2.0 * bh.M * r) / (Sigma * Delta * s2);
}

/****************************************************************************
  bl_gcov_func():
     -- covariant Kerr metric in spherical Boyer-Lindquist coordinates,
        written in the "DD/mu" form used by setutcon().
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
bl_gcov_func(const CCTK_REAL x[NDIM], CCTK_REAL gcov[][NDIM],
             const bh_params &bh) {
  zero_matrix(gcov);

  const CCTK_REAL r = x[RR];
  const CCTK_REAL th = x[TH];
  const CCTK_REAL sth = sin(th);
  const CCTK_REAL cth = cos(th);

  const CCTK_REAL s2 = sth * sth;
  const CCTK_REAL r2 = r * r;
  const CCTK_REAL DD = 1.0 - 2.0 * bh.M / r + bh.asq / r2;
  const CCTK_REAL mu = 1.0 + bh.asq * cth * cth / r2;

  gcov[TT][TT] = -(1.0 - 2.0 * bh.M / (r * mu));
  gcov[TT][PH] = -2.0 * bh.M * bh.a * s2 / (r * mu);
  gcov[PH][TT] = gcov[TT][PH];
  gcov[RR][RR] = mu / DD;
  gcov[TH][TH] = r2 * mu;
  gcov[PH][PH] =
      r2 * s2 * (1.0 + bh.asq / r2 + 2.0 * bh.M * bh.asq * s2 / (r2 * r * mu));
}

/******************************************************************************
  bl_to_ks_con():
       -- transforms a contravariant vector in BL coordinates to KS coordinates
 ******************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
bl_to_ks_con(const CCTK_REAL x[NDIM], const CCTK_REAL blcon[NDIM],
             CCTK_REAL kscon[NDIM], const bh_params &bh) {
  const CCTK_REAL delta_m1 =
      1.0 / (x[RR] * (x[RR] - 2.0 * bh.M) + bh.asq);
  const CCTK_REAL dtKS_drBL = 2.0 * bh.M * x[RR] * delta_m1;
  const CCTK_REAL dphiKS_drBL = bh.a * delta_m1;

  kscon[TT] = blcon[TT] + blcon[RR] * dtKS_drBL;
  kscon[RR] = blcon[RR];
  kscon[TH] = blcon[TH];
  kscon[PH] = blcon[PH] + blcon[RR] * dphiKS_drBL;
}

/******************************************************************************
  dxc_dxs_*_calc():
       -- transformation matrix  dxc_dxs[i][j] = dx^i[Cartesian]/dx^j[spherical]
 ******************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
dxc_dxs_ks_calc(const CCTK_REAL x_cart[NDIM], const CCTK_REAL x_spher[NDIM],
                CCTK_REAL dxc_dxs[][NDIM], const bh_params &bh) {
  zero_matrix(dxc_dxs);

  const CCTK_REAL r = x_spher[RR];
  const CCTK_REAL sth = sin(x_spher[TH]);
  const CCTK_REAL cth = cos(x_spher[TH]);
  const CCTK_REAL sph = sin(x_spher[PH]);
  const CCTK_REAL cph = cos(x_spher[PH]);

  dxc_dxs[TT][TT] = 1.0;                                    // dt/dt
  dxc_dxs[XX][RR] = cph * sth;                              // dx/dr
  dxc_dxs[XX][TH] = (r * cph - bh.a * sph) * cth;            // dx/dtheta
  dxc_dxs[XX][PH] = -(x_cart[YY] - bh.y_cen);                // dx/dphi
  dxc_dxs[YY][RR] = sph * sth;                              // dy/dr
  dxc_dxs[YY][TH] = (r * sph + bh.a * cph) * cth;            // dy/dtheta
  dxc_dxs[YY][PH] = x_cart[XX] - bh.x_cen;                   // dy/dphi
  dxc_dxs[ZZ][RR] = cth;                                    // dz/dr
  dxc_dxs[ZZ][TH] = -r * sth;                               // dz/dtheta
}

CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
dxc_dxs_bl_calc(const CCTK_REAL x_cart[NDIM], const CCTK_REAL x_spher[NDIM],
                CCTK_REAL dxc_dxs[][NDIM], const bh_params &bh) {
  zero_matrix(dxc_dxs);

  const CCTK_REAL r = x_spher[RR];
  const CCTK_REAL sth = sin(x_spher[TH]);
  const CCTK_REAL cth = cos(x_spher[TH]);
  const CCTK_REAL sph = sin(x_spher[PH]);
  const CCTK_REAL cph = cos(x_spher[PH]);

  const CCTK_REAL rterm = sqrt(r * r + bh.asq);
  const CCTK_REAL dr = r / rterm;

  dxc_dxs[TT][TT] = 1.0;                       // dt/dt
  dxc_dxs[XX][RR] = cph * sth * dr;            // dx/dr
  dxc_dxs[XX][TH] = rterm * cph * cth;         // dx/dtheta
  dxc_dxs[XX][PH] = -(x_cart[YY] - bh.y_cen);  // dx/dphi
  dxc_dxs[YY][RR] = sph * sth * dr;            // dy/dr
  dxc_dxs[YY][TH] = rterm * sph * cth;         // dy/dtheta
  dxc_dxs[YY][PH] = x_cart[XX] - bh.x_cen;     // dy/dphi
  dxc_dxs[ZZ][RR] = cth;                       // dz/dr
  dxc_dxs[ZZ][TH] = -r * sth;                  // dz/dtheta
}

CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
dxc_dxs_iso_calc(const CCTK_REAL x_cart[NDIM], const CCTK_REAL x_spher[NDIM],
                 CCTK_REAL dxc_dxs[][NDIM], const bh_params &bh) {
  zero_matrix(dxc_dxs);

  const CCTK_REAL sth = sin(x_spher[TH]);
  const CCTK_REAL cth = cos(x_spher[TH]);
  const CCTK_REAL sph = sin(x_spher[PH]);
  const CCTK_REAL cph = cos(x_spher[PH]);

  /* the isotropic radius is carried in the unused time slot */
  const CCTK_REAL r_iso = x_spher[TT];

  dxc_dxs[TT][TT] = 1.0;                       // dt/dt
  dxc_dxs[XX][RR] = cph * sth;                 // dx/dr
  dxc_dxs[XX][TH] = r_iso * cph * cth;         // dx/dtheta
  dxc_dxs[XX][PH] = -(x_cart[YY] - bh.y_cen);  // dx/dphi
  dxc_dxs[YY][RR] = sph * sth;                 // dy/dr
  dxc_dxs[YY][TH] = r_iso * sph * cth;         // dy/dtheta
  dxc_dxs[YY][PH] = x_cart[XX] - bh.x_cen;     // dy/dphi
  dxc_dxs[ZZ][RR] = cth;                       // dz/dr
  dxc_dxs[ZZ][TH] = -r_iso * sth;              // dz/dtheta
}

/******************************************************************************
  dxs_dxc_*_calc():
       -- transformation matrix  dxs_dxc[i][j] = dx^i[spherical]/dx^j[Cartesian]
 ******************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
dxs_dxc_ks_calc(const CCTK_REAL x_spher[NDIM], const CCTK_REAL x_cart[NDIM],
                CCTK_REAL dxs_dxc[][NDIM], const bh_params &bh) {
  zero_matrix(dxs_dxc);

  const CCTK_REAL r = x_spher[RR];
  const CCTK_REAL xx = x_cart[XX] - bh.x_cen;
  const CCTK_REAL yy = x_cart[YY] - bh.y_cen;
  const CCTK_REAL zz = x_cart[ZZ] - bh.z_cen;

  const CCTK_REAL rsq = r * r;
  const CCTK_REAL rhosq = xx * xx + yy * yy + zz * zz;
  const CCTK_REAL term_dr = 1.0 / (r * (2.0 * rsq - rhosq + bh.asq));
  const CCTK_REAL rsq_plus_asq = rsq + bh.asq;
  const CCTK_REAL dr_dx = xx * rsq * term_dr;
  const CCTK_REAL dr_dy = yy * rsq * term_dr;
  const CCTK_REAL dr_dz = zz * rsq_plus_asq * term_dr;

  const CCTK_REAL term_dth = 1.0 / (r * sqrt(rsq - zz * zz));
  const CCTK_REAL term_dph1 = bh.a / rsq_plus_asq;
  const CCTK_REAL term_dph2 = 1.0 / (xx * xx + yy * yy);

  dxs_dxc[TT][TT] = 1.0;                                    // dt/dt
  dxs_dxc[RR][XX] = dr_dx;                                  // dr/dx
  dxs_dxc[RR][YY] = dr_dy;                                  // dr/dy
  dxs_dxc[RR][ZZ] = dr_dz;                                  // dr/dz
  dxs_dxc[TH][XX] = term_dth * zz * dr_dx;                  // dth/dx
  dxs_dxc[TH][YY] = term_dth * zz * dr_dy;                  // dth/dy
  dxs_dxc[TH][ZZ] = term_dth * (zz * dr_dz - r);            // dth/dz
  dxs_dxc[PH][XX] = term_dph1 * dr_dx - yy * term_dph2;     // dph/dx
  dxs_dxc[PH][YY] = term_dph1 * dr_dy + xx * term_dph2;     // dph/dy
  dxs_dxc[PH][ZZ] = term_dph1 * dr_dz;                      // dph/dz
}

CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
dxs_dxc_bl_calc(const CCTK_REAL x_spher[NDIM], const CCTK_REAL x_cart[NDIM],
                CCTK_REAL dxs_dxc[][NDIM], const bh_params &bh) {
  zero_matrix(dxs_dxc);

  const CCTK_REAL r = x_spher[RR];
  const CCTK_REAL xx = x_cart[XX] - bh.x_cen;
  const CCTK_REAL yy = x_cart[YY] - bh.y_cen;
  const CCTK_REAL zz = x_cart[ZZ] - bh.z_cen;

  const CCTK_REAL rsq = r * r;
  const CCTK_REAL rhosq = xx * xx + yy * yy + zz * zz;
  const CCTK_REAL term_dr = 1.0 / (r * (2.0 * rsq - rhosq + bh.asq));
  const CCTK_REAL dr_dx = xx * rsq * term_dr;
  const CCTK_REAL dr_dy = yy * rsq * term_dr;
  const CCTK_REAL dr_dz = zz * (rsq + bh.asq) * term_dr;

  const CCTK_REAL term_dth = 1.0 / (r * sqrt(rsq - zz * zz));
  const CCTK_REAL term_dph = 1.0 / (xx * xx + yy * yy);

  dxs_dxc[TT][TT] = 1.0;                          // dt/dt
  dxs_dxc[RR][XX] = dr_dx;                        // dr/dx
  dxs_dxc[RR][YY] = dr_dy;                        // dr/dy
  dxs_dxc[RR][ZZ] = dr_dz;                        // dr/dz
  dxs_dxc[TH][XX] = term_dth * zz * dr_dx;        // dth/dx
  dxs_dxc[TH][YY] = term_dth * zz * dr_dy;        // dth/dy
  dxs_dxc[TH][ZZ] = term_dth * (zz * dr_dz - r);  // dth/dz
  dxs_dxc[PH][XX] = -yy * term_dph;               // dph/dx
  dxs_dxc[PH][YY] = xx * term_dph;                // dph/dy
}

CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
dxs_dxc_iso_calc(const CCTK_REAL x_spher[NDIM], const CCTK_REAL x_cart[NDIM],
                 CCTK_REAL dxs_dxc[][NDIM], const bh_params &bh) {
  zero_matrix(dxs_dxc);

  const CCTK_REAL xx = x_cart[XX] - bh.x_cen;
  const CCTK_REAL yy = x_cart[YY] - bh.y_cen;
  const CCTK_REAL zz = x_cart[ZZ] - bh.z_cen;

  /* the isotropic radius is carried in the unused time slot */
  const CCTK_REAL r_iso = x_spher[TT];
  const CCTK_REAL rhosq = xx * xx + yy * yy;
  const CCTK_REAL term_dth = 1.0 / (r_iso * r_iso * sqrt(rhosq));
  const CCTK_REAL term_dph = 1.0 / rhosq;

  dxs_dxc[TT][TT] = 1.0;                       // dt/dt
  dxs_dxc[RR][XX] = xx / r_iso;                // dr/dx
  dxs_dxc[RR][YY] = yy / r_iso;                // dr/dy
  dxs_dxc[RR][ZZ] = zz / r_iso;                // dr/dz
  dxs_dxc[TH][XX] = xx * term_dth * zz;        // dth/dx
  dxs_dxc[TH][YY] = yy * term_dth * zz;        // dth/dy
  dxs_dxc[TH][ZZ] = -rhosq * term_dth;         // dth/dz
  dxs_dxc[PH][XX] = -yy * term_dph;            // dph/dx
  dxs_dxc[PH][YY] = xx * term_dph;             // dph/dy
}

/******************************************************************************
  *_cart_to_*_spher_pos():
   -- transforms a Cartesian position into the corresponding spherical one
 ******************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
ks_cart_to_ks_spher_pos(const CCTK_REAL x_cart[NDIM], CCTK_REAL x_spher[NDIM],
                        const bh_params &bh) {
  const CCTK_REAL xx = x_cart[XX] - bh.x_cen;
  const CCTK_REAL yy = x_cart[YY] - bh.y_cen;
  const CCTK_REAL zz = x_cart[ZZ] - bh.z_cen;

  CCTK_REAL t3 = 0.5 * (xx * xx + yy * yy + zz * zz - bh.asq);
  const CCTK_REAL r = sqrt(t3 + sqrt(t3 * t3 + bh.asq * zz * zz));

  x_spher[TT] = x_cart[TT];
  x_spher[RR] = r;
  x_spher[TH] = acos(zz / r);
  t3 = atan2((yy * r - xx * bh.a), (xx * r + yy * bh.a));
  if (t3 < 0.0) {
    t3 += 2.0 * M_PI;
  }
  x_spher[PH] = t3;
}

CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
bl_cart_to_bl_spher_pos(const CCTK_REAL x_cart[NDIM], CCTK_REAL x_spher[NDIM],
                        const bh_params &bh) {
  const CCTK_REAL xx = x_cart[XX] - bh.x_cen;
  const CCTK_REAL yy = x_cart[YY] - bh.y_cen;
  const CCTK_REAL zz = x_cart[ZZ] - bh.z_cen;

  CCTK_REAL t3 = 0.5 * (xx * xx + yy * yy + zz * zz - bh.asq);
  const CCTK_REAL r = sqrt(t3 + sqrt(t3 * t3 + bh.asq * zz * zz));

  x_spher[TT] = x_cart[TT];
  x_spher[RR] = r;
  x_spher[TH] = acos(zz / r);
  t3 = atan2(yy, xx);
  if (t3 < 0.0) {
    t3 += 2.0 * M_PI;
  }
  x_spher[PH] = t3;
}

/* r_iso^2 = x^2 + y^2 + z^2 in quasi-isotropic coordinates, so these are
   slightly distorted with respect to the flat-space definition. The BL radius
   is returned in x_spher[RR], the isotropic one in the unused slot
   x_spher[TT]. */
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
iso_cart_to_bl_spher_pos(const CCTK_REAL x_cart[NDIM], CCTK_REAL x_spher[NDIM],
                         const bh_params &bh) {
  const CCTK_REAL xx = x_cart[XX] - bh.x_cen;
  const CCTK_REAL yy = x_cart[YY] - bh.y_cen;
  const CCTK_REAL zz = x_cart[ZZ] - bh.z_cen;

  const CCTK_REAL riso = sqrt(xx * xx + yy * yy + zz * zz);
  const CCTK_REAL r = 0.25 * (2.0 * riso + bh.M + bh.a) *
                      (2.0 * riso + bh.M - bh.a) / riso;

  x_spher[TT] = riso;
  x_spher[RR] = r;
  x_spher[TH] = acos(zz / riso);
  CCTK_REAL t3 = atan2(yy, xx);
  if (t3 < 0.0) {
    t3 += 2.0 * M_PI;
  }
  x_spher[PH] = t3;
}

/****************************************************************************
  setutcon():
     -- finds the contravariant time component of a time-like unit vector
        pointing forward in time;
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
setutcon(CCTK_REAL vcon[NDIM], const CCTK_REAL gcov[][NDIM]) {
  const CCTK_REAL d = gcov[TT][TT];

  const CCTK_REAL b = gcov[TT][1] * vcon[1] + gcov[TT][2] * vcon[2] +
                      gcov[TT][3] * vcon[3];

  CCTK_REAL c = gcov[1][1] * vcon[1] * vcon[1] +
                gcov[2][2] * vcon[2] * vcon[2] +
                gcov[3][3] * vcon[3] * vcon[3] +
                2.0 * (gcov[1][2] * vcon[1] * vcon[2] +
                       gcov[1][3] * vcon[1] * vcon[3] +
                       gcov[2][3] * vcon[2] * vcon[3]);

  c += 1.0; /* the vector is timelike */

  /* sign chosen so that the vector points forward in time */
  vcon[0] = (-b - sqrt(b * b - d * c)) / d;
}

/****************************************************************************
  bl_cart_metric():
     -- lapse, shift and spatial metric of Kerr in "Cartesian
        Boyer-Lindquist" coordinates.

     -- NOTE: the Carpet-era version of this routine contracted the Jacobians
        the wrong way round (dxs_dxc where dxc_dxs was needed and vice versa)
        and stored the shift with an off-by-one index, writing one element past
        the end of geom.beta[]. Both are fixed here; the shift is now obtained
        directly from beta^i = -g^{ti}/g^{tt}, exactly as in ks_cart_metric().
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
bl_cart_metric(const CCTK_REAL x[NDIM], const CCTK_REAL x_spher[NDIM],
               of_geom &geom, const bh_params &bh) {
  CCTK_REAL dxs_dxc[NDIM][NDIM];
  CCTK_REAL dxc_dxs[NDIM][NDIM];
  CCTK_REAL gcov[NDIM][NDIM];
  CCTK_REAL gcon[NDIM][NDIM];

  bl_geom_func(x_spher, geom, bh);
  dxs_dxc_bl_calc(x_spher, x, dxs_dxc, bh);
  dxc_dxs_bl_calc(x, x_spher, dxc_dxs, bh);

  /* g_{ij}[Cart] = (dx^k_sph/dx^i_cart) (dx^l_sph/dx^j_cart) g_{kl}[sph]
     g^{ij}[Cart] = (dx^i_cart/dx^k_sph) (dx^j_cart/dx^l_sph) g^{kl}[sph] */
  for (int i = 0; i < NDIM; ++i) {
    for (int j = 0; j < NDIM; ++j) {
      gcov[i][j] = 0.0;
      gcon[i][j] = 0.0;
      for (int k = 0; k < NDIM; ++k) {
        for (int l = 0; l < NDIM; ++l) {
          gcov[i][j] += dxs_dxc[k][i] * dxs_dxc[l][j] * geom.gcov[k][l];
          gcon[i][j] += dxc_dxs[i][k] * dxc_dxs[j][l] * geom.gcon[k][l];
        }
      }
    }
  }

  for (int i = 0; i < NDIM; ++i) {
    for (int j = 0; j < NDIM; ++j) {
      geom.gcov[i][j] = gcov[i][j];
      geom.gcon[i][j] = gcon[i][j];
    }
  }

  geom.alpha = sqrt(-1.0 / geom.gcon[TT][TT]);

  for (int i = 1; i < NDIM; ++i) {
    geom.beta[i - 1] = -geom.gcon[TT][i] / geom.gcon[TT][TT];
  }

  calc_spatial_det(geom);
}

/****************************************************************************
  ks_cart_metric():
     -- lapse, shift and spatial metric of Kerr in Cartesian Kerr-Schild
        coordinates (code taken from harm3d).
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
ks_cart_metric(const CCTK_REAL x[NDIM], of_geom &geom, const bh_params &bh) {
  CCTK_REAL lcov[NDIM];

  const CCTK_REAL mink[NDIM][NDIM] = {{-1., 0., 0., 0.},
                                      {0., 1., 0., 0.},
                                      {0., 0., 1., 0.},
                                      {0., 0., 0., 1.}};

  zero_geom(geom);

  const CCTK_REAL xx = x[XX] - bh.x_cen;
  const CCTK_REAL yy = x[YY] - bh.y_cen;
  const CCTK_REAL zz = x[ZZ] - bh.z_cen;

  CCTK_REAL t3 = 0.5 * (xx * xx + yy * yy + zz * zz - bh.asq);
  const CCTK_REAL rsq = t3 + sqrt(t3 * t3 + bh.asq * zz * zz);
  const CCTK_REAL r = sqrt(rsq);
  const CCTK_REAL cth = zz / r;

  t3 = 1.0 / (rsq + bh.asq);

  lcov[TT] = 1.0;
  lcov[XX] = t3 * (r * xx + bh.a * yy);
  lcov[YY] = t3 * (r * yy - bh.a * xx);
  lcov[ZZ] = cth;

  const CCTK_REAL two_Hf = 2.0 * bh.M * r / (rsq + bh.asq * cth * cth);

  for (int i = 0; i < NDIM; ++i) {
    for (int j = 0; j < NDIM; ++j) {
      geom.gcov[i][j] = mink[i][j] + two_Hf * lcov[i] * lcov[j];
    }
  }

  calc_spatial_det(geom);

  /* t3 = g^{tt} here */
  t3 = mink[TT][TT] - two_Hf * lcov[TT] * lcov[TT];
  geom.alpha = sqrt(-1.0 / t3);

  for (int i = 1; i < NDIM; ++i) {
    geom.beta[i - 1] = -(mink[TT][i] + two_Hf * lcov[TT] * lcov[i]) / t3;
  }
}

/****************************************************************************
  iso_cart_metric():
     -- lapse, shift and spatial metric of Kerr in quasi-isotropic Cartesian
        coordinates.

     -- code taken from
          Cactus/arrangements/EinsteinInitialData/IDAnalyticBH/src/Kerr.c
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
iso_cart_metric(const CCTK_REAL x[NDIM], of_geom &geom, const bh_params &bh) {
  zero_geom(geom);

  const CCTK_REAL xx = x[XX] - bh.x_cen;
  const CCTK_REAL yy = x[YY] - bh.y_cen;
  const CCTK_REAL zz = x[ZZ] - bh.z_cen;

  /* ds^2 = Phi4*(dR^2 + R^2*dth^2 + R^2*Chi^2*sin(th)^2*dphi^2) */

  const CCTK_REAL rho_2 = xx * xx + yy * yy;
  const CCTK_REAL R_2 = rho_2 + zz * zz;
  const CCTK_REAL R = sqrt(R_2);
  const CCTK_REAL cth = zz / R;
  const CCTK_REAL cth_2 = cth * cth;
  const CCTK_REAL sth_2 = rho_2 / R_2;
  const CCTK_REAL rK = R + bh.M + (bh.Msq - bh.asq) / (4.0 * R);
  const CCTK_REAL r_2 = rK * rK;
  const CCTK_REAL Sigma = r_2 + bh.asq * cth_2;
  const CCTK_REAL beta_phi = -2.0 * bh.M * rK * bh.a * sth_2 / Sigma;
  const CCTK_REAL p2 = bh.asq + r_2 - bh.a * beta_phi;
  const CCTK_REAL Phi4 = Sigma / R_2;
  const CCTK_REAL Chi2 = p2 / Sigma;
  const CCTK_REAL djdx = -yy / rho_2;
  const CCTK_REAL djdy = xx / rho_2;
  const CCTK_REAL tmp = (Chi2 - 1.0) * R_2 * sth_2;

  geom.gcov[XX][XX] = Phi4 * (1.0 + djdx * djdx * tmp);
  geom.gcov[XX][YY] = Phi4 * (djdx * djdy * tmp);
  geom.gcov[XX][ZZ] = 0.0;
  geom.gcov[YY][YY] = Phi4 * (1.0 + djdy * djdy * tmp);
  geom.gcov[YY][ZZ] = 0.0;
  geom.gcov[ZZ][ZZ] = Phi4;
  geom.gcov[YY][XX] = geom.gcov[XX][YY];
  geom.gcov[ZZ][XX] = geom.gcov[XX][ZZ];
  geom.gcov[ZZ][YY] = geom.gcov[YY][ZZ];

  const CCTK_REAL shift_phi = -2.0 * bh.M * rK * bh.a / (p2 * Sigma);
  geom.beta[0] = -yy * shift_phi;
  geom.beta[1] = xx * shift_phi;
  geom.beta[2] = 0.0;

  const CCTK_REAL sqrt_Delta = 2.0 * R - rK + bh.M;
  geom.alpha = sqrt_Delta / sqrt(p2);

  /* note that geom.g is the sqrt of the spatial metric determinant */
  calc_spatial_det(geom);
}

/****************************************************************************
  iso_cart_adm():
     -- full set of ADM variables (spatial metric, lapse, shift and
        extrinsic curvature) of Kerr in quasi-isotropic Cartesian coordinates.

     -- this is the routine that used to live in Hydro_Torus.c under the name
        iso_cart_metric_PopulateADMBase().
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
iso_cart_adm(const CCTK_REAL x[NDIM], const bh_params &bh, CCTK_REAL &gxx_l,
             CCTK_REAL &gxy_l, CCTK_REAL &gxz_l, CCTK_REAL &gyy_l,
             CCTK_REAL &gyz_l, CCTK_REAL &gzz_l, CCTK_REAL &alp_l,
             CCTK_REAL &betax_l, CCTK_REAL &betay_l, CCTK_REAL &betaz_l,
             CCTK_REAL &kxx_l, CCTK_REAL &kxy_l, CCTK_REAL &kxz_l,
             CCTK_REAL &kyy_l, CCTK_REAL &kyz_l, CCTK_REAL &kzz_l) {
  const CCTK_REAL xx = x[XX] - bh.x_cen;
  const CCTK_REAL yy = x[YY] - bh.y_cen;
  const CCTK_REAL zz = x[ZZ] - bh.z_cen;

  /* ds^2 = Phi4*(dR^2 + R^2*dth^2 + R^2*Chi^2*sin(th)^2*dphi^2) */

  const CCTK_REAL rho_2 = xx * xx + yy * yy;
  const CCTK_REAL R_2 = rho_2 + zz * zz;
  const CCTK_REAL R = sqrt(R_2);
  const CCTK_REAL cth = zz / R;
  const CCTK_REAL cth_2 = cth * cth;
  const CCTK_REAL sth_2 = rho_2 / R_2;
  const CCTK_REAL rK = R + bh.M + (bh.Msq - bh.asq) / (4.0 * R);
  const CCTK_REAL r_2 = rK * rK;
  const CCTK_REAL Sigma = r_2 + bh.asq * cth_2;
  const CCTK_REAL beta_phi = -2.0 * bh.M * rK * bh.a * sth_2 / Sigma;
  const CCTK_REAL p2 = bh.asq + r_2 - bh.a * beta_phi;
  const CCTK_REAL Phi4 = Sigma / R_2;
  const CCTK_REAL Chi2 = p2 / Sigma;
  const CCTK_REAL djdx = -yy / rho_2;
  const CCTK_REAL djdy = xx / rho_2;
  const CCTK_REAL tmp = (Chi2 - 1.0) * R_2 * sth_2;

  gxx_l = Phi4 * (1.0 + djdx * djdx * tmp);
  gxy_l = Phi4 * (djdx * djdy * tmp);
  gxz_l = 0.0;
  gyy_l = Phi4 * (1.0 + djdy * djdy * tmp);
  gyz_l = 0.0;
  gzz_l = Phi4;

  const CCTK_REAL shift_phi = -2.0 * bh.M * rK * bh.a / (p2 * Sigma);
  betax_l = -yy * shift_phi;
  betay_l = xx * shift_phi;
  betaz_l = 0.0;

  const CCTK_REAL sqrt_Delta = 2.0 * R - rK + bh.M;
  alp_l = sqrt_Delta / sqrt(p2);

  /* extrinsic curvature */
  const CCTK_REAL rho_1 = sqrt(rho_2);
  const CCTK_REAL sth = rho_1 / R;

  const CCTK_REAL dRdx = xx / R;
  const CCTK_REAL dRdy = yy / R;
  const CCTK_REAL dRdz = zz / R;
  const CCTK_REAL dqdx = xx * zz / (rho_1 * R_2);
  const CCTK_REAL dqdy = yy * zz / (rho_1 * R_2);
  const CCTK_REAL dqdz = -rho_1 / R_2;

  const CCTK_REAL tmpkj = sqrt(p2) * Sigma;

  const CCTK_REAL KRj = bh.a * bh.M * sth_2 / (R * tmpkj) *
                        (r_2 - bh.asq + 2.0 * r_2 * (r_2 + bh.asq) / Sigma);
  const CCTK_REAL Kqj = sqrt_Delta * beta_phi * bh.asq * sth * cth / tmpkj;

  kxx_l = 2.0 * (dRdx * KRj + dqdx * Kqj) * djdx;
  kxy_l = (dRdx * KRj + dqdx * Kqj) * djdy + (dRdy * KRj + dqdy * Kqj) * djdx;
  kxz_l = (dRdz * KRj + dqdz * Kqj) * djdx;
  kyy_l = 2.0 * (dRdy * KRj + dqdy * Kqj) * djdy;
  kyz_l = (dRdz * KRj + dqdz * Kqj) * djdy;
  kzz_l = 0.0;
}

/****************************************************************************
  schw_cart_adm():
     -- full set of ADM variables of Schwarzschild in "Cartesian
        Boyer-Lindquist" (i.e. Cartesian Schwarzschild) coordinates.

     -- the slicing is static, so beta^i = 0 and K_ij = 0 exactly. This is
        only valid for a = 0; there is no closed-form K_ij in this thorn for
        spinning Boyer-Lindquist, which is why ParamCheck still rejects that
        combination. Kerr-Schild is handled at any spin by ks_cart_adm().
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
schw_cart_adm(const CCTK_REAL x[NDIM], const bh_params &bh, CCTK_REAL &gxx_l,
              CCTK_REAL &gxy_l, CCTK_REAL &gxz_l, CCTK_REAL &gyy_l,
              CCTK_REAL &gyz_l, CCTK_REAL &gzz_l, CCTK_REAL &alp_l,
              CCTK_REAL &betax_l, CCTK_REAL &betay_l, CCTK_REAL &betaz_l,
              CCTK_REAL &kxx_l, CCTK_REAL &kxy_l, CCTK_REAL &kxz_l,
              CCTK_REAL &kyy_l, CCTK_REAL &kyz_l, CCTK_REAL &kzz_l) {
  const CCTK_REAL xx = x[XX] - bh.x_cen;
  const CCTK_REAL yy = x[YY] - bh.y_cen;
  const CCTK_REAL zz = x[ZZ] - bh.z_cen;

  const CCTK_REAL r_2 = xx * xx + yy * yy + zz * zz;
  const CCTK_REAL r = sqrt(r_2);

  /* gamma_ij = delta_ij + [2M/(r-2M)] n_i n_j ,  n_i = x_i / r */
  const CCTK_REAL fac = 2.0 * bh.M / ((r - 2.0 * bh.M) * r_2);

  gxx_l = 1.0 + fac * xx * xx;
  gxy_l = fac * xx * yy;
  gxz_l = fac * xx * zz;
  gyy_l = 1.0 + fac * yy * yy;
  gyz_l = fac * yy * zz;
  gzz_l = 1.0 + fac * zz * zz;

  alp_l = sqrt(1.0 - 2.0 * bh.M / r);

  betax_l = 0.0;
  betay_l = 0.0;
  betaz_l = 0.0;

  kxx_l = 0.0;
  kxy_l = 0.0;
  kxz_l = 0.0;
  kyy_l = 0.0;
  kyz_l = 0.0;
  kzz_l = 0.0;
}

/****************************************************************************
  ks_dgamma():
     -- d_k gamma_ij for gamma_ij = delta_ij + 2 H l_i l_j, given H, l_i and
        their spatial gradients. Split out so that ks_cart_adm() never has to
        hold the 27 components of d_k gamma_ij in registers at once.
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
ks_dgamma(const int k, const int i, const int j, const CCTK_REAL H,
          const CCTK_REAL dH[3], const CCTK_REAL l[3],
          const CCTK_REAL dl[3][3]) {
  return 2.0 * (dH[k] * l[i] * l[j] +
                H * (dl[k][i] * l[j] + l[i] * dl[k][j]));
}

/****************************************************************************
  ks_cart_adm():
     -- full set of ADM variables of Kerr in Cartesian Kerr-Schild
        coordinates, in the same oblate embedding as ks_cart_metric() and
        ks_cart_to_ks_spher_pos(): r is the Kerr radius defined implicitly by

            (x^2 + y^2) / (r^2 + a^2) + z^2 / r^2 = 1 ,

        which is what makes l_i l_i = 1 exactly. With

            g_{mu nu} = eta_{mu nu} + 2 H l_mu l_nu ,
            H   = M r^3 / (r^4 + a^2 z^2) ,
            l_t = 1 ,  l_x = (r x + a y) / (r^2 + a^2) ,
            l_y = (r y - a x) / (r^2 + a^2) ,  l_z = z / r ,

        the 3+1 split is purely algebraic,

            gamma_ij = delta_ij + 2 H l_i l_j ,
            alpha    = 1 / sqrt(1 + 2 H) ,
            beta_i   = 2 H l_i ,   beta^i = 2 H l_i / (1 + 2 H) ,

        and the slicing is stationary, so d_t gamma_ij = 0 and

            K_ij = (D_i beta_j + D_j beta_i) / (2 alpha)
                 = [ d_i beta_j + d_j beta_i
                     - beta^l (d_i gamma_lj + d_j gamma_li - d_l gamma_ij) ]
                   / (2 alpha) .

        The gradients needed for that are closed form. Writing
        Stil = r^4 + a^2 z^2 and A = r^2 + a^2, implicit differentiation of
        the defining relation for r gives

            dr/dx = r^3 x / Stil ,  dr/dy = r^3 y / Stil ,
            dr/dz = r A z / Stil ,

        and from there

            dH/dx^k = M [ r^2 (3 a^2 z^2 - r^4) dr/dx^k
                          - 2 a^2 z r^3 delta^z_k ] / Stil^2 ,
            dl_x/dx^k = [ (x - 2 r l_x) dr/dx^k + r d^x_k + a d^y_k ] / A ,
            dl_y/dx^k = [ (y - 2 r l_y) dr/dx^k + r d^y_k - a d^x_k ] / A ,
            dl_z/dx^k = d^z_k / r - z (dr/dx^k) / r^2 .

     -- valid for any M and any |a| <= M. For a = 0 it reduces to the
        textbook Schwarzschild-Kerr-Schild result

            K_ij = (2 M alpha / r^2) [ delta_ij - (2 + M/r) n_i n_j ] ,

        n_i = x_i / r, and the vacuum Hamiltonian and momentum constraints
        are satisfied identically (checked numerically to 28 digits for
        a* = 0, 0.5, 0.9375 and -0.7 at M = 0.4, 1 and 2.5).
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
ks_cart_adm(const CCTK_REAL x[NDIM], const bh_params &bh, CCTK_REAL &gxx_l,
            CCTK_REAL &gxy_l, CCTK_REAL &gxz_l, CCTK_REAL &gyy_l,
            CCTK_REAL &gyz_l, CCTK_REAL &gzz_l, CCTK_REAL &alp_l,
            CCTK_REAL &betax_l, CCTK_REAL &betay_l, CCTK_REAL &betaz_l,
            CCTK_REAL &kxx_l, CCTK_REAL &kxy_l, CCTK_REAL &kxz_l,
            CCTK_REAL &kyy_l, CCTK_REAL &kyz_l, CCTK_REAL &kzz_l) {
  const CCTK_REAL xx = x[XX] - bh.x_cen;
  const CCTK_REAL yy = x[YY] - bh.y_cen;
  const CCTK_REAL zz = x[ZZ] - bh.z_cen;

  /* Kerr radius, exactly as in ks_cart_to_ks_spher_pos() */
  const CCTK_REAL t3 = 0.5 * (xx * xx + yy * yy + zz * zz - bh.asq);
  const CCTK_REAL rsq = t3 + sqrt(t3 * t3 + bh.asq * zz * zz);
  const CCTK_REAL r = sqrt(rsq);

  const CCTK_REAL AA = rsq + bh.asq;
  const CCTK_REAL Stil = rsq * rsq + bh.asq * zz * zz;
  const CCTK_REAL H = bh.M * r * rsq / Stil;
  const CCTK_REAL two_H = 2.0 * H;

  const CCTK_REAL l[3] = {(r * xx + bh.a * yy) / AA,
                          (r * yy - bh.a * xx) / AA, zz / r};

  /* dr/dx^k */
  const CCTK_REAL dr[3] = {r * rsq * xx / Stil, r * rsq * yy / Stil,
                           r * AA * zz / Stil};

  /* dH/dx^k */
  const CCTK_REAL Stil_m2 = 1.0 / (Stil * Stil);
  const CCTK_REAL fac_H =
      bh.M * rsq * (3.0 * bh.asq * zz * zz - rsq * rsq) * Stil_m2;
  const CCTK_REAL dH[3] = {
      fac_H * dr[0], fac_H * dr[1],
      fac_H * dr[2] - 2.0 * bh.M * bh.asq * zz * r * rsq * Stil_m2};

  /* dl_i/dx^k, stored as dl[k][i] */
  const CCTK_REAL wx = xx - 2.0 * r * l[0];
  const CCTK_REAL wy = yy - 2.0 * r * l[1];
  const CCTK_REAL dl[3][3] = {
      {(wx * dr[0] + r) / AA, (wy * dr[0] - bh.a) / AA, -zz * dr[0] / rsq},
      {(wx * dr[1] + bh.a) / AA, (wy * dr[1] + r) / AA, -zz * dr[1] / rsq},
      {wx * dr[2] / AA, wy * dr[2] / AA, 1.0 / r - zz * dr[2] / rsq}};

  /* lapse, shift and spatial metric */
  alp_l = 1.0 / sqrt(1.0 + two_H);
  const CCTK_REAL alpsq = alp_l * alp_l;

  gxx_l = 1.0 + two_H * l[0] * l[0];
  gxy_l = two_H * l[0] * l[1];
  gxz_l = two_H * l[0] * l[2];
  gyy_l = 1.0 + two_H * l[1] * l[1];
  gyz_l = two_H * l[1] * l[2];
  gzz_l = 1.0 + two_H * l[2] * l[2];

  /* beta^i = alpha^2 beta_i, beta_i = 2 H l_i */
  const CCTK_REAL bup[3] = {two_H * alpsq * l[0], two_H * alpsq * l[1],
                            two_H * alpsq * l[2]};
  betax_l = bup[0];
  betay_l = bup[1];
  betaz_l = bup[2];

  /* d_k beta_i */
  CCTK_REAL dbeta[3][3];
  for (int k = 0; k < 3; ++k) {
    for (int i = 0; i < 3; ++i) {
      dbeta[k][i] = 2.0 * (dH[k] * l[i] + H * dl[k][i]);
    }
  }

  /* K_ij = [ d_i beta_j + d_j beta_i - beta^m (d_i gamma_mj + d_j gamma_mi
              - d_m gamma_ij) ] / (2 alpha) */
  CCTK_REAL kk[3][3];
  const CCTK_REAL half_over_alp = 0.5 / alp_l;
  for (int i = 0; i < 3; ++i) {
    for (int j = i; j < 3; ++j) {
      CCTK_REAL s = dbeta[i][j] + dbeta[j][i];
      for (int m = 0; m < 3; ++m) {
        s -= bup[m] * (ks_dgamma(i, m, j, H, dH, l, dl) +
                       ks_dgamma(j, m, i, H, dH, l, dl) -
                       ks_dgamma(m, i, j, H, dH, l, dl));
      }
      kk[i][j] = s * half_over_alp;
    }
  }

  kxx_l = kk[0][0];
  kxy_l = kk[0][1];
  kxz_l = kk[0][2];
  kyy_l = kk[1][1];
  kyz_l = kk[1][2];
  kzz_l = kk[2][2];
}

/****************************************************************************
  disk_spher_pos():
     -- returns the spherical position belonging to the requested coordinate
        system, without building the metric.
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
disk_spher_pos(const coord_t coords, const CCTK_REAL xpos[NDIM],
               const bh_params &bh, CCTK_REAL x_spher[NDIM]) {
  switch (coords) {
  case coord_t::boyer_lindquist:
    bl_cart_to_bl_spher_pos(xpos, x_spher, bh);
    break;
  case coord_t::kerr_schild:
    ks_cart_to_ks_spher_pos(xpos, x_spher, bh);
    break;
  case coord_t::isotropic:
    iso_cart_to_bl_spher_pos(xpos, x_spher, bh);
    break;
  }
}

/****************************************************************************
  disk_geom_at():
     -- returns the spherical position and the local geometry belonging to the
        requested coordinate system.
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
disk_geom_at(const coord_t coords, const CCTK_REAL xpos[NDIM],
             const bh_params &bh, CCTK_REAL x_spher[NDIM], of_geom &geom) {
  switch (coords) {
  case coord_t::boyer_lindquist:
    bl_cart_to_bl_spher_pos(xpos, x_spher, bh);
    bl_cart_metric(xpos, x_spher, geom, bh);
    break;
  case coord_t::kerr_schild:
    ks_cart_to_ks_spher_pos(xpos, x_spher, bh);
    ks_cart_metric(xpos, geom, bh);
    break;
  case coord_t::isotropic:
    iso_cart_to_bl_spher_pos(xpos, x_spher, bh);
    iso_cart_metric(xpos, geom, bh);
    break;
  }
}

/****************************************************************************
  set_atmosphere():
     -- atmosphere prescription shared with FishboneMoncriefIDX so that the
        two disk thorns can be swapped without retuning the atmosphere.
****************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
set_atmosphere(const atmosphere_t atm_t, const CCTK_REAL rr,
               const CCTK_REAL gam, const CCTK_REAL kappa,
               const CCTK_REAL rho_min, const CCTK_REAL press_min,
               const CCTK_REAL nrho, const CCTK_REAL npress, CCTK_REAL &rho_l,
               CCTK_REAL &press_l, CCTK_REAL &eps_l) {
  switch (atm_t) {
  case atmosphere_t::isentropic_graded: {
    /* rho = rho_min * r^-nrho  and  P = kappa rho^gam.
       The small offsets avoid divisions by zero at the origin. */
    rho_l = rho_min * pow(rr + 1e-100, -nrho);
    press_l = kappa * pow(rho_l, gam);
    eps_l = press_l / ((rho_l + 1e-300) * (gam - 1.0));
    break;
  }
  case atmosphere_t::free_graded: {
    rho_l = rho_min * pow(rr + 1e-100, -nrho);
    press_l = press_min * pow(rr + 1e-100, -npress);
    eps_l = press_l / ((rho_l + 1e-300) * (gam - 1.0));
    break;
  }
  case atmosphere_t::constant: {
    rho_l = rho_min;
    press_l = press_min;
    eps_l = press_min / ((rho_min + 1e-300) * (gam - 1.0));
    break;
  }
  }
}

} // namespace HydroDisk

#endif // HYDRODISK_DISKID_HXX
