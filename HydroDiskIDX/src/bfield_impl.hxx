/* bfield_impl.hxx
 *
 * Seed magnetic field of the hydrostationary torus, built from a purely
 * azimuthal vector potential
 *
 *   A_phi = Ab * [max(P - Pcut, 0)]^kappa * W(r,theta)
 *                * sin(pi * N_r     * L(r;     rmin, rmax))
 *                * sin(pi * N_theta * L(theta; thmin, thmax))
 *
 * following Eq. (2) of C. J. White, E. Quataert & C. F. Gammie, ApJ 891:63
 * (2020), with L the clamped linear ramp of their Eq. (3). W is the optional
 * geometric weight r^2 sin(theta); the two sine factors are optional as well
 * and are switched off by setting the corresponding N to zero.
 *
 * With W and both sines disabled and kappa = 1/2 this reduces to the single
 * loop configuration of L. Zhang et al., ApJ 995:26 (2025), Fig. 1 (left):
 * contours of A_phi are contours of P, so the O-point sits exactly on the
 * pressure maximum and the outermost field lines close along the surface of
 * the torus. Switching W on and setting N_r = 6, N_theta = 4 reproduces the
 * multi-loop configuration of White et al.
 *
 * The pressure is evaluated from the analytic torus solution rather than read
 * back from HydroBaseX::press, so that
 *   (a) A_phi can be sampled directly on the staggered edges where AsterX
 *       stores Avec, with no cell-to-edge averaging, and
 *   (b) the field is always built from the pristine pressure, independently of
 *       whether the random torus perturbation has run.
 *
 * The same header is compiled into the standalone normalization tool under
 * standalone/, which is why everything here is a closed-form function of POD
 * arguments.
 */

#ifndef HYDRODISK_BFIELD_IMPL_HXX
#define HYDRODISK_BFIELD_IMPL_HXX

#include <cctk.h>

#include <cmath>

#include "diskid.hxx"
#include "torus_impl.hxx"

namespace HydroDisk {

/* Resolution of the coarse (R, theta) sweep that locates max(p_mag) when the
   amplitude is solved for from torus_Avec_pmag_ratio. Deliberately not a
   parameter: the solved amplitude is already stable to nine significant
   figures at 400 x 200, so this leaves a factor of two in each direction to
   spare, and the contracting pattern search that follows the sweep is what
   does the accuracy work -- the sweep only has to land in the right basin. */
constexpr int AVEC_NORM_NR = 800;
constexpr int AVEC_NORM_NTH = 400;

/* Everything the per-point vector potential evaluation needs. POD, so that it
   can be captured by value in a loop lambda. */
struct avec_params {
  CCTK_REAL Ab;    /* overall amplitude */
  CCTK_REAL kappa; /* exponent of (P - Pcut) */
  CCTK_REAL pcut;  /* absolute pressure cutoff */

  /* ramp limits of the two sine factors; rmin/rmax are Boyer-Lindquist radii,
     thmin/thmax are polar angles in radians */
  CCTK_REAL rmin, rmax;
  CCTK_REAL thmin, thmax;

  /* number of field loops in each direction; <= 0 disables the factor, which
     leaves the extent of the field to the P > Pcut condition alone */
  int n_r, n_th;

  /* multiply by the geometric weight r^2 sin(theta)? */
  bool use_sqrtg;

  /* diagnostics filled in by setup_avec() when the amplitude was solved for
     from torus_Avec_pmag_ratio; zero otherwise */
  CCTK_REAL pmag_max;  /* max p_mag at the Ab above */
  CCTK_REAL ptot_max;  /* max p_tot, i.e. the pressure at the pressure maximum */
  CCTK_REAL w_pmag, z_pmag; /* where p_mag peaks, in the meridional plane */
};

/***********************************************************************************
  linear_ramp():
   -- the clamped linear ramp L(x; xmin, xmax) of White et al. (2020), Eq. (3):
      0 below xmin, 1 above xmax, linear in between.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
linear_ramp(const CCTK_REAL x, const CCTK_REAL xmin, const CCTK_REAL xmax) {
  if (x <= xmin) {
    return 0.0;
  }
  if (x >= xmax) {
    return 1.0;
  }
  return (x - xmin) / (xmax - xmin);
}

/***********************************************************************************
  torus_press_max():
   -- pressure at the pressure maximum of the torus, so that the cutoff can be
      given as a fraction of it. Host side, called once during setup.
***********************************************************************************/
inline CCTK_REAL torus_press_max(const torus_params &tp, const bh_params &bh) {
  const CCTK_REAL x_pmax[NDIM] = {0.0, tp.rpmax, 0.5 * M_PI, 0.0};
  torus_state s;
  rho_func_g(x_pmax, tp, bh, s);
  if (s.rho <= 0.0) {
    return 0.0;
  }
  return s.press;
}

/***********************************************************************************
  torus_aphi():
   -- the covariant azimuthal component A_phi at a spherical position, given
      the local torus pressure. Returns zero outside the field region.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
torus_aphi(const CCTK_REAL x_spher[NDIM], const CCTK_REAL press,
           const avec_params &ap) {
  const CCTK_REAL pdiff = press - ap.pcut;
  if (pdiff <= 0.0) {
    return 0.0;
  }

  CCTK_REAL aphi = ap.Ab * pow(pdiff, ap.kappa);

  if (ap.use_sqrtg) {
    aphi *= x_spher[RR] * x_spher[RR] * sin(x_spher[TH]);
  }

  if (ap.n_r > 0) {
    aphi *= sin(M_PI * ap.n_r * linear_ramp(x_spher[RR], ap.rmin, ap.rmax));
  }

  if (ap.n_th > 0) {
    aphi *= sin(M_PI * ap.n_th * linear_ramp(x_spher[TH], ap.thmin, ap.thmax));
  }

  return aphi;
}

/***********************************************************************************
  torus_outer_radius():
   -- outermost equatorial Boyer-Lindquist radius at which the torus still has
      matter, used to size the normalization scan. Host only.
***********************************************************************************/
inline CCTK_REAL torus_outer_radius(const torus_params &tp,
                                    const bh_params &bh) {
  CCTK_REAL x[NDIM] = {0.0, tp.rpmax, 0.5 * M_PI, 0.0};
  torus_state s;

  CCTK_REAL r_out = tp.rpmax;
  const int nsteps = 4000;
  const CCTK_REAL fac = pow(R_DISK_MAX * bh.M / tp.rpmax, 1.0 / nsteps);

  for (int i = 0; i < nsteps; ++i) {
    x[RR] *= fac;
    rho_func_g(x, tp, bh, s);
    if (s.rho <= 0.0) {
      break;
    }
    r_out = x[RR];
  }
  return r_out;
}

/***********************************************************************************
  torus_pmag_at():
   -- magnetic pressure p_mag = b^2/2 at one point of the meridional plane, in
      the AsterX convention (Heaviside-Lorentz, see AsterX/src/fluxes.cxx):

          b^2 = ( gamma_ij B^i B^j + (alpha b^0)^2 ) / W^2 ,
          alpha b^0 = W B^i v_i .

      The field comes from the flux function directly, since A is purely
      azimuthal and everything is axisymmetric:

          B = ( -dA_phi/dz , 0 , dA_phi/dw ) / (w sqrt(gamma)) .

      This is a continuum evaluation, not the discrete curl AsterX applies, so
      it converges to the exact answer rather than to one grid's answer. The
      standalone tool cross-checks the two and finds them 0.2% apart on the
      test torus.

      Returns 0 outside the disk: the peak is taken over the torus, where
      p_tot is defined, and A_phi vanishes there anyway.

      Host only -- it calls disk_geom_at() and calc_vel_torus(), which want
      local 4x4 arrays.
***********************************************************************************/
inline CCTK_REAL torus_pmag_at(const coord_t coords, const CCTK_REAL w,
                               const CCTK_REAL z, const bh_params &bh,
                               const torus_params &tp,
                               const avec_params &ap) {
  if (!(w > 0.0)) {
    return 0.0;
  }

  const CCTK_REAL Rc = sqrt(w * w + z * z);

  const auto aphi_at = [&](const CCTK_REAL ww,
                           const CCTK_REAL zz) -> CCTK_REAL {
    const CCTK_REAL pos[NDIM] = {0.0, bh.x_cen + ww, bh.y_cen, bh.z_cen + zz};
    CCTK_REAL xs[NDIM];
    disk_spher_pos(coords, pos, bh, xs);
    of_geom gbl;
    bl_geom_func(xs, gbl, bh);
    torus_state st;
    rho_func(xs, gbl, tp, st);
    if (st.rho <= 0.0) {
      return CCTK_REAL(0.0);
    }
    return torus_aphi(xs, st.press, ap);
  };

  /* centred differences of the flux function */
  const CCTK_REAL del = 1.0e-5 * fmax(Rc, CCTK_REAL(1.0));
  const CCTK_REAL wlo = fmax(w - del, CCTK_REAL(1.0e-12));
  const CCTK_REAL dA_dw =
      (aphi_at(w + del, z) - aphi_at(wlo, z)) / (w + del - wlo);
  const CCTK_REAL dA_dz = (aphi_at(w, z + del) - aphi_at(w, z - del)) /
                          (2.0 * del);

  const CCTK_REAL pos[NDIM] = {0.0, bh.x_cen + w, bh.y_cen, bh.z_cen + z};
  CCTK_REAL x_spher[NDIM];
  of_geom geom;
  disk_geom_at(coords, pos, bh, x_spher, geom);

  const CCTK_REAL sqrt_g = geom.g;
  if (!(sqrt_g > 0.0)) {
    return 0.0;
  }

  of_geom geom_bl;
  bl_geom_func(x_spher, geom_bl, bh);
  torus_state s;
  rho_func(x_spher, geom_bl, tp, s);
  if (s.rho <= 0.0) {
    return 0.0;
  }

  const CCTK_REAL Bvec[3] = {-dA_dz / (w * sqrt_g), 0.0,
                             dA_dw / (w * sqrt_g)};

  const CCTK_REAL ucon_bl[NDIM] = {s.utcon, 0.0, 0.0, s.upcon};
  CCTK_REAL ucon[NDIM];
  calc_vel_torus(coords, pos, x_spher, ucon_bl, ucon, bh);

  const CCTK_REAL oalp = 1.0 / geom.alpha;
  const CCTK_REAL vel[3] = {(ucon[XX] / ucon[TT] + geom.beta[0]) * oalp,
                            (ucon[YY] / ucon[TT] + geom.beta[1]) * oalp,
                            (ucon[ZZ] / ucon[TT] + geom.beta[2]) * oalp};
  const CCTK_REAL W = geom.alpha * ucon[TT];

  CCTK_REAL B2 = 0.0;
  CCTK_REAL Bdotv = 0.0;
  for (int m = 0; m < 3; ++m) {
    for (int n = 0; n < 3; ++n) {
      const CCTK_REAL gmn = geom.gcov[m + 1][n + 1];
      B2 += gmn * Bvec[m] * Bvec[n];
      Bdotv += gmn * Bvec[m] * vel[n];
    }
  }

  return 0.5 * (B2 / (W * W) + Bdotv * Bdotv);
}

/***********************************************************************************
  torus_pmag_max():
   -- the peak magnetic pressure over the meridional plane, at the amplitude
      ap.Ab carries.

      A coarse (R, theta) sweep locates the peak, then a pattern search
      contracts a 9x9 stencil around it by a factor 4 per round. The coarse
      sweep alone would have to be very fine: for a single loop p_mag vanishes
      at the O-point and again at the surface, so the maximum sits on a narrow
      ridge in between.

      Host only.
***********************************************************************************/
inline CCTK_REAL torus_pmag_max(const coord_t coords, const bh_params &bh,
                                const torus_params &tp, const avec_params &ap,
                                const CCTK_REAL Rmax, const int nr,
                                const int nth, CCTK_REAL &w_at,
                                CCTK_REAL &z_at) {
  /* In quasi-isotropic coordinates the torus has a mirror image inside the
     throat, in the second asymptotic region, where sqrt(gamma) ~ 1e10. Never
     let it set the normalization. */
  const CCTK_REAL r_excise =
      (coords == coord_t::isotropic)
          ? 0.5 * sqrt(fmax(bh.Msq - bh.asq, CCTK_REAL(0.0)))
          : CCTK_REAL(0.0);

  const CCTK_REAL dR = Rmax / nr;
  const CCTK_REAL dth = M_PI / nth;

  CCTK_REAL best = 0.0;
  CCTK_REAL bR = tp.rpmax;
  CCTK_REAL bth = 0.5 * M_PI;

  for (int i = 0; i < nr; ++i) {
    const CCTK_REAL R = (i + 0.5) * dR;
    if (R <= r_excise) {
      continue;
    }
    for (int j = 0; j < nth; ++j) {
      const CCTK_REAL th = (j + 0.5) * dth;
      const CCTK_REAL p =
          torus_pmag_at(coords, R * sin(th), R * cos(th), bh, tp, ap);
      if (p > best) {
        best = p;
        bR = R;
        bth = th;
      }
    }
  }

  if (!(best > 0.0)) {
    w_at = 0.0;
    z_at = 0.0;
    return 0.0;
  }

  /* pattern search around the coarse winner */
  CCTK_REAL hR = dR;
  CCTK_REAL hth = dth;
  for (int round = 0; round < 10; ++round) {
    CCTK_REAL nR = bR;
    CCTK_REAL nth_best = bth;
    for (int i = -4; i <= 4; ++i) {
      for (int j = -4; j <= 4; ++j) {
        const CCTK_REAL R = bR + i * hR;
        const CCTK_REAL th = bth + j * hth;
        if (!(R > r_excise) || !(th > 0.0) || !(th < M_PI)) {
          continue;
        }
        const CCTK_REAL p =
            torus_pmag_at(coords, R * sin(th), R * cos(th), bh, tp, ap);
        if (p > best) {
          best = p;
          nR = R;
          nth_best = th;
        }
      }
    }
    bR = nR;
    bth = nth_best;
    hR *= 0.25;
    hth *= 0.25;
  }

  w_at = bR * sin(bth);
  z_at = bR * cos(bth);
  return best;
}

/***********************************************************************************
  setup_avec():
   -- host-side setup: turns the fractional pressure cutoff into an absolute
      one and packs the shape parameters. press_cut_frac is measured against
      the pressure maximum of the torus, following the AsterSeeds convention.

   -- if pmag_ratio > 0 the amplitude is not taken from Ab but solved for, so
      that

          max(p_mag) / max(p_tot) = pmag_ratio

      over the torus. This is the convention AthenaK's gr_torus.cpp normalises
      with, where the same statement is written as
      potential_beta_min = 1/pmag_ratio; note that the two maxima sit at
      different places (for a single loop p_mag vanishes at the pressure
      maximum, since the O-point of the loop sits exactly there).

      A_phi is linear in Ab and p_mag quadratic, so one scan at Ab = 1 fixes
      the amplitude exactly, with no iteration:

          Ab = sqrt( pmag_ratio * max(p_tot) / max(p_mag)|_{Ab = 1} ) .

      max(p_tot) is the pressure at the pressure maximum and is already known;
      only max(p_mag) has to be searched for.
***********************************************************************************/
inline avec_params setup_avec(const coord_t coords, const torus_params &tp,
                              const bh_params &bh,
                              const CCTK_REAL Ab, const CCTK_REAL kappa,
                              const CCTK_REAL press_cut_frac,
                              const bool use_sqrtg, const int n_r,
                              const int n_th, const CCTK_REAL rmin_over_M,
                              const CCTK_REAL rmax_over_M,
                              const CCTK_REAL thmin, const CCTK_REAL thmax,
                              const CCTK_REAL pmag_ratio, const bool verbose) {
  avec_params ap;

  ap.Ab = Ab;
  ap.kappa = kappa;
  ap.pcut = press_cut_frac * torus_press_max(tp, bh);
  ap.use_sqrtg = use_sqrtg;
  ap.n_r = n_r;
  ap.n_th = n_th;
  ap.rmin = bh.M * rmin_over_M;
  ap.rmax = bh.M * rmax_over_M;
  ap.thmin = thmin;
  ap.thmax = thmax;
  ap.pmag_max = 0.0;
  ap.ptot_max = 0.0;
  ap.w_pmag = 0.0;
  ap.z_pmag = 0.0;

  if ((ap.n_r > 0) && (ap.rmax <= ap.rmin)) {
    CCTK_ERROR("HydroDiskIDX: torus_Avec_rmax must be larger than "
               "torus_Avec_rmin when torus_Avec_Nr > 0");
  }
  if ((ap.n_th > 0) && (ap.thmax <= ap.thmin)) {
    CCTK_ERROR("HydroDiskIDX: torus_Avec_thmax must be larger than "
               "torus_Avec_thmin when torus_Avec_Ntheta > 0");
  }

  /* solve for the amplitude, if a target ratio was given */
  if (pmag_ratio > 0.0) {
    if (kappa < 1.0) {
      CCTK_VERROR(
          "HydroDiskIDX: torus_Avec_pmag_ratio needs torus_Avec_kappa >= 1, "
          "but it is %.6f.\n"
          "  A_phi ~ (P - Pcut)^kappa makes |grad A| ~ (P - Pcut)^(kappa-1), "
          "which diverges at the cutoff surface for kappa < 1. max(p_mag) is "
          "then infinite in the continuum and grows without bound under grid "
          "refinement -- measured to rise like h^(-1/2) at kappa = 1/2 -- so "
          "normalising on it would return whatever the scan mesh happens to "
          "resolve rather than a property of the solution.\n"
          "  Use torus_Avec_kappa = 1 (AthenaK's potential_rho_pow = 1 is the "
          "same choice, and is why its peak normalisation is well posed), or "
          "leave torus_Avec_pmag_ratio negative and set torus_Avec_Ab from a "
          "volume-integrated ratio with standalone/hydrodisk_bnorm, which "
          "converges at any kappa.",
          kappa);
    }
    ap.ptot_max = torus_press_max(tp, bh);
    if (!(ap.ptot_max > 0.0)) {
      CCTK_ERROR("HydroDiskIDX: the torus has no pressure maximum, so "
                 "torus_Avec_pmag_ratio has nothing to normalise against");
    }

    /* scan at unit amplitude; p_mag is quadratic in Ab */
    avec_params trial = ap;
    trial.Ab = 1.0;
    const CCTK_REAL Rmax = 1.05 * torus_outer_radius(tp, bh);
    const CCTK_REAL pmag_unit =
        torus_pmag_max(coords, bh, tp, trial, Rmax, AVEC_NORM_NR,
                       AVEC_NORM_NTH, ap.w_pmag, ap.z_pmag);

    if (!(pmag_unit > 0.0)) {
      CCTK_VERROR("HydroDiskIDX: the seed field vanishes everywhere, so "
                  "torus_Avec_pmag_ratio cannot be reached. Check "
                  "torus_Avec_press_cut = %.6e and the loop parameters.",
                  press_cut_frac);
    }

    ap.Ab = sqrt(pmag_ratio * ap.ptot_max / pmag_unit);
    ap.pmag_max = pmag_ratio * ap.ptot_max;
  }

  if (verbose) {
    CCTK_VINFO("HydroDiskIDX: seed magnetic field");
    if (pmag_ratio > 0.0) {
      CCTK_VINFO("  normalisation : max(p_mag)/max(p_tot) = %.16e "
                 "(1/beta_min)", pmag_ratio);
      CCTK_VINFO("                  max(p_tot) = %.16e at the pressure "
                 "maximum", ap.ptot_max);
      CCTK_VINFO("                  max(p_mag) = %.16e at (w, z) = "
                 "(%.6f, %.6f) M", ap.pmag_max, ap.w_pmag / bh.M,
                 ap.z_pmag / bh.M);
      CCTK_VINFO("                  -> torus_Avec_Ab = %.16e (solved, the "
                 "parameter was ignored)", ap.Ab);
    } else {
      CCTK_VINFO("  normalisation : from torus_Avec_Ab directly");
    }
    CCTK_VINFO("  Ab, kappa     : %.16e %.16e", ap.Ab, ap.kappa);
    CCTK_VINFO("  press_max     : %.16e", torus_press_max(tp, bh));
    CCTK_VINFO("  Pcut          : %.16e", ap.pcut);
    CCTK_VINFO("  r^2 sin(theta): %s", ap.use_sqrtg ? "on" : "off");
    if (ap.n_r > 0) {
      CCTK_VINFO("  radial loops  : N_r = %d over r = [%.16e, %.16e]", ap.n_r,
                 ap.rmin, ap.rmax);
    } else {
      CCTK_VINFO("  radial loops  : off (extent set by P > Pcut)");
    }
    if (ap.n_th > 0) {
      CCTK_VINFO("  polar loops   : N_theta = %d over theta = [%.16e, %.16e]",
                 ap.n_th, ap.thmin, ap.thmax);
      if ((ap.n_th % 2) == 0) {
        CCTK_VINFO("                  even N_theta: no net vertical flux "
                   "through any shell of constant r");
      } else {
        CCTK_VINFO("                  odd N_theta: net vertical flux through "
                   "shells of constant r");
      }
    } else {
      CCTK_VINFO("  polar loops   : off (single loop, net vertical flux)");
    }
  }

  return ap;
}

/***********************************************************************************
  torus_avec_cart():
   -- Cartesian components of the vector potential at a grid position.

      A_i dx^i = A_phi dphi with phi = atan2(y - y_cen, x - x_cen), so

        A_x = -(y - y_cen) A_phi / w^2,  A_y = (x - x_cen) A_phi / w^2,  A_z = 0

      with w^2 = (x - x_cen)^2 + (y - y_cen)^2. The azimuthal angle is the same
      in all three coordinate systems this thorn supports, so this holds for
      each of them.

      Note the explicit division by w^2: the AsterSeeds magTOV/magBNS routines
      write Avec_x = -y * Aphi_local, i.e. their Aphi_local carries an implicit
      factor of w^2. For a torus whose pressure falls off as a power law that
      extra weight pushes the O-point of the loop out to the outer edge of the
      disk instead of leaving it on the pressure maximum.

      A_phi vanishes wherever P <= Pcut, and the torus never reaches the axis,
      so the 1/w^2 is only ever evaluated inside the disk.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
torus_avec_cart(const coord_t coords, const CCTK_REAL xpos[NDIM],
                const bh_params &bh, const torus_params &tp,
                const avec_params &ap, CCTK_REAL A[3]) {
  A[0] = 0.0;
  A[1] = 0.0;
  A[2] = 0.0;

  if (ap.Ab == 0.0) {
    return;
  }

  const CCTK_REAL dx = xpos[XX] - bh.x_cen;
  const CCTK_REAL dy = xpos[YY] - bh.y_cen;
  const CCTK_REAL dz = xpos[ZZ] - bh.z_cen;

  /* In quasi-isotropic coordinates the map r_iso -> r_BL has a minimum at the
     throat r_iso = sqrt(M^2 - a^2)/2 and climbs again below it, so the torus
     has a mirror image just inside the origin, in the second asymptotic
     region. Never seed a field there. Coarse grids step over that shell
     anyway; a grid refined below h ~ 0.01 M near the origin would not. */
  if (coords == coord_t::isotropic) {
    const CCTK_REAL r_throat_sq =
        CCTK_REAL(0.25) * fmax(bh.Msq - bh.asq, CCTK_REAL(0.0));
    if (dx * dx + dy * dy + dz * dz <= r_throat_sq) {
      return;
    }
  }

  CCTK_REAL x_spher[NDIM];
  disk_spher_pos(coords, xpos, bh, x_spher);

  of_geom geom_bl;
  bl_geom_func(x_spher, geom_bl, bh);

  torus_state s;
  rho_func(x_spher, geom_bl, tp, s);
  if (s.rho <= 0.0) {
    return;
  }

  const CCTK_REAL aphi = torus_aphi(x_spher, s.press, ap);
  if (aphi == 0.0) {
    return;
  }

  const CCTK_REAL w2 = dx * dx + dy * dy;
  if (w2 <= 0.0) {
    return;
  }

  A[0] = -dy * aphi / w2;
  A[1] = dx * aphi / w2;
  A[2] = 0.0;
}

} // namespace HydroDisk

#endif // HYDRODISK_BFIELD_IMPL_HXX
