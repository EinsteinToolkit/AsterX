/* HydroDisk_ID.cxx
 *
 * CarpetX/AsterX driver routines for the HydroDiskIDX initial data:
 *
 *   HydroDiskIDX_ParamCheck     -- parameter consistency, reports the solution
 *   HydroDiskIDX_Set_Spacetime  -- analytic ADMBaseX variables (vertices)
 *   HydroDiskIDX_Torus          -- hydrostationary torus primitives (centers)
 *   HydroDiskIDX_Torus_Avec     -- seed vector potential of the torus (edges)
 *   HydroDiskIDX_Torus_Perturb  -- random perturbation of the torus pressure
 *   HydroDiskIDX_Bondi          -- relativistic Bondi primitives (centers)
 *
 * The conserved variables are built by AsterX_Prim2Con_Initial. The seed
 * magnetic field can either be left to AsterSeeds (AsterSeeds::Afield_config)
 * or, for the torus, be set here by HydroDiskIDX_Torus_Avec; do not enable
 * both at once, they write the same grid functions.
 */

#include <loop_device.hxx>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <cmath>
#include <cstdlib>
#include <vector>

#include "bfield_impl.hxx"
#include "bondi_impl.hxx"
#include "diskid.hxx"
#include "torus_impl.hxx"

namespace HydroDisk {

namespace {

coord_t parse_coords(const char *const kw) {
  if (CCTK_Equals(kw, "Boyer-Lindquist")) {
    return coord_t::boyer_lindquist;
  }
  if (CCTK_Equals(kw, "Kerr-Schild")) {
    return coord_t::kerr_schild;
  }
  if (CCTK_Equals(kw, "Isotropic")) {
    return coord_t::isotropic;
  }
  CCTK_VERROR("HydroDiskIDX: unknown coordinate system \"%s\"", kw);
  return coord_t::isotropic;
}

atmosphere_t parse_atmo(const char *const kw) {
  if (CCTK_Equals(kw, "isentropic-graded")) {
    return atmosphere_t::isentropic_graded;
  }
  if (CCTK_Equals(kw, "free-graded")) {
    return atmosphere_t::free_graded;
  }
  if (CCTK_Equals(kw, "constant")) {
    return atmosphere_t::constant;
  }
  CCTK_VERROR("HydroDiskIDX: unknown value \"%s\" for parameter atmo_type", kw);
  return atmosphere_t::isentropic_graded;
}

CCTK_REAL leakage_real_param(const char *const name) {
  int type;
  const void *const p = CCTK_ParameterGet(name, "LeakageBaseX", &type);
  if (p == nullptr || type != PARAMETER_REAL) {
    CCTK_VERROR("HydroDiskIDX: could not read LeakageBaseX::%s.", name);
  }
  return *static_cast<const CCTK_REAL *>(p);
}

/* The torus fixes its own unit system through torus_rho0 and torus_mol_weight,
   so that it also works without the leakage thorn. When LeakageBaseX is active
   the two must describe the same units, or the initial data and the evolution
   EOS would disagree about how much radiation a given temperature carries.
   Read through CCTK_ParameterGet rather than by inheriting LeakageBaseX: an
   initial-data thorn has no business depending on it. */
void check_units_against_leakage(const CCTK_REAL rho0,
                                 const CCTK_REAL mol_weight) {
  if (!CCTK_IsThornActive("LeakageBaseX")) {
    return;
  }

  const CCTK_REAL rho0_lk =
      leakage_rho0_cgs(leakage_real_param("eddington_mass"),
                       leakage_real_param("eddington_accrate_ratio"));
  if (fabs(rho0 - rho0_lk) > 1.0e-10 * fabs(rho0_lk)) {
    CCTK_VPARAMWARN("HydroDiskIDX::torus_rho0 = %.16e g/cm^3 disagrees with "
                    "the LeakageBaseX density unit %.16e g/cm^3 "
                    "(oneMsun2cgsRho / eddington_mass * "
                    "eddington_accrate_ratio). The initial torus and "
                    "EOSX::Rad_idealgas would then use different radiation "
                    "constants.",
                    rho0, rho0_lk);
  }

  const CCTK_REAL mu_lk = leakage_real_param("mol_weight");
  if (fabs(mol_weight - mu_lk) > 1.0e-10 * fabs(mu_lk)) {
    CCTK_VPARAMWARN("HydroDiskIDX::torus_mol_weight = %.16e disagrees with "
                    "LeakageBaseX::mol_weight = %.16e; the two would use "
                    "different temperature units.",
                    mol_weight, mu_lk);
  }
}

} // namespace

/***********************************************************************************
  HydroDiskIDX_ParamCheck():
   -- parameter consistency checks, plus a one-off report of the global solution
      (this is a GLOBAL routine, so it is the natural place to solve for and
      print the torus / Bondi parameters exactly once).
***********************************************************************************/
extern "C" void HydroDiskIDX_ParamCheck(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_HydroDiskIDX_ParamCheck;
  DECLARE_CCTK_PARAMETERS;

  const bool is_bondi = CCTK_Equals(initial_hydro, "hydro_bondi_id");
  const bool is_torus = CCTK_Equals(initial_hydro, "hydro_torus_id");

  if (!is_bondi && !is_torus) {
    return;
  }

  const char *const coord_kw = is_bondi ? bondi_coordinates : torus_coordinates;
  const coord_t coords = parse_coords(coord_kw);

  const bh_params bh =
      is_bondi ? make_bh_params(bondi_central_mass[0], bondi_central_spin[0],
                                bh_bondi_pos_x[0], bh_bondi_pos_y[0],
                                bh_bondi_pos_z[0])
               : make_bh_params(torus_central_mass, torus_central_spin,
                                torus_pos_x, torus_pos_y, torus_pos_z);

  /* The extrinsic curvature is available in closed form for quasi-isotropic
     Kerr (iso_cart_adm), for Cartesian Kerr-Schild at any spin (ks_cart_adm)
     and for Boyer-Lindquist with vanishing spin (schw_cart_adm, static
     slicing). Spinning Boyer-Lindquist is the one remaining gap, and there
     the spacetime has to come from another thorn. */
  if (set_ADM_variables || HydroDisk_Cowling) {
    if (coords == coord_t::boyer_lindquist && bh.a != 0.0) {
      CCTK_PARAMWARN("HydroDiskIDX can only set ADMBaseX variables in "
                     "Boyer-Lindquist coordinates for a non-spinning central "
                     "object (the slicing is static there, so K_ij = 0). Use "
                     "\"Isotropic\" coordinates for a spinning hole.");
    }
  }

  if (is_bondi) {
    if (num_bondi_sols > 1) {
      CCTK_PARAMWARN("Currently only one Bondi solution is supported, please "
                     "change [num_bondi_sols]");
    }
    if (bondi_central_spin[0] != 0.0) {
      CCTK_PARAMWARN("There is no relativistic Bondi solution for a spinning "
                     "black hole, please set bondi_central_spin[0] = 0");
    }
    if (bondi_rmax[0] <= bondi_rmin[0]) {
      CCTK_PARAMWARN("bondi_rmax must be larger than bondi_rmin");
    }
    if (r_sonicpt_bondi < bh.M * bondi_rmin[0]) {
      CCTK_PARAMWARN("The sonic point lies below the solution domain, please "
                     "decrease bondi_rmin");
    }
    if (r_sonicpt_bondi > bh.M * bondi_rmax[0]) {
      CCTK_PARAMWARN("The sonic point lies beyond the solution domain, please "
                     "increase bondi_rmax");
    }

    if (verbose) {
      CCTK_VINFO("HydroDiskIDX: relativistic Bondi initial data in %s "
                 "coordinates",
                 coord_kw);
      set_bondi_parameters(bh.M, mdot_sonicpt_bondi, r_sonicpt_bondi,
                           bondi_adiabatic_index, true);
    }
  }

  if (torus_set_Avec && !is_torus) {
    CCTK_PARAMWARN("HydroDiskIDX::torus_set_Avec only applies to the torus "
                   "initial data; set HydroBaseX::initial_hydro = "
                   "\"hydro_torus_id\" or switch it off.");
  }

  if (is_torus) {
    /* The isotropic and Kerr-Schild paths carry bh.M through everything they
       do -- the radii (tp.rin = M * torus_rin), the metric, the extrinsic
       curvature and the velocity transform -- so any central mass is fine
       there. The Boyer-Lindquist path has not been verified away from
       M = 1. */
    if ((torus_central_mass != 1.0) && (coords != coord_t::isotropic) &&
        (coords != coord_t::kerr_schild)) {
      CCTK_PARAMWARN("Currently only Isotropic and Kerr-Schild coordinates "
                     "are fully implemented for a central mass different "
                     "from unity");
    }
    if (torus_rpmax <= torus_rin) {
      CCTK_PARAMWARN("torus_rpmax must be larger than torus_rin");
    }

    if (verbose) {
      CCTK_VINFO("HydroDiskIDX: torus initial data in %s coordinates",
                 coord_kw);
    }
    /* Solving here as well means an unsolvable parameter combination -- or one
       whose torus comes out unbound -- is caught at PARAMCHECK rather than
       half way through initial data. This runs whether or not the solution is
       reported, so that the checks inside setup_torus always fire. */
    check_units_against_leakage(torus_rho0, torus_mol_weight);
    /* kappa is the constant of the total-pressure polytrope, so the
       isentropic atmosphere P = kappa rho^Gamma remains meaningful whatever
       torus_arad is. */
    setup_torus(bh, CCTK_Equals(torus_type, "Keplerian"),
                torus_adiabatic_index, torus_rin, torus_rpmax, torus_omega_exp,
                torus_omega_exp_auto, torus_arad, torus_rho0, torus_mol_weight,
                verbose);
  }
}

/***********************************************************************************
  HydroDiskIDX_Set_Spacetime():
   -- analytic ADM variables of the central object, on the vertices.
***********************************************************************************/
extern "C" void HydroDiskIDX_Set_Spacetime(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_HydroDiskIDX_Set_Spacetime;
  DECLARE_CCTK_PARAMETERS;

  const bool is_bondi = CCTK_Equals(initial_hydro, "hydro_bondi_id");

  const coord_t coords =
      parse_coords(is_bondi ? bondi_coordinates : torus_coordinates);

  const bh_params bh =
      is_bondi ? make_bh_params(bondi_central_mass[0], bondi_central_spin[0],
                                bh_bondi_pos_x[0], bh_bondi_pos_y[0],
                                bh_bondi_pos_z[0])
               : make_bh_params(torus_central_mass, torus_central_spin,
                                torus_pos_x, torus_pos_y, torus_pos_z);

  if (coords == coord_t::boyer_lindquist && bh.a != 0.0) {
    CCTK_ERROR("HydroDiskIDX_Set_Spacetime: no closed-form extrinsic curvature "
               "is available for this coordinate system; see the ParamCheck "
               "message");
  }

  grid.loop_all_device<0, 0, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const CCTK_REAL xpos[NDIM] = {0.0, p.x, p.y, p.z};

        CCTK_REAL gxx_l, gxy_l, gxz_l, gyy_l, gyz_l, gzz_l;
        CCTK_REAL alp_l, betax_l, betay_l, betaz_l;
        CCTK_REAL kxx_l, kxy_l, kxz_l, kyy_l, kyz_l, kzz_l;

        /* an if / else chain rather than a switch: every branch then
           definitely assigns the locals, so no compiler can call them
           possibly-uninitialised. Spinning Boyer-Lindquist never gets here,
           it is rejected above. */
        if (coords == coord_t::isotropic) {
          iso_cart_adm(xpos, bh, gxx_l, gxy_l, gxz_l, gyy_l, gyz_l, gzz_l,
                       alp_l, betax_l, betay_l, betaz_l, kxx_l, kxy_l, kxz_l,
                       kyy_l, kyz_l, kzz_l);
        } else if (coords == coord_t::kerr_schild) {
          ks_cart_adm(xpos, bh, gxx_l, gxy_l, gxz_l, gyy_l, gyz_l, gzz_l,
                      alp_l, betax_l, betay_l, betaz_l, kxx_l, kxy_l, kxz_l,
                      kyy_l, kyz_l, kzz_l);
        } else {
          schw_cart_adm(xpos, bh, gxx_l, gxy_l, gxz_l, gyy_l, gyz_l, gzz_l,
                        alp_l, betax_l, betay_l, betaz_l, kxx_l, kxy_l, kxz_l,
                        kyy_l, kyz_l, kzz_l);
        }

        gxx(p.I) = gxx_l;
        gxy(p.I) = gxy_l;
        gxz(p.I) = gxz_l;
        gyy(p.I) = gyy_l;
        gyz(p.I) = gyz_l;
        gzz(p.I) = gzz_l;

        kxx(p.I) = kxx_l;
        kxy(p.I) = kxy_l;
        kxz(p.I) = kxz_l;
        kyy(p.I) = kyy_l;
        kyz(p.I) = kyz_l;
        kzz(p.I) = kzz_l;

        alp(p.I) = alp_l;
        betax(p.I) = betax_l;
        betay(p.I) = betay_l;
        betaz(p.I) = betaz_l;

        dtalp(p.I) = 0.0;
        dtbetax(p.I) = 0.0;
        dtbetay(p.I) = 0.0;
        dtbetaz(p.I) = 0.0;
      });
}

/***********************************************************************************
  HydroDiskIDX_Torus():
   -- hydrostationary torus primitives, on the cell centers.

   -- runs on the host: the per-point evaluation needs the full 4-metric and
      its Jacobians in local arrays, which is a poor fit for a device kernel
      and buys nothing for a routine that is executed once.
***********************************************************************************/
extern "C" void HydroDiskIDX_Torus(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_HydroDiskIDX_Torus;
  DECLARE_CCTK_PARAMETERS;

  const bh_params bh = make_bh_params(torus_central_mass, torus_central_spin,
                                      torus_pos_x, torus_pos_y, torus_pos_z);
  const coord_t coords = parse_coords(torus_coordinates);
  const atmosphere_t atm_t = parse_atmo(atmo_type);

  const torus_params tp =
      setup_torus(bh, CCTK_Equals(torus_type, "Keplerian"),
                  torus_adiabatic_index, torus_rin, torus_rpmax,
                  torus_omega_exp, torus_omega_exp_auto, torus_arad,
                  torus_rho0, torus_mol_weight, false);

  grid.loop_all<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_HOST(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const CCTK_REAL xpos[NDIM] = {0.0, p.x, p.y, p.z};

        CCTK_REAL x_spher[NDIM];
        of_geom geom;
        disk_geom_at(coords, xpos, bh, x_spher, geom);

        /* the solution itself is built in spherical Boyer-Lindquist
           coordinates, whatever the coordinates of the grid are */
        of_geom geom_bl;
        bl_geom_func(x_spher, geom_bl, bh);

        torus_state s;
        rho_func(x_spher, geom_bl, tp, s);

        CCTK_REAL rho_l, press_l, eps_l, temp_l;
        CCTK_REAL velx_l, vely_l, velz_l;

        if (s.rho > 0.0) {

          /* purely azimuthal orbital motion */
          const CCTK_REAL ucon_bl[NDIM] = {s.utcon, 0.0, 0.0, s.upcon};
          CCTK_REAL ucon[NDIM];
          calc_vel_torus(coords, xpos, x_spher, ucon_bl, ucon, bh);

          rho_l = s.rho;
          eps_l = s.uu / s.rho;
          press_l = s.press;
	  temp_l = s.temp;

          /* Valencia 3-velocity  v^i = (u^i/u^t + beta^i)/alpha */
          const CCTK_REAL oalp = 1.0 / geom.alpha;
          velx_l = (ucon[XX] / ucon[TT] + geom.beta[0]) * oalp;
          vely_l = (ucon[YY] / ucon[TT] + geom.beta[1]) * oalp;
          velz_l = (ucon[ZZ] / ucon[TT] + geom.beta[2]) * oalp;

        } else {

          const CCTK_REAL dx = p.x - bh.x_cen;
          const CCTK_REAL dy = p.y - bh.y_cen;
          const CCTK_REAL dz = p.z - bh.z_cen;
          const CCTK_REAL rr = sqrt(dx * dx + dy * dy + dz * dz);

          set_atmosphere(atm_t, rr, tp.gam, tp.adiab, rho_min, press_min, nrho,
                         npress, rho_l, press_l, eps_l);
	  temp_l = press_l / (rho_l + 1.0e-300);
          velx_l = 0.0;
          vely_l = 0.0;
          velz_l = 0.0;
        }

        rho(p.I) = rho_l;
        press(p.I) = press_l;
        eps(p.I) = eps_l;
	temperature(p.I) = temp_l;
        velx(p.I) = velx_l;
        vely(p.I) = vely_l;
        velz(p.I) = velz_l;
      });
}

/***********************************************************************************
  HydroDiskIDX_Torus_Avec():
   -- seed vector potential of the torus, sampled directly on the staggered
      edges where AsterX stores Avec.

   -- the pressure is taken from the analytic solution, not from
      HydroBaseX::press, so the field is built from the pristine (unperturbed)
      pressure and needs no cell-to-edge averaging of its own.

   -- runs on the host, like the other torus routines.
***********************************************************************************/
extern "C" void HydroDiskIDX_Torus_Avec(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_HydroDiskIDX_Torus_Avec;
  DECLARE_CCTK_PARAMETERS;

  const bh_params bh = make_bh_params(torus_central_mass, torus_central_spin,
                                      torus_pos_x, torus_pos_y, torus_pos_z);
  const coord_t coords = parse_coords(torus_coordinates);

  const torus_params tp =
      setup_torus(bh, CCTK_Equals(torus_type, "Keplerian"),
                  torus_adiabatic_index, torus_rin, torus_rpmax,
                  torus_omega_exp, torus_omega_exp_auto, torus_arad,
                  torus_rho0, torus_mol_weight, false);

  const avec_params ap = setup_avec(
      coords, tp, bh, torus_Avec_Ab, torus_Avec_kappa, torus_Avec_press_cut,
      torus_Avec_use_sqrtg, torus_Avec_Nr, torus_Avec_Ntheta, torus_Avec_rmin,
      torus_Avec_rmax, torus_Avec_thmin, torus_Avec_thmax,
      torus_Avec_pmag_ratio, verbose);

  /* Avec_x is {cvv}, Avec_y is {vcv} and Avec_z is {vvc}: one loop each, with
     A evaluated at the coordinates of that edge. */
  grid.loop_all<1, 0, 0>(
      grid.nghostzones,
      [=] CCTK_HOST(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const CCTK_REAL xpos[NDIM] = {0.0, p.x, p.y, p.z};
        CCTK_REAL A[3];
        torus_avec_cart(coords, xpos, bh, tp, ap, A);
        Avec_x(p.I) = A[0];
      });

  grid.loop_all<0, 1, 0>(
      grid.nghostzones,
      [=] CCTK_HOST(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const CCTK_REAL xpos[NDIM] = {0.0, p.x, p.y, p.z};
        CCTK_REAL A[3];
        torus_avec_cart(coords, xpos, bh, tp, ap, A);
        Avec_y(p.I) = A[1];
      });

  grid.loop_all<0, 0, 1>(grid.nghostzones,
                         [=] CCTK_HOST(const Loop::PointDesc &p)
                             CCTK_ATTRIBUTE_ALWAYS_INLINE { Avec_z(p.I) = 0.0; });
}

/***********************************************************************************
  HydroDiskIDX_Torus_Perturb():
   -- random cell-to-cell perturbation of the internal energy density inside the
      disk, scheduled after the seed magnetic field so that the field can be
      built from the pristine pressure.

   -- rand() is a host function, so this loop cannot run on the device.
***********************************************************************************/
extern "C" void HydroDiskIDX_Torus_Perturb(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_HydroDiskIDX_Torus_Perturb;
  DECLARE_CCTK_PARAMETERS;

  if (torus_perturbation_size == 0.0) {
    return;
  }

  const bh_params bh = make_bh_params(torus_central_mass, torus_central_spin,
                                      torus_pos_x, torus_pos_y, torus_pos_z);
  const coord_t coords = parse_coords(torus_coordinates);

  const torus_params tp =
      setup_torus(bh, CCTK_Equals(torus_type, "Keplerian"),
                  torus_adiabatic_index, torus_rin, torus_rpmax,
                  torus_omega_exp, torus_omega_exp_auto, torus_arad,
                  torus_rho0, torus_mol_weight, false);

  grid.loop_all<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_HOST(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const CCTK_REAL xpos[NDIM] = {0.0, p.x, p.y, p.z};

        CCTK_REAL x_spher[NDIM];
        disk_spher_pos(coords, xpos, bh, x_spher);

        of_geom geom_bl;
        bl_geom_func(x_spher, geom_bl, bh);

        torus_state s;
        rho_func(x_spher, geom_bl, tp, s);

        /* only the disk itself is perturbed, never the atmosphere */
        if (s.rho > 0.0) {

          /* random number in [0,1), snippet courtesy
             http://daviddeley.com/random/crandom.htm */
          const CCTK_REAL random_number_between_0_and_1 =
              ((CCTK_REAL)rand() / ((CCTK_REAL)(RAND_MAX) + (CCTK_REAL)(1)));

          /* u -> u * (1 + GRscale*(RAND[0,1) - 1/2)); with
             P = (Gamma-1) rho eps this is the same factor on eps and P */
          const CCTK_REAL fac =
              1.0 + torus_perturbation_size *
                        (random_number_between_0_and_1 - 0.5);

          eps(p.I) *= fac;
          press(p.I) *= fac;
	  temperature(p.I) = solve_temperature(rho(p.I), press(p.I), tp.arad);
        }
      });
}

/***********************************************************************************
  HydroDiskIDX_Bondi():
   -- relativistic Bondi primitives, on the cell centers. Host only: the
      per-radius Newton-Raphson solve keeps its original fallbacks.
***********************************************************************************/
extern "C" void HydroDiskIDX_Bondi(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_HydroDiskIDX_Bondi;
  DECLARE_CCTK_PARAMETERS;

  const bh_params bh =
      make_bh_params(bondi_central_mass[0], bondi_central_spin[0],
                     bh_bondi_pos_x[0], bh_bondi_pos_y[0], bh_bondi_pos_z[0]);
  const coord_t coords = parse_coords(bondi_coordinates);
  const atmosphere_t atm_t = parse_atmo(atmo_type);

  const bondi_params bp =
      set_bondi_parameters(bh.M, mdot_sonicpt_bondi, r_sonicpt_bondi,
                           bondi_adiabatic_index, false);

  const CCTK_REAL gam = bp.gam;
  const CCTK_REAL rmin_bondi = bh.M * bondi_rmin[0];
  const CCTK_REAL rmax_bondi = bh.M * bondi_rmax[0];
  const int nbondi = n_bondi_pts[0];

  /*********************************************************************************
     GLOBAL RADIAL SOLUTION
     Only used to hand a good initial guess to the per-point solve below; it is
     built by starting at the sonic point, where the solution is known, and
     spreading outwards in both directions.
  *********************************************************************************/
  const CCTK_REAL logrmin = log10(rmin_bondi);
  const CCTK_REAL dlogr = (log10(rmax_bondi) - logrmin) / (1.0 * (nbondi - 1));

  std::vector<CCTK_REAL> r_bondi(nbondi);
  std::vector<CCTK_REAL> rho_bondi(nbondi);

  for (int i = 0; i < nbondi; i++) {
    r_bondi[i] = pow(10.0, logrmin + dlogr * i);
  }

  /* index of the table point closest to the sonic point */
  int imin = 0;
  CCTK_REAL dr_min = 1.0e200;
  for (int i = 0; i < nbondi; i++) {
    const CCTK_REAL dr = fabs(r_bondi[i] - bp.rs);
    if (dr < dr_min) {
      dr_min = dr;
      imin = i;
    }
  }

  CCTK_REAL rhotmp = -1.0; /* negative: let find_bondi_solution() guess */
  CCTK_REAL utmp = 0.0;
  CCTK_REAL vtmp = 0.0;

  for (int i = imin; i < nbondi; i++) {
    if (find_bondi_solution(r_bondi[i], rhotmp, utmp, vtmp, bp)) {
      CCTK_VWARN(CCTK_WARN_ALERT,
                 "HydroDiskIDX_Bondi: outward sweep failed at r = %.16e",
                 r_bondi[i]);
      rhotmp = -1.0;
    }
    rho_bondi[i] = fmax(rhotmp, rho_min);
  }

  rhotmp = -1.0;

  for (int i = imin - 1; i >= 0; i--) {
    if (find_bondi_solution(r_bondi[i], rhotmp, utmp, vtmp, bp)) {
      CCTK_VWARN(CCTK_WARN_ALERT,
                 "HydroDiskIDX_Bondi: inward sweep failed at r = %.16e",
                 r_bondi[i]);
      rhotmp = -1.0;
    }
    rho_bondi[i] = fmax(rhotmp, rho_min);
  }

  /*********************************************************************************
     LOAD THE GRID FUNCTIONS WITH THE SOLUTION
  *********************************************************************************/
  grid.loop_all<1, 1, 1>(
      grid.nghostzones, [&] CCTK_HOST(const Loop::PointDesc &p) {
        const CCTK_REAL xpos[NDIM] = {0.0, p.x, p.y, p.z};

        CCTK_REAL x_spher[NDIM];
        of_geom geom;
        disk_geom_at(coords, xpos, bh, x_spher, geom);

        const CCTK_REAL rspher = x_spher[RR];

        /* nearest table point, clamped: the table only provides a guess */
        int j = (int)(0.5 + (log10(rspher) - logrmin) / dlogr);
        j = (j < 0) ? 0 : j;
        j = (j > (nbondi - 1)) ? (nbondi - 1) : j;

        CCTK_REAL rho_p = rho_bondi[j];
        CCTK_REAL u_p = 0.0;
        CCTK_REAL v_p = 0.0;

        if (find_bondi_solution(rspher, rho_p, u_p, v_p, bp)) {

          CCTK_VWARN(CCTK_WARN_ALERT,
                     "HydroDiskIDX_Bondi: no solution at r = %.16e (x, y, z = "
                     "%.16e %.16e %.16e); setting the atmosphere there",
                     rspher, p.x, p.y, p.z);

          CCTK_REAL rho_l, press_l, eps_l;
          set_atmosphere(atm_t, rspher, gam, bp.K, rho_min, press_min, nrho,
                         npress, rho_l, press_l, eps_l);
          rho(p.I) = rho_l;
          press(p.I) = press_l;
          eps(p.I) = eps_l;
          velx(p.I) = 0.0;
          vely(p.I) = 0.0;
          velz(p.I) = 0.0;
          return;
        }

        /* density floor; the fluid is kept at rest in that case */
        if (rho_p < rho_min) {
          rho_p = rho_min;
          u_p = bp.K * pow(rho_p, gam) / (gam - 1.0);
        }

        CCTK_REAL ucon[NDIM];
        calc_vel_bondi(coords, v_p, xpos, x_spher, ucon, bh);

        const CCTK_REAL oalp = 1.0 / geom.alpha;

        rho(p.I) = rho_p;
        eps(p.I) = u_p / rho_p;
        press(p.I) = (gam - 1.0) * u_p;
        velx(p.I) = (ucon[XX] / ucon[TT] + geom.beta[0]) * oalp;
        vely(p.I) = (ucon[YY] / ucon[TT] + geom.beta[1]) * oalp;
        velz(p.I) = (ucon[ZZ] / ucon[TT] + geom.beta[2]) * oalp;
      });
}

} // namespace HydroDisk
