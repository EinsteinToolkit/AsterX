/* hydrodisk_bnorm.cxx
 *
 * Standalone normalization tool for the HydroDiskIDX torus seed magnetic
 * field. It compiles against the very same solution headers the thorn uses
 * (../src/diskid.hxx, ../src/torus_impl.hxx, ../src/bfield_impl.hxx) through
 * the Cactus shim in shim/, so the torus and the vector potential are
 * guaranteed to be the ones the run will actually see.
 *
 * What it does
 * ------------
 * Integrates
 *
 *     I_mag = \int p_mag sqrt(gamma) d^3x ,  p_mag = b^2 / 2
 *     I_tot = \int p_tot sqrt(gamma) d^3x
 *
 * over the disk. Every factor of the integrand is axisymmetric -- the Kerr
 * spacetime, the torus, A_phi -- so the phi integral is exactly 2 pi and what
 * is left is a two-dimensional quadrature over the meridional plane
 * (--grid axisym, the default). The poloidal field comes from the flux
 * function directly, B ~ (-dA_phi/dz, 0, dA_phi/dw)/(w sqrt(gamma)), so no
 * three-dimensional grid is involved at all.
 *
 * --grid cartesian is kept as a cross-check: it lays down a uniform Cartesian
 * grid, samples Avec on the staggered edges exactly where AsterX stores it and
 * applies the same discrete curl (AsterX_ComputedBstagFromA /
 * AsterX_ComputedBFromdBstag at mag_correction_order = 2). It is ~35x slower
 * and only second-order accurate, but it answers "what does the grid actually
 * see?". The two agree to 0.2% on the test torus.
 *
 * Because Avec is linear in Ab and p_mag is quadratic in it, a single pass
 * fixes the amplitude exactly:
 *
 *     Ab = Ab_trial * sqrt(target / R) ,   R = I_mag / I_tot
 *
 * so no iteration is needed. Three conventions for R are reported, since
 * "the magnetic pressure is 1% of the total thermal pressure" is ambiguous:
 * volume integrated, rest-mass weighted (the analogue of White et al. 2020,
 * Eq. 4) and peak-to-peak.
 *
 * Magnetic pressure follows the AsterX convention exactly (see
 * AsterX/src/fluxes.cxx): Heaviside-Lorentz units, p_mag = b^2 / 2 with
 *
 *     b^2 = ( gamma_ij B^i B^j + (alpha b^0)^2 ) / W^2 ,
 *     alpha b^0 = W B^i v_i ,   B^i = dB^i / sqrt(gamma) .
 *
 * The cross term does not vanish: in Kerr-Schild the Eulerian v^r = beta^r /
 * alpha is nonzero even though the torus has u^r = 0. It is small (of order
 * (2M/r)^2 relative to the first term) but it is carried here exactly.
 *
 * Radiation, density scale and the adiabat
 * ---------------------------------------
 * The *total* pressure is polytropic and radiation is split out of it in local
 * thermal equilibrium, one temperature for both:
 *
 *     P = kappa rho^Gamma = rho T + a T^4/3 ,  eps = T/(Gamma-1) + a T^4/rho
 *
 * kappa is not an input. It is fixed by normalising the peak density of the
 * torus to exactly 1: with the total pressure on the polytrope the enthalpy
 * relation hm1 = c_g kappa rho^(Gamma-1) is linear, so rho = 1 gives
 * kappa = hm1_max / c_g. With rho a pure number, --rho0 is its scale in
 * g/cm^3.
 *
 * That scale also fixes the radiation constant, which is not free:
 *
 *     a = a_cgs (mu m_p c^2 / k_B)^4 / (c^2 rho0)          a ~ 1/rho0
 *
 * --arad is a dimensionless fraction of it in [0, 1]: 1 (the default) is full
 * LTE, 0 a pure ideal gas. The numbers match lkx_constants, so a is the same
 * constant EOSX::Rad_idealgas evolves with when rho0 equals the LeakageBaseX
 * density unit; the thorn checks that at PARAMCHECK.
 *
 * The Bernoulli integral fixing h(r,theta) is untouched by any of this -- it is
 * purely geometric. What the EOS changes is the inversion h -> (rho, T); see
 * invert_enthalpy() in ../src/torus_impl.hxx, which inverts the polytrope for
 * rho in closed form and then splits the resulting total pressure into gas and
 * radiation, exactly as AthenaK's gr_torus.cpp does.
 *
 * Note that the split changes eps, so the true mixture enthalpy differs from
 * the c_g P/rho that went into the integral by (a T^4/3rho)(4 - c_g). The two
 * agree at Gamma = 4/3, where gas and radiation share one adiabat; away from
 * it the radiative torus is stationary only to that order. Note also that in
 * the run the EOS prefactor is pref = rad_prefactor(od, rad_ramp), which
 * depends on the local optical depth; a position-dependent a would not be
 * barotropic at all, so a constant a is the optically thick limit.
 *
 * Build:  make            (add OPENMP=1 for a threaded build)
 * Usage:  ./hydrodisk_bnorm --help
 */

#include <cctk.h>

#ifdef HAVE_HDF5
#include <hdf5.h>
#endif

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "bfield_impl.hxx"
#include "diskid.hxx"
#include "torus_impl.hxx"

using namespace HydroDisk;

namespace {

/*********************************************************************************
  Command line
*********************************************************************************/
struct options {
  /* central object */
  CCTK_REAL M = 1.0;
  CCTK_REAL spin = 0.0;

  /* torus, defaults matching HydroDiskIDX/param.ccl */
  std::string coords = "iso";
  std::string type = "keplerian";
  CCTK_REAL gam = 1.66666666666667;
  CCTK_REAL rin = 15.0;
  CCTK_REAL rpmax = 25.0;
  CCTK_REAL qexp = 1.68;
  bool qauto = false;     /* fix qexp from the cusp condition l(rin)=l_K(rin) */

  /* seed field, defaults matching HydroDiskIDX/param.ccl */
  CCTK_REAL Ab = 1.0;
  CCTK_REAL kappa = 0.5;
  CCTK_REAL pcut = 1.0e-3;
  bool sqrtg = false;
  int n_r = 0;
  int n_th = 0;
  CCTK_REAL armin = 15.0;
  CCTK_REAL armax = 1000.0;
  CCTK_REAL thmin = M_PI / 6.0;
  CCTK_REAL thmax = 5.0 * M_PI / 6.0;

  /* integration */
  std::string grid = "axisym"; /* axisym | cartesian */
  int nr = 3000;               /* axisym: radial quadrature points */
  int nth = 1500;              /* axisym: polar quadrature points */
  CCTK_REAL fdeps = 1.0e-5;    /* axisym: relative step of the dA_phi stencil */
  CCTK_REAL L = -1.0; /* outer radius / box half width; < 0 = automatic */
  int N = 192;        /* cartesian: cells per dimension */
  CCTK_REAL target = 0.01;
  CCTK_REAL arad = 1.0;   /* fraction of the radiation constant, 0..1 */
  /* unit system; rho0 is the density scale in g/cm^3 and fixes a */
  CCTK_REAL rho0 = 2.1402720320452286e-05;
  CCTK_REAL mol_weight = 0.5;
  CCTK_REAL pfloor = 0.0; /* exclude P < pfloor * press_max from the integrals */
  CCTK_REAL rexcise = -1.0; /* inner cutoff radius; < 0 = automatic */

  /* optional HDF5 snapshot of the meridional plane; empty = write nothing */
  std::string output_file;
  int out_nx = 512;
  int out_nz = 512;
  CCTK_REAL out_L = -1.0; /* half extent of the snapshot; < 0 = same as --L */

  bool verbose = false;
};

/* Accumulated volume integrals, filled by either integrator. */
struct results {
  CCTK_REAL i_mag = 0.0;      /* \int p_mag sqrt(g) dV, inside the disk */
  CCTK_REAL i_mag_all = 0.0;  /* the same, without the disk mask */
  CCTK_REAL i_tot = 0.0;      /* \int p_tot sqrt(g) dV */
  CCTK_REAL i_gas = 0.0;      /* \int p_gas sqrt(g) dV */
  CCTK_REAL i_rho = 0.0;      /* \int rho sqrt(g) dV */
  CCTK_REAL i_binv_rho = 0.0; /* \int (p_mag/p_tot) rho sqrt(g) dV */
  CCTK_REAL p_mag_max = 0.0;
  CCTK_REAL p_tot_max = 0.0;
  CCTK_REAL p_mag_edge = 0.0; /* largest p_mag at the outer edge of the domain */
  long n_pts = 0;
};

void usage() {
  std::printf(
      "hydrodisk_bnorm -- seed field normalization for the HydroDiskIDX "
      "torus\n\n"
      "Central object:\n"
      "  --M <v>          central mass                          [1.0]\n"
      "  --spin <v>       dimensionless spin                    [0.0]\n\n"
      "Torus (HydroDiskIDX torus_* parameters):\n"
      "  --coords <s>     bl | ks | iso                         [iso]\n"
      "  --type <s>       keplerian | fat                       [keplerian]\n"
      "  --gamma <v>      torus_adiabatic_index                 [1.6667]\n"
      "  --rin <v>        torus_rin, in M                       [15]\n"
      "  --rpmax <v>      torus_rpmax, in M                     [25]\n"
      "  --qexp <v>       torus_omega_exp                       [1.68]\n"
      "  --qauto          fix qexp from l(rin) = l_K(rin) instead,\n"
      "                   i.e. put a cusp at the inner edge      [off]\n\n"
      "Seed field (HydroDiskIDX torus_Avec_* parameters):\n"
      "  --Ab <v>         trial amplitude                       [1.0]\n"
      "  --kappa <v>      exponent of (P - Pcut)                [0.5]\n"
      "  --pcut <v>       cutoff, as a fraction of press_max    [1e-3]\n"
      "  --sqrtg          multiply A_phi by r^2 sin(theta)      [off]\n"
      "  --Nr <n>         radial loops, 0 = no radial sine      [0]\n"
      "  --Ntheta <n>     polar loops, 0 = no polar sine        [0]\n"
      "  --armin <v>      radial ramp start, in M               [15]\n"
      "  --armax <v>      radial ramp end, in M                 [1000]\n"
      "  --thmin <v>      polar ramp start, radians             [pi/6]\n"
      "  --thmax <v>      polar ramp end, radians               [5pi/6]\n\n"
      "Integration:\n"
      "  --grid <s>       axisym | cartesian                    [axisym]\n"
      "  --L <v>          outer radius; default covers the disk\n"
      "  --target <v>     target p_mag / p_tot                  [0.01]\n"
      "  axisym:\n"
      "  --nr <n>         radial quadrature points             [3000]\n"
      "  --nth <n>        polar quadrature points              [1500]\n"
      "  --fdeps <v>      relative step of the dA_phi stencil   [1e-5]\n"
      "  cartesian (cross-check only):\n"
      "  --N <n>          cells per dimension                   [192]\n"
      "  --arad <v>       fraction of the radiation constant, 0..1:\n"
      "                   0 = pure ideal gas, 1 = full LTE T_g=T_r [1]\n"
      "  --rho0 <v>       density scale in g/cm^3; rho*rho0 is the\n"
      "                   physical density, and a ~ 1/rho0  [2.14027e-05]\n"
      "  --mol-weight <v> mean molecular weight                  [0.5]\n"
      "  --pfloor <v>     drop cells with P < v * press_max      [0]\n"
      "  --rexcise <v>    inner cutoff radius; default is the\n"
      "                   isotropic throat sqrt(M^2-a^2)/2, else 0\n"
      "  --verbose        report the torus and field setup\n\n"
      "Snapshot (optional; nothing is written unless --output-file is given):\n"
      "  --output-file <s>  HDF5 file with the y = 0 meridional slice\n"
      "  --out-nx <n>       columns of the snapshot                [512]\n"
      "  --out-nz <n>       rows of the snapshot                   [512]\n"
      "  --out-L <v>        half extent of the snapshot; = --L by default\n"
      "  --help           this message\n");
}

bool arg_matches(const char *arg, const char *name) {
  return std::strcmp(arg, name) == 0;
}

CCTK_REAL need_real(int argc, char **argv, int &i, const char *name) {
  if (i + 1 >= argc) {
    std::fprintf(stderr, "ERROR: %s needs a value\n", name);
    std::exit(EXIT_FAILURE);
  }
  return std::atof(argv[++i]);
}

int need_int(int argc, char **argv, int &i, const char *name) {
  if (i + 1 >= argc) {
    std::fprintf(stderr, "ERROR: %s needs a value\n", name);
    std::exit(EXIT_FAILURE);
  }
  return std::atoi(argv[++i]);
}

std::string need_str(int argc, char **argv, int &i, const char *name) {
  if (i + 1 >= argc) {
    std::fprintf(stderr, "ERROR: %s needs a value\n", name);
    std::exit(EXIT_FAILURE);
  }
  return std::string(argv[++i]);
}

options parse_args(int argc, char **argv) {
  options o;
  for (int i = 1; i < argc; ++i) {
    const char *a = argv[i];
    if (arg_matches(a, "--help") || arg_matches(a, "-h")) {
      usage();
      std::exit(EXIT_SUCCESS);
    } else if (arg_matches(a, "--M")) {
      o.M = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--spin")) {
      o.spin = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--coords")) {
      o.coords = need_str(argc, argv, i, a);
    } else if (arg_matches(a, "--type")) {
      o.type = need_str(argc, argv, i, a);
    } else if (arg_matches(a, "--rho0")) {
      o.rho0 = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--gamma")) {
      o.gam = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--rin")) {
      o.rin = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--rpmax")) {
      o.rpmax = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--qauto")) {
      o.qauto = true;
    } else if (arg_matches(a, "--qexp")) {
      o.qexp = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--Ab")) {
      o.Ab = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--kappa")) {
      o.kappa = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--pcut")) {
      o.pcut = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--sqrtg")) {
      o.sqrtg = true;
    } else if (arg_matches(a, "--Nr")) {
      o.n_r = need_int(argc, argv, i, a);
    } else if (arg_matches(a, "--Ntheta")) {
      o.n_th = need_int(argc, argv, i, a);
    } else if (arg_matches(a, "--armin")) {
      o.armin = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--armax")) {
      o.armax = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--thmin")) {
      o.thmin = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--thmax")) {
      o.thmax = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--grid")) {
      o.grid = need_str(argc, argv, i, a);
    } else if (arg_matches(a, "--nr")) {
      o.nr = need_int(argc, argv, i, a);
    } else if (arg_matches(a, "--nth")) {
      o.nth = need_int(argc, argv, i, a);
    } else if (arg_matches(a, "--fdeps")) {
      o.fdeps = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--L")) {
      o.L = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--N")) {
      o.N = need_int(argc, argv, i, a);
    } else if (arg_matches(a, "--target")) {
      o.target = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--arad")) {
      o.arad = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--mol-weight")) {
      o.mol_weight = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--pfloor")) {
      o.pfloor = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--rexcise")) {
      o.rexcise = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--output-file")) {
      o.output_file = need_str(argc, argv, i, a);
    } else if (arg_matches(a, "--out-nx")) {
      o.out_nx = need_int(argc, argv, i, a);
    } else if (arg_matches(a, "--out-nz")) {
      o.out_nz = need_int(argc, argv, i, a);
    } else if (arg_matches(a, "--out-L")) {
      o.out_L = need_real(argc, argv, i, a);
    } else if (arg_matches(a, "--verbose") || arg_matches(a, "-v")) {
      o.verbose = true;
    } else {
      std::fprintf(stderr, "ERROR: unknown option \"%s\"; try --help\n", a);
      std::exit(EXIT_FAILURE);
    }
  }
  return o;
}

coord_t parse_coords(const std::string &s) {
  if (s == "bl" || s == "Boyer-Lindquist") {
    return coord_t::boyer_lindquist;
  }
  if (s == "ks" || s == "Kerr-Schild") {
    return coord_t::kerr_schild;
  }
  if (s == "iso" || s == "Isotropic") {
    return coord_t::isotropic;
  }
  std::fprintf(stderr, "ERROR: unknown coordinate system \"%s\"\n", s.c_str());
  std::exit(EXIT_FAILURE);
}

/*********************************************************************************
  torus_router():
   -- outermost equatorial radius at which the torus still has matter, used to
      size the integration box automatically.
*********************************************************************************/
CCTK_REAL torus_router(const torus_params &tp, const bh_params &bh) {
  /* the shared implementation, so the tool and the thorn size the disk the
     same way */
  const CCTK_REAL r_out = torus_outer_radius(tp, bh);

  return r_out;
}

/*********************************************************************************
  aphi_scan():
   -- field topology diagnostics, from a scan of A_phi over the meridional
      plane. Poloidal field lines are contours of A_phi, so every extremum of
      A_phi is the centre of one closed loop (an O-point).

      Reported are the location of the strongest O-point, the number of
      polarity reversals along the ray through it, and the peak of A_phi on the
      equator. The last one is the net-vertical-flux indicator: the poloidal
      flux through a spherical cap is 2 pi A_phi, so A_phi(r, pi/2) = 0 means
      no net vertical flux through any shell of constant radius.

      For a single loop built on the pressure alone the O-point must come out
      at the pressure maximum, which is the check against Zhang et al. (2025),
      Fig. 1 (left).
*********************************************************************************/
void aphi_scan(const torus_params &tp, const bh_params &bh,
               const avec_params &ap, const CCTK_REAL r_out) {
  const int n_r = 2000;
  const int n_th = 400;
  const CCTK_REAL dr = (r_out - tp.rin) / n_r;

  torus_state s;
  CCTK_REAL x[NDIM] = {0.0, 0.0, 0.0, 0.0};

  /* aphi_at(): A_phi at one point of the meridional plane, zero outside the
     disk. */
  const auto aphi_at = [&](const CCTK_REAL r, const CCTK_REAL th) {
    x[RR] = r;
    x[TH] = th;
    rho_func_g(x, tp, bh, s);
    if (s.rho <= 0.0) {
      return CCTK_REAL(0.0);
    }
    return torus_aphi(x, s.press, ap);
  };

  CCTK_REAL aphi_max = 0.0, r_at_max = 0.0, th_at_max = 0.5 * M_PI;
  CCTK_REAL aphi_eq_max = 0.0;

  for (int i = 1; i <= n_r; ++i) {
    const CCTK_REAL r = tp.rin + i * dr;

    const CCTK_REAL aphi_eq = aphi_at(r, 0.5 * M_PI);
    if (fabs(aphi_eq) > fabs(aphi_eq_max)) {
      aphi_eq_max = aphi_eq;
    }

    for (int j = 1; j < n_th; ++j) {
      const CCTK_REAL th = M_PI * j / n_th;
      const CCTK_REAL aphi = aphi_at(r, th);
      if (fabs(aphi) > fabs(aphi_max)) {
        aphi_max = aphi;
        r_at_max = r;
        th_at_max = th;
      }
    }
  }

  /* polarity reversals along the ray through the strongest O-point */
  int sign_changes = 0;
  CCTK_REAL aphi_prev = 0.0;
  for (int i = 1; i <= n_r; ++i) {
    const CCTK_REAL aphi = aphi_at(tp.rin + i * dr, th_at_max);
    if (aphi == 0.0) {
      continue;
    }
    if ((aphi_prev != 0.0) && (aphi * aphi_prev < 0.0)) {
      ++sign_changes;
    }
    aphi_prev = aphi;
  }

  if (aphi_max == 0.0) {
    std::printf("  A_phi                      : identically zero inside the "
                "disk; check --pcut and the ramp limits\n");
    return;
  }

  std::printf("  strongest O-point          : A_phi = %.6e at r = %.4f M, "
              "%.2f deg off the equator\n",
              aphi_max, r_at_max / bh.M, 90.0 - th_at_max * 180.0 / M_PI);
  std::printf("  polarity flips along it    : %d  (loops in radius: %d)\n",
              sign_changes, sign_changes + 1);
  std::printf("  peak equatorial A_phi      : %.6e  -> %s\n", aphi_eq_max,
              (fabs(aphi_eq_max) < 1.0e-12 * fabs(aphi_max))
                  ? "no net vertical flux at the midplane"
                  : "net vertical flux at the midplane");
}


/*********************************************************************************
  integrate_axisym():
   -- the volume integrals as a two-dimensional quadrature. This is the default,
      because every factor of the integrand is axisymmetric: the Kerr
      spacetime, the torus, and A_phi.

      Writing the grid Cartesian coordinates in polar form, x = R sin(T) cos(p)
      and so on, the proper volume element is

          sqrt(gamma) d^3x = sqrt(gamma_cart) R^2 sin(T) dR dT dp

      and the p integral is exactly 2 pi. What remains is a midpoint rule over
      the meridional plane, evaluated at p = 0.

      Poloidal field lines are contours of A_phi, so with w the cylindrical
      radius the field comes from the flux function alone:

          B^x = -(1/(w sqrt(gamma))) dA_phi/dz
          B^y = 0
          B^z = +(1/(w sqrt(gamma))) dA_phi/dw

      which is the Cartesian curl of A_x = -y A_phi/w^2, A_y = x A_phi/w^2
      specialised to y = 0. The two derivatives are centred differences with a
      relative step --fdeps.

      Being a continuum quadrature, this converges to the exact answer instead
      of to the answer of one particular grid; --grid cartesian is available as
      a cross-check against the discretization AsterX actually applies.
*********************************************************************************/
results integrate_axisym(const options &o, const bh_params &bh,
                         const coord_t coords, const torus_params &tp,
                         const avec_params &ap, const CCTK_REAL Rmax,
                         const CCTK_REAL p_excl, const CCTK_REAL r_excise) {
  const int nr = o.nr;
  const int nth = o.nth;
  const CCTK_REAL dR = Rmax / nr;
  const CCTK_REAL dth = M_PI / nth;

  CCTK_REAL i_mag = 0.0, i_mag_all = 0.0, i_tot = 0.0, i_gas = 0.0;
  CCTK_REAL i_rho = 0.0, i_binv_rho = 0.0;
  CCTK_REAL p_mag_max = 0.0, p_tot_max = 0.0, p_mag_edge = 0.0;
  long n_pts = 0;

#pragma omp parallel for collapse(2) schedule(static)                          \
    reduction(+ : i_mag, i_mag_all, i_tot, i_gas, i_rho, i_binv_rho, n_pts)    \
    reduction(max : p_mag_max, p_tot_max, p_mag_edge)
  for (int ir = 0; ir < nr; ++ir) {
    for (int ith = 0; ith < nth; ++ith) {

      const CCTK_REAL Rc = (ir + 0.5) * dR;
      const CCTK_REAL th = (ith + 0.5) * dth;
      const CCTK_REAL sth = sin(th);
      const CCTK_REAL w = Rc * sth;  /* cylindrical radius */
      const CCTK_REAL zz = Rc * cos(th);

      if (!(w > 0.0) || (Rc <= r_excise)) {
        continue;
      }

      /* A_phi at one point of the meridional plane */
      const auto aphi_wz = [&](const CCTK_REAL ww, const CCTK_REAL z2) {
        const CCTK_REAL pos[NDIM] = {0.0, bh.x_cen + ww, bh.y_cen,
                                     bh.z_cen + z2};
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
      const CCTK_REAL del = o.fdeps * fmax(Rc, 1.0);
      const CCTK_REAL wlo = fmax(w - del, 1.0e-12);
      const CCTK_REAL dA_dw =
          (aphi_wz(w + del, zz) - aphi_wz(wlo, zz)) / (w + del - wlo);
      const CCTK_REAL dA_dz =
          (aphi_wz(w, zz + del) - aphi_wz(w, zz - del)) / (2.0 * del);

      /* geometry and fluid state at the quadrature point */
      const CCTK_REAL pos[NDIM] = {0.0, bh.x_cen + w, bh.y_cen, bh.z_cen + zz};
      CCTK_REAL x_spher[NDIM];
      of_geom geom;
      disk_geom_at(coords, pos, bh, x_spher, geom);

      const CCTK_REAL sqrt_g = geom.g;
      if (!(sqrt_g > 0.0)) {
        continue;
      }

      const CCTK_REAL Bvec[3] = {-dA_dz / (w * sqrt_g), 0.0,
                                 dA_dw / (w * sqrt_g)};

      of_geom geom_bl;
      bl_geom_func(x_spher, geom_bl, bh);
      torus_state s;
      rho_func(x_spher, geom_bl, tp, s);

      CCTK_REAL vel[3] = {0.0, 0.0, 0.0};
      CCTK_REAL W = 1.0;
      if (s.rho > 0.0) {
        const CCTK_REAL ucon_bl[NDIM] = {s.utcon, 0.0, 0.0, s.upcon};
        CCTK_REAL ucon[NDIM];
        calc_vel_torus(coords, pos, x_spher, ucon_bl, ucon, bh);
        const CCTK_REAL oalp = 1.0 / geom.alpha;
        vel[0] = (ucon[XX] / ucon[TT] + geom.beta[0]) * oalp;
        vel[1] = (ucon[YY] / ucon[TT] + geom.beta[1]) * oalp;
        vel[2] = (ucon[ZZ] / ucon[TT] + geom.beta[2]) * oalp;
        W = geom.alpha * ucon[TT];
      }

      CCTK_REAL B2 = 0.0;
      CCTK_REAL Bdotv = 0.0;
      for (int m = 0; m < 3; ++m) {
        for (int n = 0; n < 3; ++n) {
          const CCTK_REAL gmn = geom.gcov[m + 1][n + 1];
          B2 += gmn * Bvec[m] * Bvec[n];
          Bdotv += gmn * Bvec[m] * vel[n];
        }
      }
      const CCTK_REAL p_mag = 0.5 * (B2 / (W * W) + Bdotv * Bdotv);

      /* sqrt(gamma_cart) R^2 sin(theta) dR dtheta dphi, phi giving 2 pi */
      const CCTK_REAL dV = sqrt_g * Rc * Rc * sth * dR * dth * 2.0 * M_PI;

      i_mag_all += p_mag * dV;
      if (ir == nr - 1) {
        p_mag_edge = fmax(p_mag_edge, p_mag);
      }

      if (s.rho <= 0.0) {
        continue;
      }
      const CCTK_REAL p_tot = s.press;
      if (p_tot <= p_excl) {
        continue;
      }
      const CCTK_REAL p_gas = s.rho * s.temp;

      i_mag += p_mag * dV;
      i_tot += p_tot * dV;
      i_gas += p_gas * dV;
      i_rho += s.rho * dV;
      i_binv_rho += (p_mag / p_tot) * s.rho * dV;
      p_mag_max = fmax(p_mag_max, p_mag);
      p_tot_max = fmax(p_tot_max, p_tot);
      n_pts += 1;
    }
  }

  results R;
  R.i_mag = i_mag;
  R.i_mag_all = i_mag_all;
  R.i_tot = i_tot;
  R.i_gas = i_gas;
  R.i_rho = i_rho;
  R.i_binv_rho = i_binv_rho;
  R.p_mag_max = p_mag_max;
  R.p_tot_max = p_tot_max;
  R.p_mag_edge = p_mag_edge;
  R.n_pts = n_pts;
  return R;
}

/*********************************************************************************
  integrate_cartesian():
   -- the same integrals on a uniform three-dimensional Cartesian grid, with
      Avec sampled on the staggered edges and run through the discrete curl
      AsterX applies at mag_correction_order = 2. Far more expensive than the
      axisymmetric quadrature and only second-order accurate, but it is the
      honest cross-check: it answers "what does the grid actually see?".
*********************************************************************************/
results integrate_cartesian(const options &o, const bh_params &bh,
                            const coord_t coords, const torus_params &tp,
                            const avec_params &ap, const CCTK_REAL L,
                            const CCTK_REAL p_excl, const CCTK_REAL r_excise) {
  const int N = o.N;
  const CCTK_REAL h = 2.0 * L / N;

  /* Volume integrals. Plain scalars rather than a struct, so that they can be
     named directly in the OpenMP reduction clauses. */
  CCTK_REAL i_mag = 0.0;      /* \int p_mag sqrt(g) dV, inside the disk */
  CCTK_REAL i_mag_all = 0.0;  /* the same, over every cell */
  CCTK_REAL i_tot = 0.0;      /* \int p_tot sqrt(g) dV */
  CCTK_REAL i_gas = 0.0;      /* \int p_gas sqrt(g) dV */
  CCTK_REAL i_rho = 0.0;      /* \int rho sqrt(g) dV */
  CCTK_REAL i_binv_rho = 0.0; /* \int (p_mag/p_tot) rho sqrt(g) dV */
  CCTK_REAL p_mag_max = 0.0;
  CCTK_REAL p_tot_max = 0.0;
  CCTK_REAL p_mag_bnd = 0.0; /* largest p_mag on the box boundary */
  long n_disk = 0;

  /* Vertex and centre coordinates of the uniform grid:
       vertex i  ->  -L + i h            (i = 0 .. N)
       centre i  ->  -L + (i + 1/2) h    (i = 0 .. N-1)
     matching the AsterX centerings Avec_x {cvv}, Avec_y {vcv}, Avec_z {vvc}. */
  const auto xv = [=](const int i) { return -L + i * h; };
  const auto xc = [=](const int i) { return -L + (i + 0.5) * h; };

#pragma omp parallel for collapse(2) schedule(dynamic, 1)                      \
    reduction(+ : i_mag, i_mag_all, i_tot, i_gas, i_rho, i_binv_rho, n_disk)   \
    reduction(max : p_mag_max, p_tot_max, p_mag_bnd)
  for (int k = 0; k < N; ++k) {
    for (int j = 0; j < N; ++j) {
      for (int i = 0; i < N; ++i) {

        /* Skip the unphysical branch of the radial coordinate (see the
           r_excise comment in main): the torus has a mirror image there. */
        {
          const CCTK_REAL ddx = xc(i) - bh.x_cen;
          const CCTK_REAL ddy = xc(j) - bh.y_cen;
          const CCTK_REAL ddz = xc(k) - bh.z_cen;
          if (ddx * ddx + ddy * ddy + ddz * ddz <= r_excise * r_excise) {
            continue;
          }
        }

        /* ---- the twelve edge values of Avec surrounding this cell -------- */
        CCTK_REAL ax[2][2], ay[2][2], az[2][2];
        CCTK_REAL A[3];

        for (int b = 0; b < 2; ++b) {
          for (int c = 0; c < 2; ++c) {
            const CCTK_REAL pos[NDIM] = {0.0, xc(i), xv(j + b), xv(k + c)};
            torus_avec_cart(coords, pos, bh, tp, ap, A);
            ax[b][c] = A[0];
          }
        }
        for (int a = 0; a < 2; ++a) {
          for (int c = 0; c < 2; ++c) {
            const CCTK_REAL pos[NDIM] = {0.0, xv(i + a), xc(j), xv(k + c)};
            torus_avec_cart(coords, pos, bh, tp, ap, A);
            ay[a][c] = A[1];
          }
        }
        for (int a = 0; a < 2; ++a) {
          for (int b = 0; b < 2; ++b) {
            const CCTK_REAL pos[NDIM] = {0.0, xv(i + a), xv(j + b), xc(k)};
            torus_avec_cart(coords, pos, bh, tp, ap, A);
            az[a][b] = A[2]; /* identically zero, kept for symmetry */
          }
        }

        /* ---- curl of A on the faces, then averaged to the centre --------- */
        /* dBx_stag = d_y A_z - d_z A_y, at (i,j,k) and (i+1,j,k) */
        const CCTK_REAL dBx =
            0.5 * (((az[0][1] - az[0][0]) - (ay[0][1] - ay[0][0])) +
                   ((az[1][1] - az[1][0]) - (ay[1][1] - ay[1][0]))) /
            h;
        /* dBy_stag = d_z A_x - d_x A_z, at (i,j,k) and (i,j+1,k) */
        const CCTK_REAL dBy =
            0.5 * (((ax[0][1] - ax[0][0]) - (az[1][0] - az[0][0])) +
                   ((ax[1][1] - ax[1][0]) - (az[1][1] - az[0][1]))) /
            h;
        /* dBz_stag = d_x A_y - d_y A_x, at (i,j,k) and (i,j,k+1) */
        const CCTK_REAL dBz =
            0.5 * (((ay[1][0] - ay[0][0]) - (ax[1][0] - ax[0][0])) +
                   ((ay[1][1] - ay[0][1]) - (ax[1][1] - ax[0][1]))) /
            h;

        /* ---- geometry and fluid state at the cell centre ----------------- */
        const CCTK_REAL pos[NDIM] = {0.0, xc(i), xc(j), xc(k)};

        CCTK_REAL x_spher[NDIM];
        of_geom geom;
        disk_geom_at(coords, pos, bh, x_spher, geom);

        const CCTK_REAL sqrt_g = geom.g;
        if (!(sqrt_g > 0.0)) {
          continue;
        }

        const CCTK_REAL Bvec[3] = {dBx / sqrt_g, dBy / sqrt_g, dBz / sqrt_g};

        of_geom geom_bl;
        bl_geom_func(x_spher, geom_bl, bh);
        torus_state s;
        rho_func(x_spher, geom_bl, tp, s);

        /* Valencia velocity and Lorentz factor of the orbiting torus. Outside
           the disk the fluid is at rest, which is also what HydroDiskIDX_Torus
           sets there. */
        CCTK_REAL vel[3] = {0.0, 0.0, 0.0};
        CCTK_REAL W = 1.0;

        if (s.rho > 0.0) {
          const CCTK_REAL ucon_bl[NDIM] = {s.utcon, 0.0, 0.0, s.upcon};
          CCTK_REAL ucon[NDIM];
          calc_vel_torus(coords, pos, x_spher, ucon_bl, ucon, bh);
          const CCTK_REAL oalp = 1.0 / geom.alpha;
          vel[0] = (ucon[XX] / ucon[TT] + geom.beta[0]) * oalp;
          vel[1] = (ucon[YY] / ucon[TT] + geom.beta[1]) * oalp;
          vel[2] = (ucon[ZZ] / ucon[TT] + geom.beta[2]) * oalp;
          W = geom.alpha * ucon[TT];
        }

        /* b^2 = ( gamma_ij B^i B^j + (alpha b^0)^2 ) / W^2,
           alpha b^0 = W B^i v_i, exactly as in AsterX/src/fluxes.cxx */
        CCTK_REAL B2 = 0.0;
        CCTK_REAL Bdotv = 0.0;
        for (int m = 0; m < 3; ++m) {
          for (int n = 0; n < 3; ++n) {
            const CCTK_REAL gmn = geom.gcov[m + 1][n + 1];
            B2 += gmn * Bvec[m] * Bvec[n];
            Bdotv += gmn * Bvec[m] * vel[n];
          }
        }
        const CCTK_REAL bsq = B2 / (W * W) + Bdotv * Bdotv;
        const CCTK_REAL p_mag = 0.5 * bsq;

        const CCTK_REAL dV = sqrt_g * h * h * h;

        i_mag_all += p_mag * dV;

        const bool on_boundary = (i == 0) || (j == 0) || (k == 0) ||
                                 (i == N - 1) || (j == N - 1) || (k == N - 1);
        if (on_boundary) {
          p_mag_bnd = fmax(p_mag_bnd, p_mag);
        }

        /* ---- the disk itself -------------------------------------------- */
        if (s.rho <= 0.0) {
          continue;
        }
        const CCTK_REAL p_tot = s.press;
        if (p_tot <= p_excl) {
          continue;
        }
        const CCTK_REAL p_gas = s.rho * s.temp;

        i_mag += p_mag * dV;
        i_tot += p_tot * dV;
        i_gas += p_gas * dV;
        i_rho += s.rho * dV;
        i_binv_rho += (p_mag / p_tot) * s.rho * dV;
        p_mag_max = fmax(p_mag_max, p_mag);
        p_tot_max = fmax(p_tot_max, p_tot);
        n_disk += 1;
      }
    }
  }

  results R;
  R.i_mag = i_mag;
  R.i_mag_all = i_mag_all;
  R.i_tot = i_tot;
  R.i_gas = i_gas;
  R.i_rho = i_rho;
  R.i_binv_rho = i_binv_rho;
  R.p_mag_max = p_mag_max;
  R.p_tot_max = p_tot_max;
  R.p_mag_edge = p_mag_bnd;
  R.n_pts = n_disk;
  return R;
}


/*********************************************************************************
  write_snapshot():
   -- optional HDF5 dump of the y = 0 meridional plane, on a uniform Cartesian
      (x, z) mesh. Nothing is written unless --output-file was given.

      The mesh is deliberately not the (R,theta) quadrature mesh: matplotlib's
      streamplot needs an evenly spaced rectangular grid, and pcolormesh is
      happiest with one too.

      Naming: the two coordinates are called x and z, not x and y. The slice is
      the plane y = 0, so the second axis really is the Cartesian z, and the
      file also carries Bx, By, Bz -- calling the vertical axis "y" would
      contradict them.

      For x < 0 the point sits at azimuth phi = pi. A_phi depends only on the
      cylindrical radius w = |x|, so the field there is the mirror of the field
      at +|x| with the cylindrical-radial component reversed:
      Bx = sign(x) * B^w, By = 0, Bz unchanged.

      Everything is written in the coordinate system --coords selects, i.e. in
      exactly the variables HydroDiskIDX_Torus and HydroDiskIDX_Set_Spacetime
      hand to HydroBaseX and ADMBaseX. The torus itself is always solved in
      Boyer-Lindquist; what --coords changes is
        * which BL position a grid point (x, 0, z) maps to -- written out as
          r_bl, so the isotropic offset r_BL - r_iso ~ M is visible directly;
        * the lapse, shift and sqrt(gamma) of the grid chart;
        * the basis the orbital 4-velocity is pushed into before it becomes the
          Valencia v^i = (u^i/u^t + beta^i)/alpha.
      rho, press and T are scalars and are the same numbers in all three.

      The scalars are axisymmetric, so sampling them at |x| would do; the
      vectors are not (beta^y and v^y both flip sign with x), so the whole
      point is evaluated at the signed x. Only the A_phi stencil still uses
      w = |x|, as above.
*********************************************************************************/
void write_snapshot(const options &o, const bh_params &bh,
                    const coord_t coords, const torus_params &tp,
                    const avec_params &ap, const CCTK_REAL L_default,
                    const CCTK_REAL r_excise) {
  if (o.output_file.empty()) {
    return;
  }

#ifndef HAVE_HDF5
  std::fprintf(stderr,
               "\nERROR: --output-file needs an HDF5-enabled build.\n"
               "       Rebuild with:  make clean && make HDF5=1\n");
  std::exit(EXIT_FAILURE);
#else
  const int nx = o.out_nx;
  const int nz = o.out_nz;
  const CCTK_REAL L = (o.out_L > 0.0) ? o.out_L : L_default;

  if ((nx < 2) || (nz < 2)) {
    std::fprintf(stderr, "\nERROR: --out-nx and --out-nz must be at least 2\n");
    std::exit(EXIT_FAILURE);
  }

  std::vector<double> xs(nx), zs(nz);
  const double dx = 2.0 * L / nx;
  const double dz = 2.0 * L / nz;
  for (int i = 0; i < nx; ++i) {
    xs[i] = -L + (i + 0.5) * dx;
  }
  for (int k = 0; k < nz; ++k) {
    zs[k] = -L + (k + 0.5) * dz;
  }

  /* row-major, shape (nz, nx): the layout pcolormesh(x, z, f) expects */
  const size_t n2 = size_t(nz) * size_t(nx);
  std::vector<double> f_h(n2, 1.0), f_rho(n2, 0.0), f_T(n2, 0.0);
  std::vector<double> f_bx(n2, 0.0), f_by(n2, 0.0), f_bz(n2, 0.0);
  std::vector<double> f_aphi(n2, 0.0);
  /* written in the --coords chart: the primitives the thorn sets, the ADM
     quantities it builds them with, and the BL radius each point maps to */
  std::vector<double> f_press(n2, 0.0);
  std::vector<double> f_vx(n2, 0.0), f_vy(n2, 0.0), f_vz(n2, 0.0);
  std::vector<double> f_alp(n2, 0.0), f_bex(n2, 0.0), f_bey(n2, 0.0);
  std::vector<double> f_bez(n2, 0.0), f_sqg(n2, 0.0), f_rbl(n2, 0.0);

  /* A_phi at one meridional point, as a function of the cylindrical radius */
  const auto aphi_wz = [&](const CCTK_REAL ww, const CCTK_REAL z2) {
    const CCTK_REAL pos[NDIM] = {0.0, bh.x_cen + ww, bh.y_cen, bh.z_cen + z2};
    CCTK_REAL xsp[NDIM];
    disk_spher_pos(coords, pos, bh, xsp);
    of_geom gbl;
    bl_geom_func(xsp, gbl, bh);
    torus_state st;
    rho_func(xsp, gbl, tp, st);
    if (st.rho <= 0.0) {
      return CCTK_REAL(0.0);
    }
    return torus_aphi(xsp, st.press, ap);
  };

#pragma omp parallel for collapse(2) schedule(static)
  for (int k = 0; k < nz; ++k) {
    for (int i = 0; i < nx; ++i) {

      const double xx = xs[i];
      const double zz = zs[k];
      const double w = fabs(xx);
      const size_t idx = size_t(k) * size_t(nx) + size_t(i);

      const double rr = sqrt(xx * xx + zz * zz);
      if ((w <= 0.0) || (rr <= r_excise)) {
        continue;
      }

      /* signed x: beta^y and v^y flip sign across the axis */
      const CCTK_REAL pos[NDIM] = {0.0, bh.x_cen + xx, bh.y_cen, bh.z_cen + zz};
      CCTK_REAL x_spher[NDIM];
      of_geom geom;
      disk_geom_at(coords, pos, bh, x_spher, geom);
      const CCTK_REAL sqrt_g = geom.g;
      if (!(sqrt_g > 0.0)) {
        continue;
      }

      f_alp[idx] = geom.alpha;
      f_bex[idx] = geom.beta[0];
      f_bey[idx] = geom.beta[1];
      f_bez[idx] = geom.beta[2];
      f_sqg[idx] = sqrt_g;
      f_rbl[idx] = x_spher[RR];

      of_geom geom_bl;
      bl_geom_func(x_spher, geom_bl, bh);
      torus_state s;
      rho_func(x_spher, geom_bl, tp, s);

      if (s.rho > 0.0) {
        f_rho[idx] = s.rho;
        f_T[idx] = s.temp;
        f_press[idx] = s.press;
        f_h[idx] = 1.0 + s.uu / s.rho + s.press / s.rho;

        /* the orbital 4-velocity, pushed into the grid basis and turned into
           the Valencia 3-velocity exactly as HydroDiskIDX_Torus does */
        const CCTK_REAL ucon_bl[NDIM] = {s.utcon, 0.0, 0.0, s.upcon};
        CCTK_REAL ucon[NDIM];
        calc_vel_torus(coords, pos, x_spher, ucon_bl, ucon, bh);
        const CCTK_REAL oalp = 1.0 / geom.alpha;
        f_vx[idx] = (ucon[XX] / ucon[TT] + geom.beta[0]) * oalp;
        f_vy[idx] = (ucon[YY] / ucon[TT] + geom.beta[1]) * oalp;
        f_vz[idx] = (ucon[ZZ] / ucon[TT] + geom.beta[2]) * oalp;
      }

      /* the flux function and the poloidal field it generates */
      const CCTK_REAL del = o.fdeps * fmax(rr, 1.0);
      const CCTK_REAL wlo = fmax(w - del, 1.0e-12);
      const CCTK_REAL dA_dw =
          (aphi_wz(w + del, zz) - aphi_wz(wlo, zz)) / (w + del - wlo);
      const CCTK_REAL dA_dz =
          (aphi_wz(w, zz + del) - aphi_wz(w, zz - del)) / (2.0 * del);

      const double bw = -dA_dz / (w * sqrt_g); /* cylindrical radial */
      const double bz = dA_dw / (w * sqrt_g);

      f_aphi[idx] = aphi_wz(w, zz);
      f_bx[idx] = ((xx < 0.0) ? -1.0 : 1.0) * bw;
      f_by[idx] = 0.0;
      f_bz[idx] = bz;
    }
  }

  /* ---- write ------------------------------------------------------------ */
  const hid_t file = H5Fcreate(o.output_file.c_str(), H5F_ACC_TRUNC,
                               H5P_DEFAULT, H5P_DEFAULT);
  if (file < 0) {
    std::fprintf(stderr, "\nERROR: cannot create \"%s\"\n",
                 o.output_file.c_str());
    std::exit(EXIT_FAILURE);
  }

  const auto put1d = [&](const char *name, const std::vector<double> &v) {
    hsize_t dims[1] = {hsize_t(v.size())};
    const hid_t sp = H5Screate_simple(1, dims, NULL);
    const hid_t ds = H5Dcreate2(file, name, H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT,
                                H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, v.data());
    H5Dclose(ds);
    H5Sclose(sp);
  };
  const auto put2d = [&](const char *name, const std::vector<double> &v) {
    hsize_t dims[2] = {hsize_t(nz), hsize_t(nx)};
    const hid_t sp = H5Screate_simple(2, dims, NULL);
    const hid_t ds = H5Dcreate2(file, name, H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT,
                                H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, v.data());
    H5Dclose(ds);
    H5Sclose(sp);
  };
  const auto put_attr = [&](const char *name, const double val) {
    const hid_t sp = H5Screate(H5S_SCALAR);
    const hid_t at = H5Acreate2(file, name, H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT,
                                H5P_DEFAULT);
    H5Awrite(at, H5T_NATIVE_DOUBLE, &val);
    H5Aclose(at);
    H5Sclose(sp);
  };
  const auto put_str = [&](const char *name, const std::string &val) {
    const hid_t ty = H5Tcopy(H5T_C_S1);
    H5Tset_size(ty, val.size() + 1);
    const hid_t sp = H5Screate(H5S_SCALAR);
    const hid_t at = H5Acreate2(file, name, ty, sp, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(at, ty, val.c_str());
    H5Aclose(at);
    H5Sclose(sp);
    H5Tclose(ty);
  };

  put1d("x", xs);
  put1d("z", zs);
  put2d("h", f_h);
  put2d("rho", f_rho);
  put2d("T", f_T);
  put2d("press", f_press);
  put2d("Bx", f_bx);
  put2d("By", f_by);
  put2d("Bz", f_bz);
  put2d("Aphi", f_aphi);
  /* in the --coords chart */
  put2d("velx", f_vx);
  put2d("vely", f_vy);
  put2d("velz", f_vz);
  put2d("alp", f_alp);
  put2d("betax", f_bex);
  put2d("betay", f_bey);
  put2d("betaz", f_bez);
  put2d("sqrt_gamma", f_sqg);
  put2d("r_bl", f_rbl);

  put_str("slice", "meridional plane y = 0; axes are Cartesian x and z");
  put_str("layout", "2D datasets are (nz, nx), matching pcolormesh(x, z, f)");
  put_str("coordinates", o.coords);
  put_str("torus_type", o.type);
  put_attr("M", o.M);
  put_attr("spin", o.spin);
  put_attr("gamma", o.gam);
  put_attr("arad", o.arad);
  put_attr("rho0", tp.rho0);
  put_attr("mol_weight", o.mol_weight);
  put_attr("a_code", radiation_constant_code(o.rho0, o.mol_weight));
  put_attr("s0", tp.s0);
  put_attr("rin", tp.rin);
  put_attr("rpmax", tp.rpmax);
  put_attr("Ab", ap.Ab);
  put_attr("kappa", ap.kappa);
  put_attr("pcut", ap.pcut);
  put_attr("r_excise", r_excise);

  H5Fclose(file);

  std::printf("\nwrote %s  (%d x %d over |x|,|z| <= %.4f M)\n",
              o.output_file.c_str(), nx, nz, L / bh.M);
#endif
}

} // namespace

int main(int argc, char **argv) {
  const options o = parse_args(argc, argv);

  const bh_params bh = make_bh_params(o.M, o.spin, 0.0, 0.0, 0.0);

  /* the physical radiation constant in code units; --arad is a fraction of it */
  const CCTK_REAL a_code = radiation_constant_code(o.rho0, o.mol_weight);
  const coord_t coords = parse_coords(o.coords);
  const bool keplerian = (o.type == "keplerian" || o.type == "Keplerian");

  const torus_params tp =
      setup_torus(bh, keplerian, o.gam, o.rin, o.rpmax, o.qexp, o.qauto,
                  o.arad, o.rho0, o.mol_weight, o.verbose);

  /* the tool always scans with the amplitude it was given and reports the Ab
     that reaches the target for each convention, so it never asks setup_avec()
     to solve for one (pmag_ratio = -1) */
  const avec_params ap =
      setup_avec(coords, tp, bh, o.Ab, o.kappa, o.pcut, o.sqrtg, o.n_r, o.n_th,
                 o.armin, o.armax, o.thmin, o.thmax, -1.0, o.verbose);

  const CCTK_REAL press_max = torus_press_max(tp, bh);
  const CCTK_REAL r_out = torus_router(tp, bh);
  const CCTK_REAL L = (o.L > 0.0) ? o.L : (1.05 * r_out);
  const CCTK_REAL p_excl = o.pfloor * press_max;

  /* Inner cutoff. In quasi-isotropic coordinates the map r_iso -> r_BL has a
     minimum at the throat r_iso = sqrt(M^2 - a^2)/2 and climbs again below it,
     so the whole torus has a mirror image just inside the origin -- in the
     second asymptotic region -- where sqrt(gamma) ~ 1e10. Integrating it would
     add a large spurious mass and magnetic energy. A Cartesian grid usually
     steps straight over that thin shell and never notices; a fine (R,theta)
     quadrature lands many points in it. Excise it in both. */
  CCTK_REAL r_excise = o.rexcise;
  if (r_excise < 0.0) {
    r_excise = (coords == coord_t::isotropic)
                   ? 0.5 * sqrt(fmax(bh.Msq - bh.asq, 0.0))
                   : 0.0;
  }

  std::printf("\n");
  std::printf("torus\n");
  std::printf("  rin, rpmax, r_out          : %.6f %.6f %.6f M\n", tp.rin / bh.M,
              tp.rpmax / bh.M, r_out / bh.M);
  std::printf("  eta, q                     : %.6f %.6f\n", tp.eta, tp.q);
  std::printf("  press_max                  : %.6e  (rho_max = 1 by "
              "construction)\n",
              press_max);
  std::printf("  density scale              : rho0 = %.6e g/cm^3\n", tp.rho0);
  std::printf("  polytrope (total P)        : kappa = %.6e  (from "
              "rho_max = 1)\n",
              tp.adiab);
  std::printf("  rotation law               : |l| = %.6e lambda^%.6f  "
              "(q = %.6f)\n",
              tp.eta, tp.n_exp, tp.q);

  /* With rho_max = 1 and rho0 and a fixed, everything at the peak is a
     physical number. */
  {
    const CCTK_REAL x_pk[NDIM] = {0.0, tp.rpmax, 0.5 * M_PI, 0.0};
    torus_state pk;
    rho_func_g(x_pk, tp, bh, pk);
    if (pk.rho > 0.0) {
      const CCTK_REAL t4 = pk.temp * pk.temp * pk.temp * pk.temp;
      const CCTK_REAL p_rad = tp.arad * t4 / 3.0;
      const CCTK_REAL p_gas = pk.rho * pk.temp;
      const CCTK_REAL e_rad = tp.arad * t4;           /* energy density */
      const CCTK_REAL t_kelvin =
          pk.temp * temperature_unit_kelvin(o.mol_weight);
      std::printf("at the pressure maximum\n");
      std::printf("  rho                        : %.6e   = %.6e g/cm^3\n",
                  pk.rho, pk.rho * tp.rho0);
      std::printf("  T                          : %.6e   = %.6e K\n", pk.temp,
                  t_kelvin);
      std::printf("  P_gas, P_rad               : %.6e   %.6e\n", p_gas, p_rad);
      std::printf("  P_rad / P_tot              : %.6f\n", p_rad / pk.press);
      std::printf("  eps_rad = a T^4 / rho      : %.6e  (energy density "
                  "%.6e)\n",
                  e_rad / pk.rho, e_rad);
    }
  }
  std::printf("  Pcut                       : %.6e (%.3e press_max)\n", ap.pcut,
              o.pcut);
  if (o.arad > 0.0) {
    std::printf("  radiation                  : arad = %g of a_code = %.6e "
                "-> a = %.6e\n",
                o.arad, a_code, tp.arad);
  }
  aphi_scan(tp, bh, ap, r_out);
  std::printf("  inner cutoff radius        : %.6f M%s\n", r_excise / bh.M,
              (r_excise > 0.0) ? " (isotropic throat; excludes the mirror "
                                 "image of the torus)"
                               : "");

  std::printf("quadrature\n");
  if (o.grid == "axisym") {
    std::printf("  2D axisymmetric, x 2*pi    : %d x %d over R = [0, %.4f M], "
                "theta = [0, pi]\n",
                o.nr, o.nth, L / bh.M);
    std::printf("  dR, R dtheta at r = rpmax  : %.6f M, %.6f M\n",
                (L / o.nr) / bh.M, (tp.rpmax * M_PI / o.nth) / bh.M);
  } else {
    std::printf("  3D Cartesian cross-check   : %d^3 cells, h = %.6f M over "
                "[-%.4f, %.4f] M\n",
                o.N, (2.0 * L / o.N) / bh.M, L / bh.M, L / bh.M);
  }
  std::printf("\nintegrating ...\n");

  results R;
  if (o.grid == "axisym") {
    R = integrate_axisym(o, bh, coords, tp, ap, L, p_excl, r_excise);
  } else if (o.grid == "cartesian") {
    R = integrate_cartesian(o, bh, coords, tp, ap, L, p_excl, r_excise);
  } else {
    std::fprintf(stderr, "ERROR: --grid must be axisym or cartesian\n");
    return EXIT_FAILURE;
  }

  const CCTK_REAL i_mag = R.i_mag;
  const CCTK_REAL i_mag_all = R.i_mag_all;
  const CCTK_REAL i_tot = R.i_tot;
  const CCTK_REAL i_gas = R.i_gas;
  const CCTK_REAL i_rho = R.i_rho;
  const CCTK_REAL i_binv_rho = R.i_binv_rho;
  const CCTK_REAL p_mag_max = R.p_mag_max;
  const CCTK_REAL p_tot_max = R.p_tot_max;
  const CCTK_REAL p_mag_bnd = R.p_mag_edge;
  const long n_disk = R.n_pts;

  if (n_disk == 0) {
    std::fprintf(stderr, "\nERROR: no quadrature point fell inside the disk; "
                         "check the torus parameters,\n       --L, and "
                         "--nr/--nth (or --N)\n");
    return EXIT_FAILURE;
  }
  if (!(i_mag > 0.0)) {
    std::fprintf(stderr, "\nERROR: the magnetic energy vanishes; check --Ab, "
                         "--pcut and the loop parameters\n");
    return EXIT_FAILURE;
  }

  const CCTK_REAL r_vol = i_mag / i_tot;
  const CCTK_REAL r_massw = i_binv_rho / i_rho;
  const CCTK_REAL r_peak = p_mag_max / p_tot_max;
  const CCTK_REAL f_outside = (i_mag_all - i_mag) / i_mag_all;

  std::printf("\nintegrals over the disk (%ld %s)\n", n_disk,
              (o.grid == "axisym") ? "quadrature points" : "cells");
  std::printf("  \\int rho sqrt(gamma) d^3x  : %.10e   (weight for the "
              "rest-mass convention;\n"
              "                                                 not the "
              "conserved mass, which carries W)\n",
              i_rho);
  std::printf("  gas       \\int p_gas        : %.10e\n", i_gas);
  std::printf("  thermal   \\int p_tot        : %.10e\n", i_tot);
  std::printf("  magnetic  \\int p_mag        : %.10e   (at Ab = %g)\n", i_mag,
              o.Ab);
  if (o.arad > 0.0) {
    std::printf("  radiation fraction          : %.4f of p_tot\n",
                1.0 - i_gas / i_tot);
  }
  std::printf("  outside the integrated region: %.2f%% of the magnetic "
              "energy\n",
              100.0 * f_outside);

  std::printf("\nratios at Ab = %g, and the Ab reaching the target %g\n", o.Ab,
              o.target);
  std::printf("  %-28s %14s   %14s\n", "convention", "p_mag/p_tot", "Ab");
  std::printf("  %-28s %14.6e   %14.8e\n", "volume integrated", r_vol,
              o.Ab * sqrt(o.target / r_vol));
  std::printf("  %-28s %14.6e   %14.8e\n", "rest-mass weighted", r_massw,
              o.Ab * sqrt(o.target / r_massw));
  std::printf("  %-28s %14.6e   %14.8e\n", "peak to peak", r_peak,
              o.Ab * sqrt(o.target / r_peak));

  std::printf("\n  suggested parfile line:\n");
  std::printf("    HydroDiskIDX::torus_Avec_Ab = %.8e\n",
              o.Ab * sqrt(o.target / r_vol));

  /* ---- health warnings ------------------------------------------------- */
  if (p_mag_bnd > 0.0) {
    std::printf("\nWARNING: the field is nonzero on the box boundary "
                "(p_mag = %.3e there).\n"
                "         The disk does not fit in the box; raise --L.\n",
                p_mag_bnd);
  }
  /* The cusp is a property of the prescription, not of this particular run:
     for kappa < 1, |grad A|^2 ~ (P - Pcut)^(2 kappa - 2) at the cutoff surface,
     so \int p_mag dV is (for kappa = 1/2) logarithmically divergent there. On
     a grid it is cut off at one cell, which is why the raw answer drifts with
     --N. The energy sits just *inside* P = Pcut, so no fraction reported above
     detects it; only a resolution comparison does. */
  if ((o.kappa < 1.0) && (o.pfloor <= 0.0)) {
    std::printf("\nWARNING: kappa = %g < 1, so |grad A| diverges as "
                "(P - Pcut)^(kappa - 1) at the\n"
                "         cutoff surface and \\int p_mag dV drifts with the "
                "resolution. This run did\n"
                "         not exclude the surface layer. Re-run with --pfloor "
                "a few tens of times\n"
                "         --pcut (e.g. --pcut %g --pfloor %g) and check that "
                "two values of --N\n"
                "         then agree to better than a per cent.\n",
                o.kappa, o.pcut, 30.0 * o.pcut);
  }
  if (o.arad == 0.0) {
    std::printf("\nNOTE: --arad 0, so the torus is a pure ideal gas. For local "
                "thermal\n"
                "      equilibrium use --arad 1 (a_code = %.6e for the unit "
                "parameters\n"
                "      in force) and set HydroDiskIDX::torus_arad = 1 so the "
                "run builds the\n"
                "      same torus. rho, T and P all change, not just p_tot.\n",
                a_code);
  }

  write_snapshot(o, bh, coords, tp, ap, L, r_excise);

  return EXIT_SUCCESS;
}
