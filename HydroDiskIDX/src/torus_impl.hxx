/* torus_impl.hxx
 *
 * Hydrostationary (pressure and rotation supported) torus around a central
 * spinning mass, following the "Keplerian" disk prescription used by Hawley
 * and Krolik.
 *
 * Rotation law
 * ------------
 * The angular momentum follows a power law of the von Zeipel radius,
 *
 *     l = c lambda^n ,     n = 2 - q ,     lambda^2 = l / Omega
 *
 * which is the Chakrabarti (1985) family; q = torus_omega_exp is the exponent
 * of the equivalent Omega ~ lambda^-q. lambda is *not* a closed-form function
 * of position: lambda^2 = l/Omega together with the kinematic relation between
 * Omega and l closes into
 *
 *     g^{t phi} (l^2 + lambda^2) - g^{tt} l - g^{phi phi} l lambda^2 = 0
 *
 * which is solved point by point by Newton-Raphson (solve_lambda). Dropping
 * the frame-dragging term g^{t phi} leaves lambda^2 = -g^{tt}/g^{phi phi},
 * which is exact for a non-spinning hole and is used as the initial guess.
 *
 * Equation of state
 * -----------------
 * The *total* pressure is polytropic, P = kappa rho^Gamma, so the Bernoulli
 * integral inverts in closed form. Radiation is then split out of that total
 * at a single temperature,
 *
 *     P = rho T + a T^4 / 3 ,     eps = T/(Gamma-1) + a T^4 / rho
 *
 * exactly as AthenaK's gr_torus.cpp does. Gamma = torus_adiabatic_index; a
 * follows from the density scale torus_rho0 and torus_mol_weight, scaled by
 * torus_arad; and kappa is not a parameter at all -- it is fixed by requiring
 * the peak density to be exactly 1.
 *
 * Free parameters
 * ---------------
 * The pressure maximum of a rotating barotrope sits where the fluid is
 * geodesic, l(r) = l_K(r), for any rotation law: the l-dependence cancels out
 * of dW/dr through the identity d ln|u_t|/dl = Omega/(1 - Omega l). So the
 * amplitude c is fixed in closed form by l(rpmax) = l_K(rpmax), with no root
 * finding. If torus_omega_exp_auto is set, the exponent is fixed too, by the
 * extra condition l(rin) = l_K(rin), which makes the inner edge a cusp.
 *
 * Ported from src/old_carpet_code/Hydro_Torus.c. Everything the host-side
 * setup produces is packed into the POD torus_params so that the per-point
 * evaluation can also run inside a device lambda.
 */

#ifndef HYDRODISK_TORUS_IMPL_HXX
#define HYDRODISK_TORUS_IMPL_HXX

#include <cctk.h>

#include <cmath>

#include "diskid.hxx"

namespace HydroDisk {

/* Maximum extent of a disk, in units of M */
constexpr CCTK_REAL R_DISK_MAX = 1.0e6;

/* Everything the per-point torus evaluation needs. POD, so it can be captured
   by value in a loop lambda. */
struct torus_params {
  CCTK_REAL gam;   /* adiabatic index Gamma */
  CCTK_REAL adiab; /* kappa of the total-pressure polytrope P = kappa rho^Gamma.
                      Derived, not a parameter: fixed by rho_max = 1. */
  CCTK_REAL s0;    /* ln(kappa)/(Gamma-1), the entropy constant. Reported only;
                      the solver works with kappa directly. */
  CCTK_REAL arad;      /* effective a = arad_frac * a_code, in code units */
  CCTK_REAL arad_frac; /* 0 = pure ideal gas, 1 = full LTE, T_gas = T_rad */
  CCTK_REAL rho0;      /* density unit in g/cm^3: rho_cgs = rho * rho0 */
  CCTK_REAL rin;   /* Boyer-Lindquist radius of the inner edge */
  CCTK_REAL rpmax; /* Boyer-Lindquist radius of the pressure maximum */
  CCTK_REAL q;     /* exponent in Omega ~ lambda^-q */
  CCTK_REAL n_exp; /* exponent in l ~ lambda^n, n = 2 - q */
  CCTK_REAL exp_2; /* (q-2)/(2(q-1)), the exponent of |1 - Omega l| in f_l */

  /* g^{tt}, g^{t phi} and g^{phi phi} of the Boyer-Lindquist metric at
     (r = rin, theta = pi/2) */
  CCTK_REAL gtt_in, gtp_in, gpp_in;

  /* specific angular momentum at rin, and the quantities derived from it */
  CCTK_REAL l_ang_in;
  CCTK_REAL eta, lambda_in, sign_l, f_l_in, utcov_in;

  /* n == 1 is a removable singularity of f_l: Omega*l is then constant and the
     integral of Omega dl/(1 - Omega l) is logarithmic, so f_l becomes a power
     of l instead. exp_1 = eta^2/(1 - eta^2) is that power. */
  bool unit_n;
  CCTK_REAL exp_1;

  bool keplerian; /* Keplerian (true) or fat (false) angular momentum profile */
};

/* Local thermodynamic and kinematic state of the torus at one point.
   rho < 0 flags "outside the disk". */
struct torus_state {
  CCTK_REAL rho;
  CCTK_REAL uu;    /* internal energy density rho*eps */
  CCTK_REAL press; /* total pressure, gas + radiation */
  CCTK_REAL temp;  /* temperature, in the sense P_gas = rho T */
  CCTK_REAL utcov;
  CCTK_REAL l_ang;
  CCTK_REAL utcon;
  CCTK_REAL upcon;
};

/***********************************************************************************
  radiation_constant_code():
   -- the radiation constant a of

          eps_rad = a T^4 / rho ,    P_rad = a T^4 / 3

      in code units. It is not a free knob: once the unit system is fixed, so
      is a. Writing T_K = T mu m_p c^2 / k_B for the temperature in kelvin and
      rho0 for the density unit in g/cm^3,

          a = a_cgs (mu m_p c^2 / k_B)^4 / (c^2 rho0)

      so a scales as 1/rho0 -- the density scale is exactly what fixes how much
      radiation a given code temperature carries.

      The numbers are those of lkx_constants (RadX/src/lk_const.hxx), so this
      returns bit-for-bit what LK_SetRuntimeConstants hands to
      EOSX::Rad_idealgas provided rho0 matches its density unit,

          rho0 = oneMsun2cgsRho / eddington_mass * eddington_accrate_ratio .

      HydroDiskIDX_ParamCheck verifies that when LeakageBaseX is active. The
      constant is reproduced here rather than included because an initial-data
      thorn must not depend on the leakage thorn.
***********************************************************************************/
inline CCTK_REAL radiation_constant_code(const CCTK_REAL rho0_cgs,
                                         const CCTK_REAL mol_weight) {
  constexpr CCTK_REAL aR_cgs = 7.565733250033928e-15;
  constexpr CCTK_REAL cgs2cactusEps = 1.1126500560536184e-21; /* 1/c^2 */
  constexpr CCTK_REAL temp_unit_per_mu = 1.0888132131199977e+13;

  const CCTK_REAL t = temp_unit_per_mu * mol_weight;
  const CCTK_REAL t2 = t * t;
  return aR_cgs * t2 * t2 * cgs2cactusEps / rho0_cgs;
}

/* Temperature unit: T_kelvin = T_code * temperature_unit_kelvin(mol_weight). */
inline CCTK_REAL temperature_unit_kelvin(const CCTK_REAL mol_weight) {
  return 1.0888132131199977e+13 * mol_weight;
}

/* The density unit implied by the LeakageBaseX Eddington scaling, for the
   consistency check in HydroDiskIDX_ParamCheck. */
inline CCTK_REAL leakage_rho0_cgs(const CCTK_REAL eddington_mass,
                                  const CCTK_REAL eddington_accrate_ratio) {
  constexpr CCTK_REAL oneMsun2cgsRho = 2.1402720320452286e-04;
  return oneMsun2cgsRho / eddington_mass * eddington_accrate_ratio;
}

/***********************************************************************************
  l_kepler():
   -- specific angular momentum l = -u_phi/u_t of a prograde circular equatorial
      timelike geodesic at Boyer-Lindquist radius r, from Bardeen, Press &
      Teukolsky (1972):

          l_K = M (x^4 - 2 a_* x + a_*^2) / (x (x^2 - 2) + a_*) ,
          x   = sqrt(r/M) ,   a_* = a/M .

      A negative torus_central_spin makes the disk counter-rotate with the
      hole, so no separate retrograde branch is needed.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
l_kepler(const CCTK_REAL r, const bh_params &bh) {
  const CCTK_REAL at = bh.a / bh.M;
  const CCTK_REAL x = sqrt(r / bh.M);
  const CCTK_REAL x2 = x * x;
  return bh.M * (x2 * x2 - 2.0 * at * x + at * at) / (x * (x2 - 2.0) + at);
}

/***********************************************************************************
  omega_from_l(), vonzeipel_sq(), utcov_from_l():
   -- the exact kinematics of a circular flow with specific angular momentum l,
      in terms of the inverse (t, phi) block of the metric. Raising u_phi =
      -l u_t gives

          Omega = u^phi/u^t = (g^{t phi} - l g^{phi phi})
                            / (g^{tt}    - l g^{t phi})

      and the von Zeipel radius follows as lambda^2 = l/Omega. u_t is fixed by
      the normalisation alone.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
omega_from_l(const CCTK_REAL l, const CCTK_REAL gtt, const CCTK_REAL gtp,
             const CCTK_REAL gpp) {
  return (gtp - l * gpp) / (gtt - l * gtp);
}

CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
vonzeipel_sq(const CCTK_REAL l, const CCTK_REAL gtt, const CCTK_REAL gtp,
             const CCTK_REAL gpp) {
  return l * (gtt - l * gtp) / (gtp - l * gpp);
}

CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
utcov_from_l(const CCTK_REAL l, const CCTK_REAL gtt, const CCTK_REAL gtp,
             const CCTK_REAL gpp) {
  return -1.0 / sqrt(-gtt + l * (2.0 * gtp - l * gpp));
}

/***********************************************************************************
  solve_lambda():
   -- the von Zeipel radius at a point, for the rotation law |l| = eta lambda^n.

      lambda is implicit: substituting Omega = l/lambda^2 into the kinematic
      relation above and clearing denominators gives

          F(lambda) = g^{t phi} (l^2 + lambda^2)
                    - g^{tt} l - g^{phi phi} l lambda^2 = 0 ,
          l = sign_l eta lambda^n

      which is solved by Newton-Raphson. With g^{t phi} = 0 the l factor drops
      out and the root is lambda^2 = -g^{tt}/g^{phi phi} exactly; that is the
      initial guess, and it is already within a couple of per cent of the root
      even for a* = 0.9375, so two or three iterations suffice. The bracket is
      grown geometrically around it first so that the Newton step can always be
      safeguarded by bisection, as in invert_enthalpy().

      Returns the leading-order value unchanged if no bracket can be found,
      which cannot happen for a Kerr metric outside the horizon but keeps the
      routine total.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
solve_lambda(const CCTK_REAL gtt, const CCTK_REAL gtp, const CCTK_REAL gpp,
             const torus_params &tp) {
  const CCTK_REAL lam0 = sqrt(-gtt / gpp);
  if (!(lam0 > 0.0)) {
    return lam0;
  }
  if (gtp == 0.0) {
    return lam0; /* no frame dragging: the guess is the answer */
  }

  const CCTK_REAL n = tp.n_exp;
  const CCTK_REAL c = tp.sign_l * tp.eta;

  /* F(lambda), with l substituted */
  const auto f_of = [&](const CCTK_REAL lam) {
    const CCTK_REAL l = c * pow(lam, n);
    return gtp * (l * l + lam * lam) - gtt * l - gpp * l * lam * lam;
  };

  const CCTK_REAL f0 = f_of(lam0);
  if (f0 == 0.0) {
    return lam0;
  }

  /* grow a bracket outwards from the guess */
  CCTK_REAL lo = lam0;
  CCTK_REAL hi = lam0;
  CCTK_REAL probe_lo = lam0;
  CCTK_REAL probe_hi = lam0;
  bool bracketed = false;

  for (int k = 0; k < 80; ++k) {
    const CCTK_REAL xl = probe_lo * 0.95;
    if (f_of(xl) * f0 <= 0.0) {
      lo = xl;
      hi = probe_lo;
      bracketed = true;
      break;
    }
    probe_lo = xl;

    const CCTK_REAL xh = probe_hi * 1.05;
    if (f_of(xh) * f0 <= 0.0) {
      lo = probe_hi;
      hi = xh;
      bracketed = true;
      break;
    }
    probe_hi = xh;
  }

  if (!bracketed) {
    return lam0;
  }

  /* sign that marks the lower end of the bracket */
  const CCTK_REAL f_lo = f_of(lo);

  CCTK_REAL lam = (lam0 > lo && lam0 < hi) ? lam0 : 0.5 * (lo + hi);

  for (int it = 0; it < 60; ++it) {
    const CCTK_REAL l = c * pow(lam, n);
    const CCTK_REAL dl = n * l / lam; /* dl/dlambda */
    const CCTK_REAL f =
        gtp * (l * l + lam * lam) - gtt * l - gpp * l * lam * lam;
    const CCTK_REAL df = gtp * (2.0 * l * dl + 2.0 * lam) - gtt * dl -
                         gpp * (dl * lam * lam + 2.0 * lam * l);

    if (f * f_lo > 0.0) {
      lo = lam;
    } else {
      hi = lam;
    }

    CCTK_REAL lam_new = (df != 0.0) ? (lam - f / df) : 0.5 * (lo + hi);
    if (!(lam_new > lo && lam_new < hi)) {
      lam_new = 0.5 * (lo + hi);
    }

    const CCTK_REAL step = lam_new - lam;
    lam = lam_new;
    if (fabs(step) < 1.0e-14 * lam) {
      break;
    }
  }

  return lam;
}

/***********************************************************************************
  f_l_factor():
   -- the angular-momentum factor of the Bernoulli integral,

          ln h = ln|u_t,in/u_t| + int_{l_in}^{l} Omega dl'/(1 - Omega l')

      With Omega l = eta^{2/n} |l|^{2 - 2/n} the integral is elementary and the
      whole exponential collapses to f_l,in/f_l with

          f_l = |1 - Omega l|^{(q-2)/(2(q-1))} .

      n = 1 is the removable singularity where Omega l = eta^2 is constant and
      the integral turns logarithmic; f_l is then a power of |l| instead. This
      is the same special case AthenaK carries for its Chakrabarti torus.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
f_l_factor(const CCTK_REAL l, const CCTK_REAL omega, const torus_params &tp) {
  if (tp.unit_n) {
    return pow(fabs(l), -tp.exp_1);
  }
  return pow(fabs(1.0 - omega * l), tp.exp_2);
}

/***********************************************************************************
  solve_temperature():
   -- splits a given total pressure into gas and radiation at a single
      temperature,

          rho T + a T^4 / 3 = P .

      The left-hand side rises monotonically from 0 to infinity, so the root is
      unique, and inverting either term on its own overshoots P, so the smaller
      of the two is an upper bound and the bracket is free. Safeguarded Newton
      from there.

      AthenaK solves the same quartic in closed form through a resolvent cubic
      (CalculateT), which needs a large-argument branch against cancellation
      and silently returns T = 0 on five different failure paths. The iteration
      here cannot fail and costs nothing at initial data.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
solve_temperature(const CCTK_REAL rho, const CCTK_REAL ptot,
                  const CCTK_REAL arad) {
  if (!(arad > 0.0)) {
    return ptot / rho;
  }

  CCTK_REAL hi = fmin(ptot / rho, pow(3.0 * ptot / arad, 0.25));
  CCTK_REAL lo = 0.0;
  CCTK_REAL T = hi;

  for (int it = 0; it < 100; ++it) {
    const CCTK_REAL t3 = T * T * T;
    const CCTK_REAL f = arad * t3 * T / 3.0 + rho * T - ptot;
    if (f > 0.0) {
      hi = T;
    } else {
      lo = T;
    }

    const CCTK_REAL df = 4.0 * arad * t3 / 3.0 + rho;
    CCTK_REAL T_new = (df > 0.0) ? (T - f / df) : 0.5 * (lo + hi);
    if (!(T_new > lo && T_new < hi)) {
      T_new = 0.5 * (lo + hi);
    }

    const CCTK_REAL dT = T_new - T;
    T = T_new;
    if (fabs(dT) <= 1.0e-15 * fmax(T, 1.0e-300)) {
      break;
    }
  }

  return T;
}

/***********************************************************************************
  invert_enthalpy():
   -- turns the specific enthalpy into the local thermodynamic state.

      The Bernoulli integral that fixes h(r,theta) is purely geometric: it
      follows from the Euler equation and knows nothing about the equation of
      state. Only this inversion does.

      The closure is that the *total* pressure is polytropic,

          P = kappa rho^Gamma ,     h - 1 = c_g P/rho ,  c_g = Gamma/(Gamma-1)

      which is the isentropic Gamma-law relation, so ln h is exactly the Euler
      potential int dP/(rho h) and the inversion is closed form:

          rho = (hm1 / (c_g kappa))^(1/(Gamma-1)) ,     P = rho hm1 / c_g .

      Radiation is then split out of that fixed total at a single temperature,

          P = rho T + a T^4/3 ,     eps = T/(Gamma-1) + a T^4/rho

      exactly as AthenaK's gr_torus.cpp does: the equilibrium is built for the
      total pressure and the split only decides how it is carried. For a = 0
      the split is trivial, T = P/rho, and everything reduces to the original
      ideal-gas expressions bit for bit.

      Note that the split changes eps, so the true mixture enthalpy
      c_g T + 4 a T^4/(3 rho) differs from the c_g P/rho used in the integral
      by (a T^4/3rho)(4 - c_g). The two agree exactly at Gamma = 4/3, where the
      radiation and the gas share the same adiabat; away from it the radiative
      torus is stationary only to that order. This is a property of the
      closure, not of the solver.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
invert_enthalpy(const CCTK_REAL hm1, const torus_params &tp, torus_state &s) {
  const CCTK_REAL gm1 = tp.gam - 1.0;
  const CCTK_REAL c_g = tp.gam / gm1;

  const CCTK_REAL rho = pow(hm1 / (c_g * tp.adiab), 1.0 / gm1);
  const CCTK_REAL ptot = rho * hm1 / c_g; /* == kappa rho^Gamma */

  const CCTK_REAL temp = solve_temperature(rho, ptot, tp.arad);
  const CCTK_REAL t2 = temp * temp;
  const CCTK_REAL t4 = t2 * t2;

  s.rho = rho;
  s.temp = temp;
  s.press = ptot;
  s.uu = rho * temp / gm1 + tp.arad * t4;
}

/***********************************************************************************
  rho_func():
   -- density, internal energy density and orbital 4-velocity components of the
      torus at the spherical Boyer-Lindquist position x[], given the local
      Boyer-Lindquist geometry.

      Omega and l are now the same rotation: for the Keplerian profile lambda
      is solved from the exact von Zeipel equation and Omega follows as
      l/lambda^2, for the fat profile l is constant and Omega comes straight
      from the kinematic relation. So u^mu built from Omega and u_t built from
      l describe one flow, which they did not when lambda was taken to be
      sqrt(-g^{tt}/g^{phi phi}).
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
rho_func(const CCTK_REAL x[NDIM], const of_geom &geom, const torus_params &tp,
         torus_state &s) {
  const CCTK_REAL gtt = geom.gcon[TT][TT];
  const CCTK_REAL gtp = geom.gcon[TT][PH];
  const CCTK_REAL gpp = geom.gcon[PH][PH];

  CCTK_REAL Omega;
  CCTK_REAL f_l;

  if (tp.keplerian) {
    const CCTK_REAL lambda = solve_lambda(gtt, gtp, gpp, tp);
    s.l_ang = tp.sign_l * tp.eta * pow(lambda, tp.n_exp);
    Omega = s.l_ang / (lambda * lambda);
    f_l = f_l_factor(s.l_ang, Omega, tp);
  } else {
    s.l_ang = tp.l_ang_in;
    Omega = omega_from_l(s.l_ang, gtt, gtp, gpp);
    f_l = tp.f_l_in; /* constant l: the factor cancels out of h */
  }

  s.utcov = utcov_from_l(s.l_ang, gtt, gtp, gpp);

  s.utcon = 1.0 / sqrt(-(geom.gcov[TT][TT] +
                         Omega * (2.0 * geom.gcov[TT][PH] +
                                  Omega * geom.gcov[PH][PH])));
  s.upcon = Omega * s.utcon;

  /* specific enthalpy minus one, from the Bernoulli integral */
  const CCTK_REAL h = tp.utcov_in * tp.f_l_in / (s.utcov * f_l);

  if ((h > 1.0) && (x[RR] > tp.rin)) {
    invert_enthalpy(h - 1.0, tp, s);
  } else {
    s.rho = -1.0;
    s.uu = -1.0;
    s.press = -1.0;
    s.temp = -1.0;
  }
}

/***********************************************************************************
  rho_func_g():
   -- wrapper that builds the Boyer-Lindquist geometry itself.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
rho_func_g(const CCTK_REAL x[NDIM], const torus_params &tp,
           const bh_params &bh, torus_state &s) {
  of_geom geom;
  bl_geom_func(x, geom, bh);
  rho_func(x, geom, tp, s);
}

/***********************************************************************************
  setup_torus():
   -- host-side setup of the global torus solution: everything that does not
      depend on the grid point. Called by both the initial-data routine and the
      perturbation routine so that neither has to store state between calls.

      No root finding on the global parameters is involved. The pressure
      maximum of a rotating barotrope sits where the fluid is geodesic, so
      l(rpmax) = l_K(rpmax) fixes the amplitude of the rotation law directly,
      and -- when asked for -- l(rin) = l_K(rin) fixes its exponent.
***********************************************************************************/
inline torus_params setup_torus(const bh_params &bh, const bool keplerian,
                                const CCTK_REAL adiabatic_index,
                                const CCTK_REAL rin_over_M,
                                const CCTK_REAL rpmax_over_M,
                                const CCTK_REAL omega_exp,
                                const bool omega_exp_auto,
                                const CCTK_REAL arad_frac,
                                const CCTK_REAL rho0_cgs,
                                const CCTK_REAL mol_weight,
                                const bool verbose) {
  torus_params tp;

  tp.keplerian = keplerian;
  tp.gam = adiabatic_index;
  if ((arad_frac < 0.0) || (arad_frac > 1.0)) {
    CCTK_VERROR("HydroDiskIDX: torus_arad = %.6f is outside [0, 1]. It is the "
                "fraction of the radiation constant, not the constant itself: "
                "0 gives a pure ideal gas and 1 full local thermal "
                "equilibrium, T_gas = T_rad.",
                arad_frac);
  }
  tp.arad_frac = arad_frac;
  tp.rho0 = rho0_cgs;
  tp.arad = arad_frac * radiation_constant_code(rho0_cgs, mol_weight);
  tp.rin = bh.M * rin_over_M;
  tp.rpmax = bh.M * rpmax_over_M;

  /* inverse Boyer-Lindquist metric on the equator, at the inner edge and at
     the pressure maximum */
  const CCTK_REAL x_in[NDIM] = {0.0, tp.rin, 0.5 * M_PI, 0.0};
  of_geom geom_in;
  bl_geom_func(x_in, geom_in, bh);
  tp.gtt_in = geom_in.gcon[TT][TT];
  tp.gtp_in = geom_in.gcon[TT][PH];
  tp.gpp_in = geom_in.gcon[PH][PH];

  const CCTK_REAL x_pk[NDIM] = {0.0, tp.rpmax, 0.5 * M_PI, 0.0};
  of_geom geom_pk;
  bl_geom_func(x_pk, geom_pk, bh);
  const CCTK_REAL gtt_pk = geom_pk.gcon[TT][TT];
  const CCTK_REAL gtp_pk = geom_pk.gcon[TT][PH];
  const CCTK_REAL gpp_pk = geom_pk.gcon[PH][PH];

  /* the pressure maximum sits where the fluid is geodesic */
  const CCTK_REAL l_pk = l_kepler(tp.rpmax, bh);
  const CCTK_REAL lam_pk_sq = vonzeipel_sq(l_pk, gtt_pk, gtp_pk, gpp_pk);
  if (!(lam_pk_sq > 0.0)) {
    CCTK_VERROR("HydroDiskIDX: no circular orbit at torus_rpmax = %.6f M for "
                "a* = %.6f; the von Zeipel radius comes out non-positive. "
                "Move torus_rpmax outside the photon orbit.",
                tp.rpmax / bh.M, bh.a / bh.M);
  }
  const CCTK_REAL lam_pk = sqrt(lam_pk_sq);

  /* the exponent: either taken from the parameter file, or fixed by requiring
     the rotation to be geodesic at the inner edge as well, which puts a cusp
     there. This is the closed form AthenaK uses for its Chakrabarti torus. */
  if (omega_exp_auto) {
    if (!keplerian) {
      CCTK_ERROR("HydroDiskIDX: torus_omega_exp_auto needs torus_type = "
                 "\"Keplerian\". The fat torus has l = const, so the two "
                 "conditions l(rin) = l_K(rin) and l(rpmax) = l_K(rpmax) can "
                 "only both hold if rin = rpmax.");
    }
    const CCTK_REAL l_in_k = l_kepler(tp.rin, bh);
    const CCTK_REAL lam_in_sq = vonzeipel_sq(l_in_k, tp.gtt_in, tp.gtp_in,
                                             tp.gpp_in);
    if (!(lam_in_sq > 0.0)) {
      CCTK_VERROR("HydroDiskIDX: no circular orbit at torus_rin = %.6f M for "
                  "a* = %.6f, so torus_omega_exp_auto cannot anchor the "
                  "rotation law there.",
                  tp.rin / bh.M, bh.a / bh.M);
    }
    const CCTK_REAL lam_in = sqrt(lam_in_sq);

    const CCTK_REAL num = log(l_pk / l_in_k);
    const CCTK_REAL den = log(lam_pk / lam_in);
    if (!(fabs(den) > 0.0)) {
      CCTK_VERROR("HydroDiskIDX: torus_omega_exp_auto: the von Zeipel radii at "
                  "torus_rin = %.6f M and torus_rpmax = %.6f M coincide, so "
                  "the exponent is undetermined.",
                  tp.rin / bh.M, tp.rpmax / bh.M);
    }
    const CCTK_REAL n_auto = num / den;
    tp.q = 2.0 - n_auto;

    if (verbose) {
      CCTK_VINFO("HydroDiskIDX: torus_omega_exp_auto: l_K(rin) = %.16e, "
                 "l_K(rpmax) = %.16e", l_in_k, l_pk);
      CCTK_VINFO("              lambda_in = %.16e, lambda_pmax = %.16e", lam_in,
                 lam_pk);
      CCTK_VINFO("              -> n = %.16e, torus_omega_exp = %.16e", n_auto,
                 tp.q);
    }
  } else {
    tp.q = omega_exp;
  }

  tp.n_exp = 2.0 - tp.q;
  tp.exp_2 = (tp.q - 2.0) / (2.0 * (tp.q - 1.0));

  if (!(tp.q > 0.0)) {
    CCTK_VERROR("HydroDiskIDX: torus_omega_exp = %.6f must be positive.", tp.q);
  }

  tp.sign_l = (l_pk >= 0.0) ? 1.0 : -1.0;
  tp.eta = fabs(l_pk) * pow(lam_pk, -tp.n_exp);

  /* n == 1 (q == 1) is the removable singularity of f_l */
  tp.unit_n = (fabs(tp.n_exp - 1.0) < 1.0e-12);
  tp.exp_1 = 0.0;
  if (tp.unit_n) {
    const CCTK_REAL e2 = tp.eta * tp.eta;
    if (!(fabs(1.0 - e2) > 0.0)) {
      CCTK_VERROR("HydroDiskIDX: torus_omega_exp = 1 with eta^2 = 1: the "
                  "rotation is marginally at the speed of the frame and the "
                  "Bernoulli integral diverges.");
    }
    tp.exp_1 = e2 / (1.0 - e2);
  }

  /* the inner edge */
  if (keplerian) {
    tp.lambda_in = solve_lambda(tp.gtt_in, tp.gtp_in, tp.gpp_in, tp);
    tp.l_ang_in = tp.sign_l * tp.eta * pow(tp.lambda_in, tp.n_exp);
    const CCTK_REAL om_in = tp.l_ang_in / (tp.lambda_in * tp.lambda_in);
    tp.f_l_in = f_l_factor(tp.l_ang_in, om_in, tp);
  } else {
    /* constant l, anchored on the pressure maximum: this is the
       Fishbone-Moncrief torus */
    tp.l_ang_in = l_pk;
    const CCTK_REAL lam_in_sq =
        vonzeipel_sq(l_pk, tp.gtt_in, tp.gtp_in, tp.gpp_in);
    tp.lambda_in = (lam_in_sq > 0.0) ? sqrt(lam_in_sq) : 0.0;
    tp.f_l_in = 1.0;
  }
  tp.utcov_in =
      utcov_from_l(tp.l_ang_in, tp.gtt_in, tp.gtp_in, tp.gpp_in);

  /* The anchor is only meaningful if the runtime path reproduces it: solving
     lambda at rpmax and running the rotation law back through it has to return
     l_K(rpmax) again. This catches a mis-converged solve_lambda immediately
     rather than as a mysteriously misplaced disk. */
  if (keplerian) {
    const CCTK_REAL lam_chk = solve_lambda(gtt_pk, gtp_pk, gpp_pk, tp);
    const CCTK_REAL l_chk = tp.sign_l * tp.eta * pow(lam_chk, tp.n_exp);
    if (fabs(l_chk - l_pk) > 1.0e-8 * fabs(l_pk)) {
      CCTK_VERROR("HydroDiskIDX: the von Zeipel solve does not reproduce the "
                  "anchor at torus_rpmax: l = %.16e but l_K = %.16e. The "
                  "rotation law l = %.6e lambda^%.6f may have no solution "
                  "there.",
                  l_chk, l_pk, tp.eta, tp.n_exp);
    }
  }

  /* Is the torus bound?
     Far from the hole utcov -> -1 and f_l -> 1, so the Bernoulli integral
     h = utcov_in f_l_in / (utcov f_l) tends to |utcov_in| f_l_in. Matter is
     present wherever h > 1, so that limit decides whether the disk has an
     outer edge at all:

       |utcov_in| f_l_in < 1   ->  h drops back through 1 at a finite radius
       |utcov_in| f_l_in > 1   ->  h stays above 1 everywhere; the "torus" is
                                   unbound and fills the domain, with rho
                                   tending to a nonzero constant rather than
                                   falling off

     The second case is never what is wanted: every volume integral over it
     diverges, and the solution is a space-filling atmosphere rather than a
     disk. It is easy to hit by moving the pressure maximum far from the inner
     edge, so it is caught here rather than downstream. */
  const CCTK_REAL h_inf = fabs(tp.utcov_in) * tp.f_l_in;
  if (!(h_inf < 1.0)) {
    CCTK_VERROR(
        "HydroDiskIDX: the torus is unbound and has no outer edge: the "
        "asymptotic specific enthalpy |utcov_in| * f_l_in = %.8f is not below "
        "1, so h > 1 at every radius and rho tends to a nonzero constant "
        "instead of falling off.\n"
        "  Requested rin = %.4f M, rpmax = %.4f M, q = %.4f.\n"
        "  rin and rpmax do not determine the solution on their own: the "
        "rotation exponent torus_omega_exp is the third knob, and it is what "
        "controls boundedness. Lower it until |utcov_in| * f_l_in drops just "
        "below 1.\n"
        "  The limit |utcov_in| * f_l_in -> 1 is the marginally bound torus, "
        "which has no outer edge and power-law tails\n"
        "      rho ~ r^(-1/(Gamma-1)),  P ~ r^(-Gamma/(Gamma-1))\n"
        "  i.e. r^-1.5 and r^-2.5 for Gamma = 5/3. That is the configuration "
        "of L. Zhang et al., ApJ 995:26 (2025); approach it from below, since "
        "the outer edge runs away very fast near the limit.\n"
        "  Alternatively set torus_omega_exp_auto = \"yes\" and let the cusp "
        "condition at rin pick the exponent, or keep q and make the disk "
        "smaller by moving rpmax inwards or rin outwards.",
        h_inf, tp.rin / bh.M, tp.rpmax / bh.M, tp.q);
  }

  /* Fix kappa by requiring rho = 1 at the pressure maximum. With the total
     pressure on the polytrope the enthalpy relation is linear,

         hm1_max = c_g kappa rho^(Gamma-1) ,

     so rho = 1 gives kappa = hm1_max / c_g outright -- no quartic, and no
     dependence on the radiation constant, which only decides how the resulting
     pressure is shared between gas and radiation. */
  {
    const CCTK_REAL gm1 = tp.gam - 1.0;
    const CCTK_REAL c_g = tp.gam / gm1;

    const CCTK_REAL f_l_pk =
        keplerian ? f_l_factor(l_pk, l_pk / lam_pk_sq, tp) : 1.0;
    const CCTK_REAL utcov_pk = utcov_from_l(l_pk, gtt_pk, gtp_pk, gpp_pk);
    const CCTK_REAL hm1_max =
        tp.utcov_in * tp.f_l_in / (utcov_pk * f_l_pk) - 1.0;

    if (!(hm1_max > 0.0)) {
      CCTK_VERROR("HydroDiskIDX: the specific enthalpy at the pressure maximum "
                  "is not above unity (h - 1 = %.6e); the torus is empty.",
                  hm1_max);
    }

    tp.adiab = hm1_max / c_g;
    tp.s0 = log(tp.adiab) / gm1; /* entropy constant, reported only */
  }

  if (verbose) {
    /* values at the pressure maximum, i.e. the peak of the solution */
    torus_state s;
    rho_func_g(x_pk, tp, bh, s);

    CCTK_VINFO("HydroDiskIDX: hydrostationary torus initial data");
    CCTK_VINFO("  central object: M = %.16e, a = %.16e", bh.M, bh.a);
    CCTK_VINFO("  centered at   : %.16e %.16e %.16e", bh.x_cen, bh.y_cen,
               bh.z_cen);
    CCTK_VINFO("  torus_type    : %s", keplerian ? "Keplerian" : "Fat");
    CCTK_VINFO("  Gamma         : %.16e", tp.gam);
    CCTK_VINFO("  polytrope     : kappa = %.16e (from rho_max = 1)", tp.adiab);
    CCTK_VINFO("                  P_tot = kappa rho^Gamma, then split into "
               "rho T + a T^4/3");
    CCTK_VINFO("  density scale : rho0 = %.16e g/cm^3", tp.rho0);
    CCTK_VINFO("  radiation     : arad = %.6f of a_code = %.16e", tp.arad_frac,
               radiation_constant_code(rho0_cgs, mol_weight));
    CCTK_VINFO("                  effective a = %.16e %s", tp.arad,
               (tp.arad > 0.0)
                   ? "(gas + radiation in LTE, sharing the total pressure)"
                   : "(pure ideal gas)");
    CCTK_VINFO("  rin, rpmax    : %.16e %.16e", tp.rin, tp.rpmax);
    CCTK_VINFO("  rotation law  : |l| = %.16e lambda^%.16e", tp.eta, tp.n_exp);
    CCTK_VINFO("                  q = %.16e %s", tp.q,
               omega_exp_auto ? "(from the cusp condition at rin)"
                              : "(from torus_omega_exp)");
    CCTK_VINFO("  values at rin : l_ang_in = %.16e, lambda_in = %.16e",
               tp.l_ang_in, tp.lambda_in);
    CCTK_VINFO("                  f_l_in = %.16e, utcov_in = %.16e", tp.f_l_in,
               tp.utcov_in);
    CCTK_VINFO("  anchor at peak: l_K = %.16e, lambda = %.16e", l_pk, lam_pk);
    CCTK_VINFO("  boundedness   : |utcov_in|*f_l_in = %.8f < 1, so the disk "
               "has an outer edge",
               h_inf);
    CCTK_VINFO("  values at peak: rho_max = %.16e, u_max = %.16e", s.rho, s.uu);
    CCTK_VINFO("                  press_max = %.16e, temp_max = %.16e",
               s.press, s.temp);
    if (tp.arad > 0.0) {
      const CCTK_REAL t2 = s.temp * s.temp;
      CCTK_VINFO("                  P_gas = %.16e, P_rad = %.16e",
                 s.rho * s.temp, tp.arad * t2 * t2 / 3.0);
    }
    CCTK_VINFO("                  l_ang = %.16e", s.l_ang);
  }

  return tp;
}

/***********************************************************************************
  calc_vel_torus():
   -- transforms the contravariant orbital 4-velocity from spherical
      Boyer-Lindquist coordinates into the Cartesian coordinates of the grid.
***********************************************************************************/
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
calc_vel_torus(const coord_t coords, const CCTK_REAL x[NDIM],
               const CCTK_REAL x_spher[NDIM], const CCTK_REAL ucon_bl_in[NDIM],
               CCTK_REAL ucon[NDIM], const bh_params &bh) {
  CCTK_REAL ucon_bl[NDIM];
  CCTK_REAL ucon_ks[NDIM];
  CCTK_REAL dxc_dxs[NDIM][NDIM];

  for (int i = 0; i < NDIM; ++i) {
    ucon_bl[i] = ucon_bl_in[i];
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
    /* BL's Cartesian transformation may be used with the isotropic radius */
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

#endif // HYDRODISK_TORUS_IMPL_HXX
