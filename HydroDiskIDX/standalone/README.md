# `hydrodisk_bnorm` — seed-field normalization, without Cactus

Determines `HydroDiskIDX::torus_Avec_Ab` in advance, so the amplitude is a
computed number in the parfile rather than something tuned by trial and error.

It compiles against the *same* headers the thorn uses — `../src/diskid.hxx`,
`../src/torus_impl.hxx`, `../src/bfield_impl.hxx` — through the Cactus stand-in
in `shim/`. The torus solution and the vector potential are therefore
guaranteed to be the ones the run will see; nothing is reimplemented.

```bash
make                 # serial; HDF5 auto-detected from h5cc on PATH
make OPENMP=1        # threaded
make HDF5=0          # skip the HDF5 snapshot support
./hydrodisk_bnorm --help
```

## Why one pass is enough

`Avec` is linear in `Ab` and `p_mag` is quadratic in it, while `p_tot` does not
depend on it at all. So a single evaluation at any trial amplitude fixes the
answer exactly:

```text
Ab = Ab_trial * sqrt(target / R) ,    R = ∫p_mag √γ d³x / ∫p_tot √γ d³x
```

No bisection. (Self-check: `--Ab 1` and `--Ab 7` return the same `Ab` to nine
significant digits.)

## What it computes

Every factor of the integrand is axisymmetric — the Kerr spacetime, the torus,
`A_phi` — so the `φ` integral is exactly `2π` and what remains is a **2D
quadrature over the meridional plane** (`--grid axisym`, the default):

```text
√γ d³x = √γ_cart · R² sinΘ dR dΘ dφ        →  2π ∫∫ … dR dΘ
```

Poloidal field lines are contours of `A_phi`, so the field comes from the flux
function alone (`w` = cylindrical radius, the Cartesian curl at `y = 0`):

```text
B^x = −(1/(w√γ)) ∂A_phi/∂z ,   B^y = 0 ,   B^z = +(1/(w√γ)) ∂A_phi/∂w
```

with the two derivatives taken as centred differences (`--fdeps`, insensitive
over `1e-4 … 1e-7`). No 3D grid is involved, and because it is a continuum
quadrature it converges to the exact answer rather than to one grid's answer.

`--grid cartesian` is the cross-check: it samples `Avec` on the staggered edges
exactly where AsterX stores it (`Avec_x {cvv}`, `Avec_y {vcv}`, `Avec_z {vvc}`)
and applies the same discrete curl AsterX applies at `mag_correction_order = 2`
(`AsterX_ComputedBstagFromA` → `AsterX_ComputedBFromdBstag` → `B^i = dB^i/√γ`).
It answers "what does the grid actually see?", at ~35× the cost:

```text
  axisym  1500×750   Ab = 18.0668     1.0 s     converged
  axisym  3000×1500  Ab = 18.0668     3.8 s
  cartesian N=256    Ab = 18.1028    34.2 s     still drifting
```

Magnetic pressure follows `AsterX/src/fluxes.cxx` exactly — Heaviside–Lorentz,
`p_mag = b²/2` with

```text
b² = ( γ_ij B^i B^j + (α b⁰)² ) / W² ,    α b⁰ = W B^i v_i
```

The cross term is carried exactly: in Kerr–Schild the Eulerian `v^r = β^r/α` is
nonzero even though the torus has `u^r = 0`.

Three conventions for `R` are reported, because "the magnetic pressure is 1% of
the total thermal pressure" is ambiguous: volume integrated, rest-mass weighted
(the analogue of White et al. 2020, Eq. 4), and peak to peak.

## Three things to watch

**Bounded or not.** Far from the hole `utcov -> -1` and `f_l -> 1`, so the
Bernoulli integral `h = utcov_in·f_l_in/(utcov·f_l)` tends to a constant. Since
matter exists wherever `h > 1`, that limit alone decides whether the disk has
an outer edge:

```text
   |utcov_in| * f_l_in  <  1     h falls back through 1 -> finite outer edge
   |utcov_in| * f_l_in  >= 1     h > 1 everywhere -> unbound, no outer edge
```

In the unbound case `rho` tends to a nonzero *constant* rather than falling
off, every volume integral diverges, and the "torus" is a space-filling
atmosphere. `setup_torus()` now refuses it outright with the number and the
remedy.

It is easy to hit by pushing the pressure maximum away from the inner edge:

```text
   q = 1.68, rpmax = 58 :  rin   15      20      25      30      45
                           hinf  1.0096  1.0026  0.9993  0.9977  0.9959
   q = 1.68, rin   = 15 :  rpmax 25      30      35      40      58
                           hinf  0.9927  0.9955  0.9983  1.0009  1.0096
```

So at `rin = 15` the limit is `rpmax ~ 37 M`, and at `rpmax = 58` you need
`rin >~ 24 M`. Raising `q` always makes it worse.

**The marginally bound torus, and Zhang et al.'s parameters.** The limit
`|utcov_in|·f_l_in -> 1` is not a failure mode — it is a distinct, widely used
configuration. There `h -> 1` at infinity, so `h - 1 ~ 1/r`, and since
`rho ~ (h-1)^(1/(Gamma-1))`:

```text
rho ~ r^(-1/(Gamma-1))     P ~ r^(-Gamma/(Gamma-1))
      = r^-1.5                  = r^-2.5           for Gamma = 5/3
```

Those are exactly the two power-law indices quoted in Zhang et al. (2025) §2.2.
The indices are not extra information about the profile — **they are telling
you the torus is marginally bound**, with `Gamma = 5/3`. Such a disk has no
outer edge and is truncated only by the domain (theirs is 2048 `r_g`).

**The rotation law.** `l = c lambda^n` with `n = 2 - q` and `lambda` the von
Zeipel radius, i.e. the Chakrabarti (1985) family. `lambda` is implicit:
substituting `Omega = l/lambda^2` into the kinematic relation between `Omega`
and `l` gives

```text
g^{t phi} (l^2 + lambda^2) - g^{tt} l - g^{phi phi} l lambda^2 = 0
```

which is solved point by point by Newton-Raphson, seeded with the
frame-dragging-free root `lambda^2 = -g^{tt}/g^{phi phi}` (exact at `--spin 0`,
and within 1.8% of the answer even at `a* = 0.9375`). The amplitude `c` is not
an input: the pressure maximum of a rotating barotrope sits where the fluid is
geodesic, so `l(rpmax) = l_K(rpmax)` fixes it in closed form. Checked by finite
difference: `dP/dr` at `rpmax` is `4e-13` against a scale of `1e-4`.

`rin` and `rpmax` do not determine the solution on their own: `torus_omega_exp`
is the third knob, and it is what sets boundedness — unless you hand it over to
`--qauto` (`torus_omega_exp_auto`), which fixes it from `l(rin) = l_K(rin)`,
i.e. by putting a cusp at the inner edge. For `rin = 15`, `rpmax = 58` that
picks `q = 1.5624`, just inside the bound side of the marginal value below.
Solving `|utcov_in|·f_l_in = 1` at `rin = 15`, `rpmax = 58` gives

```text
q = 1.5682     (Chakrabarti n = 2 - q = 0.432),  not the default 1.68
```

Approach it from below, since `h_inf` rises with `q`:

```text
   q = 1.5650   h_inf < 1   r_out =   1892 M
   q = 1.5670               r_out =   6220 M
   q = 1.5680               r_out =  47086 M
   q = 1.5682   h_inf = 1   unbound
```

`q = 1.565` is the practical choice: finite, so every integral is well defined
(`∫p_tot` converges by `L ~ 1024`), but with the outer edge far beyond any
domain you would actually run.

```bash
./hydrodisk_bnorm --rin 15 --rpmax 58 --qexp 1.565 --L 1024 --pfloor 0.03
```

One caveat: this reproduces the inner edge, the pressure maximum, the marginal
binding and the power-law tails, but **not** the vertical thickness. The wedge
here flares from 28° at `100 M` to 35° at `250 M`, where Zhang's is a constant
~22°. The disk *shape* is fixed by the rotation law alone — `h` is purely
geometric, independent of `K` and `Gamma` — so no choice of `K` will thin it.
Matching that too would need a different `l(lambda)` than `Omega ~ lambda^-q`.

**The isotropic mirror image.** In quasi-isotropic coordinates the map
`r_iso → r_BL` has a minimum at the throat `r_iso = sqrt(M²−a²)/2` and climbs
again below it, so **the whole torus has a second copy just inside the origin**
— in the other asymptotic region — where `√γ ~ 10¹⁰`:

```text
  r_iso = 0.0060  ->  r_BL = 42.67   sqrt(gamma) = 3.6e+11   MATTER
  r_iso = 0.0100  ->  r_BL = 26.01   sqrt(gamma) = 1.8e+10   MATTER
  r_iso = 0.5000  ->  r_BL =  2.00   sqrt(gamma) = 6.4e+01   -        <- throat
  r_iso = 25.000  ->  r_BL = 26.01   sqrt(gamma) = 1.1e+00   MATTER
```

Integrating it inflates the rest mass by 3.6× and the field energy with it. A
coarse Cartesian grid steps straight over that 0.013-wide shell and never
notices; a fine `(R,Θ)` quadrature lands hundreds of points in it. Both
integrators now excise `r < --rexcise`, defaulting to the throat for isotropic
coordinates and 0 otherwise. **Note this is latent in the thorn too**:
`HydroDiskIDX_Torus` has no such guard, so a grid refined below `h ~ 0.01`
near the origin would seed torus matter in the mirror region.

**The `κ = 1/2` surface cusp.** `A ∝ (P−Pcut)^κ` gives `|∇A|² ∝ (P−Pcut)^(2κ−2)`,
so for `κ < 1` the magnetic energy integral is logarithmically divergent at the
cutoff surface, so the raw answer never converges — it drifts with whatever
resolves the cusp, grid spacing or quadrature step alike. Excluding a thin
surface layer with `--pfloor` fixes it:

```text
  nr x nth      Ab (--pfloor 0)   Ab (--pfloor 0.03)
   750 x  375       14.93               18.044
  1500 x  750       14.91               18.067
  3000 x 1500       14.44               18.067
  6000 x 3000       14.33               18.069     <- converged
```

Use `--pfloor` a few tens of times `--pcut` and check that two resolutions
agree. The tool warns when `kappa < 1` and no `--pfloor` was given.

**Density scale, adiabat and radiation.** The *total* pressure is polytropic
and radiation is split out of it in local thermal equilibrium, one temperature
for both components:

```text
P = kappa rho^Gamma = rho T + a T^4/3 ,   eps = T/(Gamma-1) + a T^4/rho
```

`kappa` is **not** an input. It is fixed by normalising the peak density to
exactly 1: with the total pressure on the polytrope the enthalpy relation
`hm1 = c_g kappa rho^(Gamma-1)` is linear, so `rho = 1` gives
**`kappa = hm1_max / c_g`** outright. Note it does not depend on `--arad` at
all -- the radiation constant only decides how the resulting pressure is
shared. With `rho` a pure number, `--rho0` (`torus_rho0`) is its scale in
g/cm³: `rho_cgs = rho * rho0`.

That scale also fixes the radiation constant, which is not free:

```text
a = a_cgs (mu m_p c^2 / k_B)^4 / (c^2 rho0)          a ~ 1/rho0
```

`--arad` is a dimensionless fraction of it in `[0, 1]` — **1 is the default**
(full LTE), `0` a pure ideal gas. Defaults `rho0 = 2.14027e-05`, `mu = 0.5`
give `a = 3.4549e+20`, the same constant `LK_SetRuntimeConstants` hands
`EOSX::Rad_idealgas` for `eddington_mass = 10, eddington_accrate_ratio = 1`.
The thorn checks `torus_rho0` and `torus_mol_weight` against LeakageBaseX at
PARAMCHECK.

Solving: the density inversion is closed form,

```text
rho = (hm1 / (c_g kappa))^(1/(Gamma-1)) ,     P = rho hm1 / c_g
```

and the only iteration left is the split, `rho T + a T^4/3 = P`. That is
monotone in `T`, so the root is unique, and inverting either term alone
overshoots `P`, which makes the smaller of the two a free upper bound;
safeguarded Newton from there. AthenaK solves the same quartic in closed form
through a resolvent cubic, which needs a large-argument branch against
cancellation and silently returns `T = 0` on five failure paths; the iteration
cannot fail and costs nothing at initial data.

With `rho_max = 1` and `rho0` and `a` fixed, everything at the peak is a
physical number, and the tool prints them:

```text
at the pressure maximum
  rho                        : 1.000000e+00   = 2.140272e-05 g/cm^3
  T                          : 1.551419e-06   = 8.446027e+06 K
  P_gas, P_rad               : 1.551419e-06   6.671587e-04
  P_rad / P_tot              : 0.997680
  eps_rad = a T^4 / rho      : 2.001476e-03
```

`h(r,theta)` is untouched by all of this — it follows from the Euler equation
for any barotropic fluid, so **boundedness does not depend on `arad` or
`rho0`**, and `kappa`, `l_ang_in`, `utcov_in`, `f_l_in` come out bit-for-bit
identical at `arad = 0` and `arad = 1`.

Verified across `arad = 0, 0.5, 1` and four spins at three radii each:
`rho T + a T^4/3 = kappa rho^Gamma = P` and `rho eps = uu` to `<= 4e-15`,
`rho = 1` at the peak. `arad = 0` reproduces the pure ideal gas bit for bit.

**One thing to be aware of.** The split changes `eps`, so the true mixture
enthalpy is not the one that went into the Bernoulli integral:

```text
h_used - 1 = c_g P/rho = c_g (T + a T^4/3rho)
h_true - 1 = c_g T + 4 a T^4/(3 rho)
difference = (a T^4/3rho) (4 - c_g)
```

which vanishes **iff `Gamma = 4/3`**, where gas and radiation share one
adiabat. Measured at `r = 22 M`, `a* = 0.9375`, `arad = 1`: the relative
difference in `h - 1` is `0.0e+00` at `Gamma = 4/3` and `6.0e-01` at
`Gamma = 5/3`. Away from `4/3` the radiative torus is stationary only to that
order. This is exactly the approximation AthenaK's `gr_torus.cpp` makes, and it
is a property of the closure, not of the solver.

## In-code normalization

The tool is not the only way to fix the amplitude. Setting
`HydroDiskIDX::torus_Avec_pmag_ratio > 0` makes the thorn solve for `Ab`
itself, so that

```text
max(p_mag) / max(p_tot) = torus_Avec_pmag_ratio
```

over the torus — AthenaK's convention, where the same statement reads
`potential_beta_min = 1/torus_Avec_pmag_ratio`. `A_phi` is linear in `Ab` and
`p_mag` quadratic, so one scan at `Ab = 1` fixes it exactly with no iteration,
and `max(p_tot)` is just the pressure at the pressure maximum. The scan is a
coarse `(R, theta)` sweep, fixed at 800 x 400, followed by a contracting
pattern search — the sweep only has to land in the right basin, and the
pattern search does the accuracy work.

Cross-checked against this tool's independent quadrature (`--kappa 1 --Ab 1
--target 0.01 --nr 4000 --nth 2000`, `a* = 0.9375`, isotropic): the tool's
peak-to-peak row gives `Ab = 4.00425583e+02`, the in-code solve
`4.0042766681e+02` — 5 parts per million apart, the residual being that the
tool only samples its quadrature nodes while the thorn refines. The solve
reproduces its own target to `1.3e-12`, and the sweep resolution is not
critical: `Ab` comes out `4.0042777e+02, 4.0042767e+02, 4.0042767e+02,
4.0042767e+02` at 200x100, 400x200, 800x400 and 1600x800, so the built-in
800x400 has a factor of two in hand.

**It requires `kappa >= 1`, and the thorn errors out otherwise.** Below that
`|grad A| ~ (P - Pcut)^(kappa-1)` diverges at the cutoff surface, so
`max(p_mag)` is infinite in the continuum and grows like `h^(-1/2)` under
refinement — measured `1.38e-3, 3.44e-3, 6.43e-3, 1.08e-2` at 400, 800, 1600,
3200 cells, with the maximum pinned to the cutoff surface. At `kappa = 1` it
converges to four digits and sits in the bulk of the disk. AthenaK is immune
because its `potential_rho_pow = 1`. Use the volume-integrated or rest-mass
conventions above if you want `kappa = 1/2`; those converge at any `kappa`.

One caveat: the solved `Ab` agrees to nine digits between `bl` and `iso`, which
share `t` and `phi` exactly, but differs by `1.5e-4` under `ks`. Prescribing
`A_phi` with `A_r = A_theta = 0` is a chart-dependent gauge choice — `dphi_KS`
is not `dphi_BL` — so the seeded field is very slightly different there. That
is a property of the prescription, not of the normalization.

## Topology diagnostics

The header block scans `A_phi` over the meridional plane and reports where the
O-points are — poloidal field lines are contours of `A_phi`, so every extremum
is a loop centre. Useful sanity checks:

| configuration | O-point | midplane flux |
|---|---|---|
| default single loop | `r = 24.99 M` = `rpmax` | net |
| `--sqrtg` | `r = 33.26 M`, pushed outward | net |
| `--Nr 3 --Ntheta 2` | 3 loops, 7.2° off the equator | **none** (`A_phi ≈ 4e-19`) |
| `--Nr 3 --Ntheta 1` | 3 loops, on the equator | net |

The no-net-flux property of even `N_θ` holds only if `--thmin` and `--thmax` are
symmetric about `π/2` to machine precision; `--thmin 1.2 --thmax 1.94` (whose
sum is 3.14, not π) leaves a 1% residual midplane flux, and the tool says so.

## Snapshots

`--output-file` writes an HDF5 dump of the `y = 0` meridional plane; without
it nothing is written. `plot_snapshot.py` turns that into a density
pcolormesh with the seed field over it, in the style of Zhang et al. Fig. 1.

```bash
./hydrodisk_bnorm --Ab 18.0668196 --pfloor 0.03 --output-file torus.h5
./plot_snapshot.py torus.h5 -o torus.png --lines both
```

Contents: 1D axes `x`, `z`, and 2D fields shaped `(nz, nx)` so
`pcolormesh(x, z, f)` works directly. Attributes carry `M`, `spin`, `gamma`,
`eos_k`, `arad`, `rin`, `rpmax`, `Ab`, `kappa`, `pcut`, `r_excise` and the
coordinate system.

| dataset | |
|---|---|
| `rho`, `press`, `T`, `h` | primitives; scalars, identical in all three charts |
| `velx`, `vely`, `velz` | Valencia `v^i = (u^i/u^t + beta^i)/alpha`, **in the `--coords` chart** |
| `Bx`, `By`, `Bz`, `Aphi` | seed field and its flux function |
| `alp`, `betax`, `betay`, `betaz`, `sqrt_gamma` | the grid chart's ADM quantities |
| `r_bl` | the Boyer-Lindquist radius each grid point maps to |

Everything is written exactly as `HydroDiskIDX_Torus` and
`HydroDiskIDX_Set_Spacetime` would hand it to HydroBaseX and ADMBaseX, so
`--coords` changes three things and only three: which BL position a grid point
maps to (hence `r_bl`), the lapse/shift/`sqrt(gamma)` of the chart, and the
basis the orbital 4-velocity is pushed into. `rho`, `press` and `T` are scalars
and come out bit-identical.

`r_bl` is the easy way to see the isotropic offset: at `a* = 0.9375` the point
with `r_bl = 25.09` sits at grid `x = 25.10` under `--coords bl` and `ks`
(where `r_KS = r_BL`), but at `x = 24.16` under `--coords iso`.

Two sanity checks worth knowing: `vely` is exactly antisymmetric across `x = 0`
in every chart, and `velx`/`velz` vanish identically under `bl` and `iso` but
**not** under `ks` (up to `0.12`), because Kerr-Schild has an inward `beta^r`,
so the Eulerian 3-velocity has a radial part even though the fluid is purely
orbiting (`u^r = 0`).

The vertical axis is called `z`, not `y` — the slice is the plane `y = 0`, and
the file also carries `Bx`/`By`/`Bz`, so naming it `y` would contradict them.
`By` is identically zero: the seed field is purely poloidal. For `x < 0` the
point is at azimuth `φ = π`, where the field is the mirror of `+|x|` with the
cylindrical-radial component reversed.

The plotter draws field lines two ways, and it is worth seeing both once:

  - `--lines stream` — streamlines of `(Bx, Bz)`, integrated (default)
  - `--lines flux` — contours of `A_phi`, which for an axisymmetric poloidal
    field *are* the field lines exactly
  - `--lines both` — overlay them; they should coincide

Other options: `--field rho|T|h`, `--linear`, `--vmin/--vmax`, `--density`,
`--nflux`, `--extent`, `--cmap`, `--bg`. By default `--extent` frames the torus
instead of the (mostly empty) full domain. `--unbroken` restores
`broken_streamlines=False`, which is off by default because for *closed* loops
it makes every line wrap many times and hides the structure.
