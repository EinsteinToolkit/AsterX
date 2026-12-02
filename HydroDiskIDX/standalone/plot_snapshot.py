#!/usr/bin/env python3
"""Plot the meridional snapshot written by hydrodisk_bnorm --output-file.

Density as a pcolormesh, seed magnetic field as streamlines, in the style of
Zhang et al., ApJ 995:26 (2025), Fig. 1.

    ./hydrodisk_bnorm --Ab 18.07 --output-file torus.h5
    ./plot_snapshot.py torus.h5 -o torus.png

The file stores the y = 0 meridional plane: 1D axes `x` and `z`, and 2D fields
of shape (nz, nx) so that pcolormesh(x, z, f) works directly. Field lines can
be drawn two ways, and it is worth looking at both at least once:

  --lines stream   integrate the streamlines of (Bx, Bz)          [default]
  --lines flux     contour the flux function A_phi

For an axisymmetric poloidal field the contours of A_phi *are* the field lines
exactly, so the two should agree; where they do not, the streamline integrator
is struggling (usually near the O-point or at the torus surface, where the
kappa = 1/2 cusp makes |B| blow up).
"""

import argparse

import h5py
import numpy as np


def parse_args():
    p = argparse.ArgumentParser(
        description="Plot a HydroDiskIDX meridional snapshot.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("infile", help="HDF5 file from hydrodisk_bnorm --output-file")
    p.add_argument("-o", "--outfile", default=None,
                   help="image to write; omit to open an interactive window")
    p.add_argument("--field", default="rho", choices=["rho", "T", "h"],
                   help="quantity shown as the colour map")
    p.add_argument("--lines", default="stream", choices=["stream", "flux",
                                                         "both", "none"],
                   help="how to draw the field lines")
    p.add_argument("--vmin", type=float, default=-3.0,
                   help="lower limit of log10(field/field_max)")
    p.add_argument("--vmax", type=float, default=0.0,
                   help="upper limit of log10(field/field_max)")
    p.add_argument("--linear", action="store_true",
                   help="colour the field linearly instead of in log10")
    p.add_argument("--density", type=float, default=1.1,
                   help="streamplot line density")
    p.add_argument("--unbroken", action="store_true",
                   help="do not let streamplot break lines; for closed loops "
                        "this makes each line wrap many times and clutters "
                        "the plot, so it is off by default")
    p.add_argument("--nflux", type=int, default=18,
                   help="number of A_phi contours when --lines flux/both")
    p.add_argument("--extent", type=float, default=None,
                   help="half extent of the plot in M; default frames the torus")
    p.add_argument("--bg", default="#101015",
                   help="colour of the field-free region")
    p.add_argument("--cmap", default="inferno", help="matplotlib colormap")
    p.add_argument("--dpi", type=int, default=150, help="raster resolution")
    return p.parse_args()


def main():
    args = parse_args()

    import matplotlib
    if args.outfile:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    with h5py.File(args.infile, "r") as f:
        x = f["x"][:]
        z = f["z"][:]
        rho = f["rho"][:]
        temp = f["T"][:]
        enth = f["h"][:]
        bx = f["Bx"][:]
        bz = f["Bz"][:]
        aphi = f["Aphi"][:] if "Aphi" in f else None
        meta = {k: (v.decode() if isinstance(v, bytes) else v)
                for k, v in f.attrs.items()}

    # the file stores code lengths; with M != 1 those are not r_g
    bh_mass = float(meta.get("M", 1.0)) or 1.0
    x = x / bh_mass
    z = z / bh_mass

    quantity = {"rho": rho, "T": temp, "h": enth}[args.field]
    label = {"rho": r"\rho", "T": "T", "h": "h"}[args.field]

    # the torus is the region with matter; everything else is left blank
    inside = rho > 0.0

    if args.linear:
        shown = np.ma.masked_where(~inside, quantity)
        norm = None
        cbar_label = rf"${label}$"
    else:
        qmax = np.nanmax(quantity[inside]) if inside.any() else 1.0
        with np.errstate(divide="ignore", invalid="ignore"):
            logq = np.log10(np.where(inside, quantity, np.nan) / qmax)
        shown = np.ma.masked_invalid(logq)
        norm = matplotlib.colors.Normalize(vmin=args.vmin, vmax=args.vmax)
        cbar_label = rf"$\log_{{10}}({label}/{label}_{{\rm max}})$"

    fig, ax = plt.subplots(figsize=(7.6, 5.0))
    ax.set_facecolor(args.bg)

    mesh = ax.pcolormesh(x, z, shown, cmap=args.cmap, norm=norm,
                         shading="auto", rasterized=True)
    cb = fig.colorbar(mesh, ax=ax, pad=0.02)
    cb.set_label(cbar_label)

    if args.lines in ("stream", "both"):
        # streamplot cannot start inside the field-free region, so the lines
        # naturally terminate at the surface of the torus
        kw = dict(color="deepskyblue", linewidth=0.7,
                  density=args.density, arrowsize=0.8)
        if args.unbroken:
            try:
                ax.streamplot(x, z, bx, bz, broken_streamlines=False, **kw)
            except TypeError:  # matplotlib < 3.6
                ax.streamplot(x, z, bx, bz, **kw)
        else:
            ax.streamplot(x, z, bx, bz, **kw)

    if args.lines in ("flux", "both") and aphi is not None:
        amax = np.nanmax(np.abs(aphi))
        if amax > 0.0:
            # levels symmetric about zero so counter-rotating loops both show
            levels = np.linspace(-amax, amax, 2 * args.nflux + 1)
            levels = levels[np.abs(levels) > 1.0e-3 * amax]
            ax.contour(x, z, aphi, levels=levels,
                       colors="white" if args.lines == "flux" else "0.85",
                       linewidths=0.9 if args.lines == "flux" else 0.5,
                       alpha=0.9 if args.lines == "flux" else 0.55)

    # the excised region around the origin, if any
    r_ex = float(meta.get("r_excise", 0.0))
    if r_ex > 0.0:
        ax.add_patch(plt.Circle((0.0, 0.0), r_ex, color="0.4", zorder=5))

    # frame the torus rather than the whole (mostly empty) domain
    if args.extent:
        ax.set_xlim(-args.extent, args.extent)
        ax.set_ylim(-args.extent, args.extent)
    elif inside.any():
        cols = np.where(inside.any(axis=0))[0]
        rows = np.where(inside.any(axis=1))[0]
        mx = 1.10 * max(abs(x[cols[0]]), abs(x[cols[-1]]))
        mz = 1.25 * max(abs(z[rows[0]]), abs(z[rows[-1]]), 0.15 * mx)
        ax.set_xlim(-mx, mx)
        ax.set_ylim(-mz, mz)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$x\,/\,r_g$")
    ax.set_ylabel(r"$z\,/\,r_g$")

    title = (f"$r_{{\\rm in}}={meta.get('rin', 0)/bh_mass:g}$, "
             f"$r_{{p,\\max}}={meta.get('rpmax', 0)/bh_mass:g}$, "
             f"$a_*={meta.get('spin', 0):g}$, "
             f"$\\Gamma={meta.get('gamma', 0):.4g}$")
    if float(meta.get("arad", 0.0)) > 0.0:
        title += f", $a_{{\\rm rad}}={meta['arad']:.3g}$"
    title += f"\n$A_b={meta.get('Ab', 0):.4g}$, $\\kappa={meta.get('kappa', 0):g}$"
    ax.set_title(title, fontsize=10)

    fig.tight_layout()

    if args.outfile:
        fig.savefig(args.outfile, dpi=args.dpi)
        print(f"wrote {args.outfile}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
