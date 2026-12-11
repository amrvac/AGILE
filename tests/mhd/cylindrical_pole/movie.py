#!/usr/bin/env python3
"""Movie of the resistive decay test (diffusion.par) through a polar axis.

One script for mhd/cylindrical_pole and mhd/spherical_pole (there a symlink):
the geometry comes from agile.par, eta and the field amplitude eps_b from
diffusion.par and movie.par (the later file wins, as in AGILE), the mesh from
the snapshots. Each frame shows

  - the decaying part of the field, B/eps_b minus the uniform field, on a
    slice through the axis: its out-of-slice component in colour and field
    lines of its in-slice components. Cylindrical: the plane z = 0.5, with
    the Lundquist field and the azimuthal mode. Spherical: the meridional
    plane phi = 0 / pi, with the toroidal B_phi in colour and the poloidal
    loops;
  - the error |B - B_exact|/eps_b on the same slice, against the analytic
    solution (a replica of field_at in mod_usr.fpp);
  - the amplitude of the decaying part, projected on its initial shape,
    against exp(-eta k^2 t).

    uv sync --extra analysis                           # numpy, matplotlib, scipy, f90nml, imageio-ffmpeg
    make arch=gnu
    mpirun -np 8 ./agile -i diffusion.par movie.par    # diffusion_movie*.dat
    python movie.py                                    # movie/diffusion.mp4 and movie/diffusion_last.png

Run it from the test directory. The cell positions are the closed-form
barycentres of fill_geometry_device for a uniform (not logarithmic) mesh.
"""
import argparse
import glob
import os
import sys

import f90nml
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import animation, colors  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from scipy.interpolate import griddata  # noqa: E402

agile_dir = os.environ.get(
    "AGILE_DIR", os.path.join(os.path.dirname(os.path.realpath(__file__)), "../../.."))
sys.path.insert(0, os.path.join(agile_dir, "tools", "python"))
from amrvac_pytools.datfiles.reading import amrvac_reader as ar  # noqa: E402
from amrvac_pytools.datfiles.reading import datfile_utilities as dfu  # noqa: E402

# constants of field_at in mod_usr.fpp
B0 = np.array([0.2, -0.4, 0.1])                 # uniform field, Cartesian components
K = {"cylindrical": 3.8317059702075123,         # first zero of J1: B_r = 0 at r = 1
     "spherical": 4.0}

# palette: diverging blue <-> gray <-> red for the signed field, one-hue
# sequential blue for the error magnitude, two categorical slots for the curves
DIV = colors.LinearSegmentedColormap.from_list(
    "div", ["#0f4a96", "#519ced", "#efefef", "#f18a59", "#b3262a"])
SEQ = colors.LinearSegmentedColormap.from_list(
    "seq", ["#efefef", "#cce3fd", "#6aabf1", "#2370cd", "#0f4a96"])
INK, INK2, SERIES1, SERIES2 = "#191919", "#666666", "#257de0", "#f47230"


def read_pars(files):
    """settings from the par files, later files winning, as AGILE reads them"""
    out = {"geometry": None, "eps_b": 1.0e-3, "mhd_eta": 0.0}
    for f in files:
        nml = f90nml.read(f)
        for group, key in (("meshlist", "geometry"), ("usr_list", "eps_b"), ("mhd_list", "mhd_eta")):
            if group in nml and key in nml[group]:
                out[key] = nml[group][key]
    return out


def bessel01(x):
    """J0 and J1 by their series, as bessel01 in mod_usr.fpp"""
    q = -0.25 * x * x
    t0, t1 = np.ones_like(x), 0.5 * x
    j0, j1 = t0.copy(), t1.copy()
    for m in range(1, 31):
        t0 = t0 * q / (m * m)
        t1 = t1 * q / (m * (m + 1))
        j0, j1 = j0 + t0, j1 + t1
    return j0, j1


class Geometry:
    """cell barycentres, faces and volumes of the snapshot's uniform mesh"""

    def __init__(self, name, header):
        self.name = name
        self.k = K[name]
        xmin, xmax = header["xmin"], header["xmax"]
        n1, n2, n3 = (int(n) for n in header["domain_nx"])
        self.n = (n1, n2, n3)
        fr = np.linspace(xmin[0], xmax[0], n1 + 1)
        fL, fR = fr[:-1], fr[1:]
        f2 = np.linspace(xmin[1], xmax[1], n2 + 1)
        f3 = np.linspace(xmin[2], xmax[2], n3 + 1)
        if name == "cylindrical":
            r = (2 / 3) * (fL**2 + fL * fR + fR**2) / (fL + fR)
            q2 = 0.5 * (f2[:-1] + f2[1:])                                  # z
            vol = ((fR**2 - fL**2)[:, None] * np.diff(f2)[None, :])[:, :, None]
        else:
            r = 0.75 * (fL + fR) * (fL**2 + fR**2) / (fL**2 + fL * fR + fR**2)
            s, u = 0.5 * (f2[:-1] + f2[1:]), 0.5 * np.diff(f2)
            q2 = s + np.cos(s) * (np.sin(u) - u * np.cos(u)) / (np.sin(u) * np.sin(s))   # theta
            vol = ((fR**3 - fL**3)[:, None] * (np.cos(f2[:-1]) - np.cos(f2[1:]))[None, :])[:, :, None]
        p = 0.5 * (f3[:-1] + f3[1:])
        self.fr, self.f2, self.f3 = fr, f2, f3
        self.R, self.Q, self.P = np.meshgrid(r, q2, p, indexing="ij")
        self.vol = vol * np.ones((1, 1, n3))

    def uniform(self):
        R, Q, P = self.R, self.Q, self.P
        if self.name == "cylindrical":
            return np.stack([B0[0] * np.cos(P) + B0[1] * np.sin(P), B0[2] + 0 * R,
                             -B0[0] * np.sin(P) + B0[1] * np.cos(P)])
        st, ct, sp, cp = np.sin(Q), np.cos(Q), np.sin(P), np.cos(P)
        return np.stack([B0[0] * st * cp + B0[1] * st * sp + B0[2] * ct,
                         B0[0] * ct * cp + B0[1] * ct * sp - B0[2] * st,
                         -B0[0] * sp + B0[1] * cp])

    def modes(self):
        """the decaying part of field_at at t = 0, per unit eps_b"""
        R, Q, P, k = self.R, self.Q, self.P, self.k
        if self.name == "cylindrical":
            j0, j1 = bessel01(k * R)
            return np.stack([-j1 / R * np.sin(P), j0 + 0 * P, j1 - k * (j0 - j1 / (k * R)) * np.cos(P)])
        x = k * R
        j1 = np.sin(x) / x**2 - np.cos(x) / x
        dxj1 = np.cos(x) / x - np.sin(x) / x**2 + np.sin(x)                # d(x j1)/dx
        return np.stack([2 * j1 * np.cos(Q) / R, -dxj1 * np.sin(Q) / R, j1 * np.sin(Q) + 0 * P])


class Slice:
    """the plotting plane through the axis: cell corners, centres, in-plane vectors"""

    def __init__(self, g):
        self.g = g
        n1, n2, n3 = g.n
        rmax = g.fr[-1]
        if g.name == "cylindrical":
            self.iz = n2 // 2
            PR, PP = np.meshgrid(g.fr, g.f3, indexing="ij")
            self.corners = [(PR * np.cos(PP), PR * np.sin(PP))]
            self.labels = ("x", "y")
            self.title = f"cylindrical, through the axis (slice z = {g.Q[0, self.iz, 0]:.2f})"
            self.comp = "B_z"
        else:
            self.jp = (0, n3 // 2)                                        # phi ~ 0 (right), ~ pi (left)
            TF, RF = np.meshgrid(g.f2, g.fr)
            self.corners = [(RF * np.sin(TF), RF * np.cos(TF)), (-RF * np.sin(TF), RF * np.cos(TF))]
            self.labels = ("x", "z")
            self.title = "spherical, through both poles (meridional slice)"
            self.comp = "B_phi"
        self.extent = 1.05 * rmax
        self.gx = np.linspace(-rmax, rmax, 200)
        self.GX, self.GY = np.meshgrid(self.gx, self.gx)
        GR = np.hypot(self.GX, self.GY)
        self.outside = (GR < g.fr[0]) | (GR > rmax)

    def colour_and_lines(self, D):
        """per half-plane: (colour, centre x, centre y, in-plane vx, vy) of a vector field D"""
        g = self.g
        if g.name == "cylindrical":
            iz = self.iz
            Dr, Dz, Dp = (D[i][:, iz, :] for i in range(3))
            R, P = g.R[:, iz, :], g.P[:, iz, :]
            c, s = np.cos(P), np.sin(P)
            return [(Dz, R * c, R * s, Dr * c - Dp * s, Dr * s + Dp * c)]
        out = []
        for jp, sgn in zip(self.jp, (1, -1)):
            Dr, Dt, Dp = (D[i][:, :, jp] for i in range(3))
            R, T, cp = g.R[:, :, jp], g.Q[:, :, jp], np.cos(g.f3[jp] + 0.5 * (g.f3[1] - g.f3[0]))
            out.append((Dp * sgn, R * np.sin(T) * cp, R * np.cos(T),
                        (Dr * np.sin(T) + Dt * np.cos(T)) * cp, Dr * np.cos(T) - Dt * np.sin(T)))
        return out

    def scalar(self, E):
        g = self.g
        if g.name == "cylindrical":
            return [E[:, self.iz, :]]
        return [E[:, :, j] for j in self.jp]

    def streamlines(self, parts):
        pts = np.concatenate([np.c_[x.ravel(), y.ravel()] for _, x, y, _, _ in parts])
        vx = np.concatenate([u.ravel() for *_, u, _ in parts])
        vy = np.concatenate([v.ravel() for *_, v in parts])
        U = griddata(pts, vx, (self.GX, self.GY), method="linear")
        V = griddata(pts, vy, (self.GX, self.GY), method="linear")
        U[self.outside] = np.nan
        V[self.outside] = np.nan
        return U, V


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--base", default="diffusion_movie", help="snapshot base name")
    parser.add_argument("--par", nargs="+", default=["agile.par", "diffusion.par", "movie.par"],
                        help="par files to read geometry, eps_b and mhd_eta from, in order")
    parser.add_argument("--fps", type=int, default=12)
    parser.add_argument("--dpi", type=int, default=130)
    parser.add_argument("--output", default="movie/diffusion.mp4")
    args = parser.parse_args()

    pars = read_pars([f for f in args.par if os.path.exists(f)])
    eps, eta = pars["eps_b"], pars["mhd_eta"]
    files = sorted(glob.glob(f"{args.base}[0-9][0-9][0-9][0-9].dat"))
    if not files:
        sys.exit(f"no {args.base}NNNN.dat here: run  mpirun -np 8 ./agile -i diffusion.par movie.par")
    g = Geometry(pars["geometry"].lower(), ar.load_datfile(files[0]).header)
    sl = Slice(g)
    U, M0 = g.uniform(), g.modes()
    mnorm = np.sum(g.vol * np.sum(M0 * M0, axis=0))

    times, amp, l1, frames = [], [], [], []
    for f in files:
        ds = ar.load_datfile(f)
        t = ds.header["time"]
        w = dfu.get_uniform_data(ds)
        names = ds.header["w_names"]
        B = np.stack([w[..., names.index(f"b{i + 1}")] / eps for i in range(3)])
        E = np.sqrt(np.sum((B - (U + np.exp(-eta * g.k**2 * t) * M0))**2, axis=0))
        times.append(t)
        amp.append(np.sum(g.vol * np.sum((B - U) * M0, axis=0)) / mnorm)
        l1.append(np.sum(g.vol * E) / np.sum(g.vol))
        frames.append((t, sl.colour_and_lines(B - U), sl.scalar(E)))
    times, amp = np.array(times), np.array(amp)
    cmax = max(np.abs(c).max() for c, *_ in frames[0][1])
    emax = max(e.max() for *_, es in frames for e in es)
    exact = np.exp(-eta * g.k**2 * times)

    plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": "#bdbdbd"})
    fig, axs = plt.subplots(1, 3, figsize=(14.5, 4.9), gridspec_kw={"width_ratios": [1, 1, 1.15]})
    fig.subplots_adjust(left=0.04, right=0.98, top=0.83, bottom=0.12, wspace=0.42)
    cnorm, enorm = colors.Normalize(-cmax, cmax), colors.LogNorm(1e-4, max(emax, 1e-3))
    fig.colorbar(ScalarMappable(cnorm, DIV), ax=axs[0], fraction=0.046, pad=0.03, label=f"{sl.comp} / eps_b")
    fig.colorbar(ScalarMappable(enorm, SEQ), ax=axs[1], fraction=0.046, pad=0.03)

    if not animation.FFMpegWriter.isAvailable():
        try:                       # no ffmpeg on the PATH: use the binary imageio-ffmpeg ships
            import imageio_ffmpeg
            matplotlib.rcParams["animation.ffmpeg_path"] = imageio_ffmpeg.get_ffmpeg_exe()
        except ImportError:
            pass
    out = args.output
    if animation.FFMpegWriter.isAvailable():
        writer = animation.FFMpegWriter(fps=args.fps, bitrate=4000)
    else:
        writer, out = animation.PillowWriter(fps=args.fps), os.path.splitext(out)[0] + ".gif"
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)

    tt = np.linspace(0, times[-1], 300)
    with writer.saving(fig, out, dpi=args.dpi):
        for n, (t, parts, es) in enumerate(frames):
            for a in axs:
                a.clear()
            a = axs[0]
            for (cx, cy), (c, *_) in zip(sl.corners, parts):
                a.pcolormesh(cx, cy, c, cmap=DIV, norm=cnorm, shading="flat")
            GU, GV = sl.streamlines(parts)
            a.streamplot(sl.gx, sl.gx, GU, GV, color=INK, linewidth=0.7, density=1.1, arrowsize=0.6)
            a.set_title(f"decaying field: {sl.comp} (colour), in-slice lines", fontsize=10)
            a = axs[1]
            for (cx, cy), e in zip(sl.corners, es):
                a.pcolormesh(cx, cy, np.maximum(e, 1e-5), cmap=SEQ, norm=enorm, shading="flat")
            a.set_title("error |B - B_exact| / eps_b", fontsize=10)
            for a in axs[:2]:
                a.set_aspect("equal")
                a.set_xlim(-sl.extent, sl.extent)
                a.set_ylim(-sl.extent, sl.extent)
                a.set_xlabel(sl.labels[0])
                a.set_ylabel(sl.labels[1])
            a = axs[2]
            every = max(1, len(frames) // 20)              # keep the analytic curve visible
            shown = list(range(0, n + 1, every)) + ([n] if n % every else [])
            a.plot(times[shown], amp[shown], "o", ms=8, color=SERIES1, mec="white", mew=1.5,
                   label="AGILE, projected on the mode", zorder=2)
            a.plot(tt, np.exp(-eta * g.k**2 * tt), color=SERIES2, lw=2, label="analytic exp(-eta k^2 t)",
                   zorder=3)
            a.set_yscale("log")
            a.set_xlim(0, times[-1])
            a.set_ylim(min(0.05, 0.5 * exact[-1]), 1.2)
            a.set_xlabel("t")
            a.set_ylabel("amplitude of the decaying part")
            a.grid(True, which="both", color="#e6e6e6", lw=0.6)
            a.set_axisbelow(True)
            for side in ("top", "right"):
                a.spines[side].set_visible(False)
            a.legend(frameon=False, loc="lower left", fontsize=9)
            a.text(0.98, 0.97, f"L1 error  {l1[n]:.1e}\namplitude {amp[n]:.4f}\nexact     {exact[n]:.4f}",
                   transform=a.transAxes, ha="right", va="top", fontsize=9, family="monospace", color=INK2)
            n1, n2, n3 = g.n
            fig.suptitle(f"Resistive decay, {sl.title}   {n1}x{n2}x{n3}, eta = {eta:g}, t = {t:.3f}",
                         fontsize=12, x=0.04, ha="left")
            writer.grab_frame()
            if n == len(frames) - 1:
                fig.savefig(os.path.splitext(out)[0] + "_last.png", dpi=args.dpi)
    print(f"wrote {out}: {len(frames)} frames; amplitude at t = {times[-1]:g}: {amp[-1]:.4f} "
          f"(exact {exact[-1]:.4f}); L1 error {l1[0]:.1e} -> {l1[-1]:.1e}")


if __name__ == "__main__":
    main()
