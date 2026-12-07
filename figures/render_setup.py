"""README figure 1: the condensation set-up with its control planes, rendered with OVITO.

Usage: python figures/render_setup.py figures/snapshot/viz_T851_e1 figures/setup.png

Reads <prefix>.snap (full dump: id x y z vx vy vz) and <prefix>.geom (the GEOM line of the run log). Atoms
are coloured by their 1.5 sigma coordination number (liquid, interface, vapour) except the launched atoms
still in the vapour, which are coloured by the sign of vz. The periodic cell is repeated once laterally,
viewed orthographically along y with z to the right, rendered by Tachyon with ambient occlusion; the
control planes of in.lj are drawn over it with matplotlib. The pixel-to-world map is measured from a
cell-only render, not assumed.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from ovito.io import import_file  # noqa: E402
from ovito.modifiers import CoordinationAnalysisModifier, ReplicateModifier  # noqa: E402
from ovito.vis import TachyonRenderer, Viewport  # noqa: E402

CN_CUTOFF = 1.5          # sigma, first minimum of g(r) of the LJ liquid
CN_LIQUID = 8            # coordination >= CN_LIQUID: liquid
CN_VAPOUR = 2            # coordination <= CN_VAPOUR: vapour; in between: interface
CORE_HALF_WIDTH = 2.5    # hw of in.lj
RETURN_HEIGHT = 1.0      # analysis/ljbench.py
RADIUS, RADIUS_LAUNCHED = 0.5, 0.62
Z_VIEW = (5.0, 73.0)     # shown z range (box is 0..86)
PX_PER_SIGMA = 40
CATEGORIES = (  # name, RGB
    ("liquid (coordination ≥ 8)", (0.23, 0.42, 0.66)),
    ("interface (3–7)", (0.62, 0.79, 0.91)),
    ("vapour, evaporated from the slab (≤ 2)", (0.95, 0.65, 0.25)),
    ("launched atom, approaching", (0.84, 0.18, 0.05)),
    ("launched atom, leaving (reflected or desorbed)", (0.0, 0.62, 0.45)),
)


def read_geom(path: str) -> dict[str, float]:
    tok = open(path).read().split()[1:]
    return {k: float(v) for k, v in zip(tok[::2], tok[1::2])}


def classify(n0: int):
    def modifier(frame, data):
        cn = np.asarray(data.particles["Coordination"])
        ids = np.asarray(data.particles["Particle Identifier"])
        vz = np.asarray(data.particles["Velocity"])[:, 2]
        cat = np.where(cn >= CN_LIQUID, 0, np.where(cn > CN_VAPOUR, 1, 2))
        launched_free = (ids > n0) & (cn <= CN_VAPOUR)
        cat = np.where(launched_free & (vz < 0), 3, np.where(launched_free & (vz >= 0), 4, cat))
        colors = np.array([c for _, c in CATEGORIES])
        data.particles_.create_property("Color", data=colors[cat])
        data.particles_.create_property("Radius", data=np.where(launched_free, RADIUS_LAUNCHED, RADIUS))
        data.attributes["Categories"] = np.bincount(cat, minlength=len(CATEGORIES)).tolist()
    return modifier


def viewport(center_x: float, center_z: float, fov: float) -> Viewport:
    vp = Viewport(type=Viewport.Type.Ortho)
    vp.camera_dir = (0, -1, 0)   # looking along -y
    vp.camera_up = (1, 0, 0)     # lateral x up, so z runs to the right
    vp.camera_pos = (center_x, 1000.0, center_z)
    vp.fov = fov
    return vp


def dark_bbox(path: str) -> tuple[int, int, int, int]:
    img = mpimg.imread(path)[..., :3]
    rows, cols = np.nonzero(img.sum(axis=2) < 1.0)
    return cols.min(), cols.max(), rows.min(), rows.max()


def render(pipeline, vp: Viewport, size: tuple[int, int], out: str, cell_only: bool) -> None:
    data = pipeline.compute()
    pipeline.source.data.particles.vis.enabled = not cell_only
    pipeline.source.data.cell.vis.rendering_color = (0, 0, 0) if cell_only else (0.55, 0.55, 0.55)
    pipeline.source.data.cell.vis.line_width = 0.08
    renderer = TachyonRenderer(ambient_occlusion=not cell_only, antialiasing=True, shadows=False,
                               direct_light_intensity=0.85, ambient_occlusion_brightness=0.85)
    vp.render_image(size=size, filename=out, background=(1, 1, 1), renderer=renderer)
    del data


def world_extent(pipeline, vp: Viewport, size: tuple[int, int], tmp: str, lx2: float, center_z: float):
    """Map pixels to world (z, x) from a cell-only render: returns (z_left, z_right, x_bottom, x_top) and the
    world size of a pixel. The lateral cell edges (x = 0, 2 Lx) are measured; the orthographic pixels are
    square, so the horizontal map follows from the same scale and the camera centre."""
    render(pipeline, vp, size, tmp, cell_only=True)
    _, _, r0, r1 = dark_bbox(tmp)
    w, h = size
    pp = lx2 / (r1 - r0)
    x_top = lx2 + r0 * pp
    z_left = center_z - 0.5 * w * pp
    return (z_left, z_left + w * pp, x_top - h * pp, x_top), pp


def overlay(img_path: str, extent, g: dict[str, float], lx2: float, counts: list[int], out: str) -> None:
    zc = g["zc"]
    img = mpimg.imread(img_path)
    z_label = zc + 28.0                     # right-hand labels start here, beyond the last plane
    z_right = zc + 47.0
    fig_w, ax_box = 12.0, (0.015, 0.25, 0.97, 0.58)
    inch_per_sigma = ax_box[2] * fig_w / (z_right - Z_VIEW[0])   # equal aspect: the strip fills the axes width
    fig = plt.figure(figsize=(fig_w, inch_per_sigma * (lx2 + 0.6) / ax_box[3]), dpi=200)
    ax = fig.add_axes(ax_box)
    ax.imshow(img, extent=extent, interpolation="lanczos")
    ax.set_xlim(Z_VIEW[0], z_right)
    ax.set_ylim(-0.3, lx2 + 0.3)
    ax.set_yticks([])
    for s in ("left", "right", "top", "bottom"):
        ax.spines[s].set_visible(False)
    ticks = np.arange(-35, 31, 5)
    ax.set_xticks(zc + ticks)
    ax.set_xticklabels([f"{t:+d}" if t else "0" for t in ticks], fontsize=8)
    ax.tick_params(axis="x", length=3)
    ax.plot([Z_VIEW[0], Z_VIEW[1]], [-0.3, -0.3], color="black", lw=0.8, clip_on=False)
    ax.text(zc, -3.4, r"$z - z_c$ ($\sigma$; 1 $\sigma$ = 3.405 Å for argon)", ha="center", va="top", fontsize=9)
    ax.axvspan(zc - CORE_HALF_WIDTH, zc + CORE_HALF_WIDTH, color="#555555", alpha=0.12, lw=0)
    above = [  # z, label, colour: labels centred above the strip
        (zc - g["zrem"], f"atoms removed\n($z_c-{g['zrem']:g}$)", "#555555"),
        (g["zbot"], f"lower counting plane\n($z_c-{zc - g['zbot']:g}$)", "#111111"),
        (zc, f"thermostatted core\n($z_c\\pm{CORE_HALF_WIDTH:g}$)", "#555555"),
    ]
    beside = [  # z, label, colour: labels stacked right of the strip, leftmost plane highest
        (g["ztop"], f"flux plane, closed box ($z_c+{g['ztop'] - zc:g}$)", "#0072B2"),
        (g["zdep"], f"launch plane = upper counting plane ($z_c+{g['zdep'] - zc:g}$)", "#D55E00"),
        (g["zdep"] + RETURN_HEIGHT, f"return plane ($z_c+{g['zdep'] + RETURN_HEIGHT - zc:g}$)", "#009E73"),
        (zc + g["zremt"], f"atoms removed ($z_c+{g['zremt']:g}$)", "#555555"),
    ]
    for z, label, col in above + beside:
        if z != zc:
            ax.axvline(z, ymin=0.0, ymax=1.0, color=col, lw=1.0, ls="--" if col == "#555555" else "-", zorder=5)
    for z, label, col in above:
        ax.text(z, lx2 + 0.9, label, ha="center", va="bottom", fontsize=7.4, color=col)
    for i, (z, label, col) in enumerate(beside):
        y = lx2 * (0.88 - 0.25 * i)
        ax.annotate(label, xy=(z, y), xytext=(z_label, y), ha="left", va="center", fontsize=7.4, color=col,
                    arrowprops={"arrowstyle": "-", "color": col, "lw": 0.6, "shrinkA": 1, "shrinkB": 0})
    handles = [Patch(color=c, label=f"{n}  [{k}]") for (n, c), k in zip(CATEGORIES, counts)]
    handles.append(Line2D([], [], color="#555555", alpha=0.4, lw=6, label="Langevin-thermostatted core"))
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=7.6,
               bbox_to_anchor=(0.5, 0.0), title="atoms coloured by 1.5 σ coordination; numbers are atoms in one periodic cell",
               title_fontsize=7.6)
    fig.text(0.015, 0.975, f"Condensation run, T* = {g['T']:g} ({g['T'] * 119.8:.0f} K for argon), one atom launched "
             f"every {g['every'] * g['dt']:g} τ at 1 kT normal energy; periodic cell shown twice laterally",
             fontsize=8.2, ha="left", va="top")
    fig.savefig(out, facecolor="white", bbox_inches="tight", pad_inches=0.12)


def main(argv: list[str]) -> None:
    prefix, out = argv
    g = read_geom(prefix + ".geom")
    pipeline = import_file(prefix + ".snap")
    pipeline.modifiers.append(CoordinationAnalysisModifier(cutoff=CN_CUTOFF))
    pipeline.modifiers.append(classify(int(g["N0"])))
    pipeline.modifiers.append(ReplicateModifier(num_x=2, num_y=1, num_z=1, adjust_box=True, unique_ids=False))
    data = pipeline.compute()
    counts = list(data.attributes["Categories"])  # set before the replication: one periodic cell
    pipeline.add_to_scene()
    lx2 = 2 * g["Lx"]
    span = Z_VIEW[1] - Z_VIEW[0]
    size = (int(span * PX_PER_SIGMA), int((lx2 + 2) * PX_PER_SIGMA))
    tmp = str(Path(out).with_name("_cell_only.png"))
    center_z = sum(Z_VIEW) / 2
    # first pass with fov = half the vertical range; the calibration render corrects the convention
    vp = viewport(lx2 / 2, center_z, (lx2 + 2) / 2)
    _, pp = world_extent(pipeline, vp, size, tmp, lx2, center_z)
    vp = viewport(lx2 / 2, center_z, vp.fov * (lx2 + 2) / (size[1] * pp))
    extent, pp = world_extent(pipeline, vp, size, tmp, lx2, center_z)
    print(f"pixel scale {1 / pp:.2f} px per sigma (wanted {PX_PER_SIGMA}); categories {counts}")
    atoms_png = str(Path(out).with_name("_atoms.png"))
    render(pipeline, vp, size, atoms_png, cell_only=False)
    overlay(atoms_png, extent, g, lx2, counts, out)
    Path(tmp).unlink()
    Path(atoms_png).unlink()


if __name__ == "__main__":
    main(sys.argv[1:])
