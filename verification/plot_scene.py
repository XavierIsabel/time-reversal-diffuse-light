"""The experimental setup, drawn independently from the numbers in
jtissue/examples/irreversibility_sweep.py::scene() and ::transport().

NOT produced by jtissue. jtissue can render this natively with
    jtissue.viz.show_geometry(scene(mu_s), screenshot="setup.png")
which would also colour by material id and support show_paths() for real trajectories.
This is a hand-drawn equivalent, because the engine was under a read-only constraint.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Rectangle, FancyArrow
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#d9d8d3"
BLUE, ORANGE = "#2a78d6", "#eb6834"

# ---- geometry, straight from scene() --------------------------------------
SLAB = (20.0, 20.0, 5.0)                 # box size -> x,y in [-10,10], z in [-2.5,2.5]
R_REG, OFF, ZC = 2.4, 2.5, -0.1          # sphere radius, |x| offset, centre z
SRC = (0.0, 0.0, -2.49)                  # pencil beam, direction +z
DET = ((-2.5, 0.0), (2.5, 0.0))
R_DET = 1.5
ZFRONT = -SLAB[2] / 2                    # -2.5, the entry / reflectance face
GAP = 2 * OFF - 2 * R_REG                # 0.2 mm

plt.rcParams.update({
    "font.size": 9, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "axes.edgecolor": GRID,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.labelsize": 9,
})
fig = plt.figure(figsize=(12.0, 4.6))

# ============================ panel 1: 3D ==================================
ax = fig.add_subplot(1, 2, 1, projection="3d", computed_zorder=False)
hx, hy, hz = SLAB[0] / 2, SLAB[1] / 2, SLAB[2] / 2
V = np.array([[-hx, -hy, -hz], [hx, -hy, -hz], [hx, hy, -hz], [-hx, hy, -hz],
              [-hx, -hy, hz], [hx, -hy, hz], [hx, hy, hz], [-hx, hy, hz]])
faces = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [1, 2, 6, 5], [0, 3, 7, 4]]
ax.add_collection3d(Poly3DCollection([V[f] for f in faces], facecolor="#eceae4",
                                     edgecolor=GRID, lw=0.8, alpha=0.20, zorder=1))

u, v = np.mgrid[0:2 * np.pi:44j, 0:np.pi:22j]
for cx, col in ((-OFF, BLUE), (OFF, ORANGE)):
    ax.plot_surface(cx + R_REG * np.cos(u) * np.sin(v), R_REG * np.sin(u) * np.sin(v),
                    ZC + R_REG * np.cos(v), color=col, alpha=0.55, linewidth=0,
                    antialiased=True, zorder=3, shade=True)

th = np.linspace(0, 2 * np.pi, 80)
for (dx, dy) in DET:
    ax.plot(dx + R_DET * np.cos(th), dy + R_DET * np.sin(th),
            np.full_like(th, ZFRONT - 0.02), color=INK, lw=2.0, zorder=6)
ax.quiver(SRC[0], SRC[1], ZFRONT - 3.2, 0, 0, 3.0, color=INK, lw=2.4,
          arrow_length_ratio=0.28, zorder=7)
ax.text(0, 0, ZFRONT - 3.9, "source", color=INK, fontsize=8.5, ha="center", zorder=8)
ax.text(-OFF, 0, hz + 1.4, "A", color=BLUE, fontsize=12, ha="center", weight="bold")
ax.text(OFF, 0, hz + 1.4, "B", color=ORANGE, fontsize=12, ha="center", weight="bold")
ax.text(DET[0][0], -3.6, ZFRONT - 0.1, "det i", color=INK2, fontsize=8.5, ha="center")
ax.text(DET[1][0], -3.6, ZFRONT - 0.1, "det j", color=INK2, fontsize=8.5, ha="center")

ax.set_xlim(-8, 8); ax.set_ylim(-8, 8); ax.set_zlim(-6, 4)
ax.set_box_aspect((16, 16, 10))
ax.view_init(elev=20, azim=-58)
ax.set_xlabel("x (mm)", labelpad=-4); ax.set_ylabel("y (mm)", labelpad=-4)
ax.set_zlabel("z (mm)", labelpad=-6)
ax.tick_params(pad=-2)
for pane in (ax.xaxis, ax.yaxis, ax.zaxis):
    pane.pane.set_facecolor(SURFACE); pane.pane.set_edgecolor(GRID); pane.pane.set_alpha(1.0)
ax.grid(color=GRID, lw=0.5)
ax.set_title("The slab, as simulated", color=INK, loc="left", pad=-2)

# ======================= panel 2: y = 0 cross-section =======================
ax2 = fig.add_subplot(1, 2, 2)
ax2.add_patch(Rectangle((-hx, ZFRONT), SLAB[0], SLAB[2], facecolor="#eceae4",
                        edgecolor=GRID, lw=1.2, zorder=1))
ax2.add_patch(Circle((-OFF, ZC), R_REG, facecolor=BLUE, alpha=0.55, edgecolor=BLUE,
                     lw=1.4, zorder=2))
ax2.add_patch(Circle((OFF, ZC), R_REG, facecolor=ORANGE, alpha=0.55, edgecolor=ORANGE,
                     lw=1.4, zorder=2))
ax2.text(-OFF, ZC, "A", color="white", fontsize=13, ha="center", va="center",
         weight="bold", zorder=4)
ax2.text(OFF, ZC, "B", color="white", fontsize=13, ha="center", va="center",
         weight="bold", zorder=4)

ax2.add_patch(FancyArrow(0, ZFRONT - 2.2, 0, 1.55, width=0.05, head_width=0.34,
                         head_length=0.42, color=INK, zorder=6, length_includes_head=True))
ax2.text(0, ZFRONT - 2.55, "source  (0, 0, −2.49)", color=INK, fontsize=8.5, ha="center")

for (dx, _), lbl in zip(DET, ("det i", "det j")):
    ax2.plot([dx - R_DET, dx + R_DET], [ZFRONT, ZFRONT], color=INK, lw=4.0,
             solid_capstyle="butt", zorder=6)
    ax2.text(dx, ZFRONT - 0.62, lbl, color=INK, fontsize=8.5, ha="center")

# the finding: the two regions almost touch, and the source sits in the gap
ax2.annotate("", xy=(-R_REG + OFF - 0.0, 1.55), xytext=(R_REG - OFF, 1.55),
             arrowprops=dict(arrowstyle="<->", color="#b3261e", lw=1.4))
ax2.annotate(f"gap between regions = {GAP:.1f} mm\nsource is injected into it",
             xy=(0, 1.75), color="#b3261e", fontsize=8.5, ha="center", va="bottom")
ax2.annotate("regions are tangent to the entry face\nand span 4.8 mm of a 5 mm slab",
             xy=(-9.4, 2.05), color=INK2, fontsize=8, ha="left", va="top")

ax2.set_xlim(-10.5, 10.5); ax2.set_ylim(ZFRONT - 3.1, 3.1)
ax2.set_aspect("equal")
ax2.invert_yaxis()
ax2.set_xlabel("x (mm)"); ax2.set_ylabel("z (mm)   →  into the slab")
for s in ("top", "right"):
    ax2.spines[s].set_visible(False)
ax2.set_title("Cross-section at y = 0 — where the leakage comes from",
              color=INK, loc="left", pad=8)

fig.suptitle("Problem-3 testbed geometry  ·  host 20×20×5 mm, μ_s(region) = 10 μ_s(host), "
             "spheres r = 2.4 mm at x = ∓2.5 mm",
             color=INK, fontsize=10.5, x=0.006, ha="left", y=0.985)
fig.text(0.006, 0.008, "Drawn from examples/irreversibility_sweep.py::scene(); NOT rendered by "
         "jtissue. jtissue's own view: jtissue.viz.show_geometry(scene(mu_s), screenshot=...)",
         color=INK2, fontsize=7, ha="left")
fig.tight_layout(rect=(0, 0.03, 1, 0.945))
fig.savefig("setup-geometry.png", dpi=200, facecolor=SURFACE)
print("wrote setup-geometry.png")
