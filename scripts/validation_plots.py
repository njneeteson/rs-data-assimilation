# /// script
# dependencies = ["matplotlib"]
# ///
"""Validation plots for docs/validation.md.

uv run scripts/validation_plots.py <dir> <out dir> <cylinder forces.csv>

<dir> holds cavity_profile.csv and step_walls.csv, written by
`PROBE_CSV=... cargo run --release --example validation_probe -- cavity|step ...`.
The scales (step inlet U = 4 cm/s, cylinder D/U = 16 s, the reference values
and the rsda results in the annotations) are those of docs/validation.md.
"""
import csv, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

scratch, out = sys.argv[1], sys.argv[2]
BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "savefig.dpi": 150, "figure.facecolor": "white",
})

def read(path):
    rows = list(csv.reader(open(path)))
    return rows[0], [[float(v) for v in r] for r in rows[1:]]

# 1. Cavity: u on the vertical centreline against Ghia et al. (1982).
_, prof = read(f"{scratch}/cavity_profile.csv")
ghia = [(0.9766, 0.84123), (0.9531, 0.68717), (0.8516, 0.23151), (0.7344, 0.00332), (0.6172, -0.13641),
        (0.5, -0.20581), (0.4531, -0.21090), (0.2813, -0.15662), (0.1719, -0.10150), (0.1016, -0.06434),
        (0.0625, -0.04192)]
fig, ax = plt.subplots(figsize=(4.6, 4.6))
ax.plot([0, 0], [0, 1], color=MUTED, lw=0.8)
ax.plot([u for _, u in prof], [y for y, _ in prof], color=BLUE, lw=2, label="rsda (98 × 98 cells)")
ax.plot([u for _, u in ghia], [y for y, _ in ghia], "o", ms=8, mfc=ORANGE, mec="white", mew=1.5,
        label="Ghia et al. (1982)")
ax.set_xlabel("u / U on the vertical centreline")
ax.set_ylabel("y / L")
ax.set_ylim(0, 1)
ax.legend(loc="lower right")
ax.set_title("Lid-driven cavity, Re = 100", color=INK, loc="left")
fig.tight_layout()
fig.savefig(f"{out}/cavity_centreline.png")

# 2. Step: wall-adjacent streamwise velocity; sign changes are separation and reattachment.
_, walls = read(f"{scratch}/step_walls.csv")
U = 0.04
x = [r[0] for r in walls]
fig, axes = plt.subplots(2, 1, figsize=(8, 4.4), sharex=True)
for ax, col, name, refs, got in [
    (axes[0], 2, "upper wall", [9.70, 20.96], [9.12, 20.56]),
    (axes[1], 1, "lower wall", [12.20], [11.57]),
]:
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.plot(x, [r[col] / U for r in walls], color=BLUE, lw=2, label="rsda, first cell row")
    for k, xr in enumerate(refs):
        ax.axvline(xr, color=ORANGE, lw=2, ls="--", label="Gartling (1990)" if k == 0 else None)
    for xg in got:
        ax.plot([xg], [0], "o", ms=8, mfc=BLUE, mec="white", mew=1.5)
    ax.set_ylabel(f"u / U, {name}")
    ax.set_xlim(0, 30)
axes[0].legend(loc="upper right")
axes[1].set_xlabel("x / S (step at x = 0)")
axes[0].set_title("Backward-facing step, Re_S = 400: bubbles where u < 0", color=INK, loc="left")
fig.tight_layout()
fig.savefig(f"{out}/step_walls.png")

# 3. Cylinder: force coefficients over the last periods (two panels: different scales).
h, f = read(sys.argv[3])
D_over_U = 16.0
rows = [r for r in f if r[0] >= 2400 - 3 * 94.56]
t = [r[0] / D_over_U for r in rows]
fig, axes = plt.subplots(2, 1, figsize=(8, 3.8), sharex=True)
axes[0].plot(t, [r[h.index("Cx")] for r in rows], color=BLUE, lw=2)
axes[0].set_ylabel("drag, Cx")
axes[1].axhline(0, color=MUTED, lw=0.8)
axes[1].plot(t, [r[h.index("Cy")] for r in rows], color=BLUE, lw=2)
axes[1].set_ylabel("lift, Cy")
axes[1].set_xlabel("t U / D")
axes[0].set_title("Cylinder, Re = 100: St = 0.169, mean Cx = 1.40, Cy amplitude 0.35", color=INK, loc="left")
fig.tight_layout()
fig.savefig(f"{out}/cylinder_forces.png")
print("ok")
