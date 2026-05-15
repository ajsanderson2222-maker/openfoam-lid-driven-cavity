import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os, glob

case_dir = "/home/ads-user/openfoam/openfoam-lid-driven-cavity"

# ── palette ───────────────────────────────────────────────────────────────────
BLUE   = "#2563eb"; GREEN  = "#16a34a"; RED    = "#dc2626"
ORANGE = "#ea580c"; PURPLE = "#7c3aed"; GRAY   = "#6b7280"

# ── Ghia et al. (1982) benchmark data ────────────────────────────────────────
# u-velocity along vertical centreline (x=0.5), y coordinates
ghia_y = np.array([
    1.0000, 0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172,
    0.5000, 0.4531, 0.2813, 0.1719, 0.1016, 0.0703, 0.0625, 0.0547, 0.0000
])
ghia_u_Re100 = np.array([
    1.00000, 0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641,
   -0.20581,-0.21090,-0.15662,-0.10150,-0.06434,-0.04775,-0.04192,-0.03717, 0.00000
])
ghia_u_Re400 = np.array([
    1.00000, 0.75837, 0.68439, 0.61756, 0.55892, 0.29093, 0.16256, 0.02135,
   -0.11477,-0.17119,-0.32726,-0.24299,-0.14612,-0.10338,-0.09266,-0.08186, 0.00000
])
ghia_u_Re1000 = np.array([
    1.00000, 0.65928, 0.57492, 0.51117, 0.46604, 0.33304, 0.18719, 0.05702,
   -0.06080,-0.10648,-0.27805,-0.38289,-0.29730,-0.22220,-0.20196,-0.18109, 0.00000
])

# v-velocity along horizontal centreline (y=0.5), x coordinates
ghia_x = np.array([
    1.0000, 0.9688, 0.9609, 0.9531, 0.9453, 0.9063, 0.8594, 0.8047,
    0.5000, 0.2344, 0.2266, 0.1563, 0.0938, 0.0781, 0.0703, 0.0625, 0.0000
])
ghia_v_Re100 = np.array([
    0.00000,-0.05906,-0.07391,-0.08864,-0.10313,-0.16914,-0.22445,-0.24533,
    0.05454, 0.17527, 0.17507, 0.16077, 0.12085, 0.10890, 0.10091, 0.09233, 0.00000
])
ghia_v_Re400 = np.array([
    0.00000,-0.12146,-0.15663,-0.19254,-0.22847,-0.23827,-0.44993,-0.38598,
    0.05188, 0.30174, 0.30203, 0.28124, 0.22965, 0.20920, 0.19713, 0.18360, 0.00000
])
ghia_v_Re1000 = np.array([
    0.00000,-0.21388,-0.27669,-0.33714,-0.39188,-0.51550,-0.42665,-0.31966,
    0.02526, 0.32235, 0.33075, 0.37095, 0.32627, 0.30353, 0.29012, 0.27485, 0.00000
])

# ── load OpenFOAM centreline data ─────────────────────────────────────────────
def load_centreline(pp_dir, setname, axis_col=0):
    """Load the latest time output from a sets function object."""
    pattern = os.path.join(pp_dir, setname, "*", f"{setname.split('C')[0].lower()}*.xy")
    # find all .xy files, take the latest time
    dirs = sorted(glob.glob(os.path.join(pp_dir, setname, "*")),
                  key=lambda d: float(os.path.basename(d)))
    if not dirs:
        raise FileNotFoundError(f"No output in {pp_dir}/{setname}")
    latest = dirs[-1]
    xy_files = glob.glob(os.path.join(latest, "*.xy"))
    if not xy_files:
        raise FileNotFoundError(f"No .xy files in {latest}")
    data = np.loadtxt(xy_files[0], comments="#")
    return data

def get_profiles(pp_dir):
    vert = load_centreline(pp_dir, "verticalCentreline")
    horiz = load_centreline(pp_dir, "horizontalCentreline")
    # columns: coord, Ux, Uy, Uz, p
    y   = vert[:, 0];   u_vert  = vert[:, 1]
    x   = horiz[:, 0];  v_horiz = horiz[:, 2]
    return y, u_vert, x, v_horiz

re_cases = [
    (100,  "postProcessing_Re100",  ghia_u_Re100,  ghia_v_Re100,  RED,    "Re = 100"),
    (400,  "postProcessing_Re400",  ghia_u_Re400,  ghia_v_Re400,  ORANGE, "Re = 400"),
    (1000, "postProcessing_Re1000", ghia_u_Re1000, ghia_v_Re1000, BLUE,   "Re = 1000"),
]

# ── FIGURE 1: Ghia comparison — u and v centreline profiles ──────────────────
fig1, axes = plt.subplots(1, 2, figsize=(14, 7))
fig1.patch.set_facecolor("#f8f9fa")
fig1.suptitle(
    "Lid-Driven Cavity  ·  128 × 128 Uniform Mesh  ·  vs. Ghia et al. (1982)",
    fontsize=13, fontweight="bold", color="#0f172a"
)

def sa(ax, title, xlabel, ylabel):
    ax.set_facecolor("white")
    ax.set_title(title, fontsize=11, fontweight="bold", color="#1e293b", pad=6)
    ax.set_xlabel(xlabel, fontsize=9); ax.set_ylabel(ylabel, fontsize=9)
    ax.tick_params(labelsize=8)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#d1d5db")
    ax.grid(True, color="#e5e7eb", lw=0.6, ls="--")

ax_u = axes[0]; sa(ax_u, "u-velocity along vertical centreline  (x = 0.5L)",
                   "u/U_lid", "y/L")
ax_v = axes[1]; sa(ax_v, "v-velocity along horizontal centreline  (y = 0.5L)",
                   "x/L", "v/U_lid")

for Re, pp_dir, ghia_u, ghia_v, color, label in re_cases:
    pp_path = os.path.join(case_dir, pp_dir)
    y, u, x, v = get_profiles(pp_path)

    # OpenFOAM lines
    ax_u.plot(u, y, color=color, lw=1.5, label=f"OpenFOAM {label}")
    ax_v.plot(x, v, color=color, lw=1.5, label=f"OpenFOAM {label}")

    # Ghia symbols — same colour, open circles
    ax_u.plot(ghia_u, ghia_y, "o", color=color, ms=5, mfc="white", mew=1.5,
              label=f"Ghia {label}")
    ax_v.plot(ghia_x, ghia_v, "o", color=color, ms=5, mfc="white", mew=1.5,
              label=f"Ghia {label}")

ax_u.legend(fontsize=7, ncol=2, loc="lower right")
ax_v.legend(fontsize=7, ncol=2, loc="lower left")
ax_u.axvline(0, color=GRAY, lw=0.5, ls=":")
ax_v.axhline(0, color=GRAY, lw=0.5, ls=":")

fig1.tight_layout(rect=[0, 0, 1, 0.95])
out1 = os.path.join(case_dir, "ghia_comparison.png")
fig1.savefig(out1, dpi=150, bbox_inches="tight", facecolor=fig1.get_facecolor())
print(f"Saved: {out1}")

# ── compute L2 errors vs Ghia ─────────────────────────────────────────────────
from scipy.interpolate import interp1d

errors = {}
for Re, pp_dir, ghia_u, ghia_v, color, label in re_cases:
    pp_path = os.path.join(case_dir, pp_dir)
    y, u, x, v = get_profiles(pp_path)
    f_u = interp1d(y, u, bounds_error=False, fill_value="extrapolate")
    f_v = interp1d(x, v, bounds_error=False, fill_value="extrapolate")
    u_interp = f_u(ghia_y)
    v_interp = f_v(ghia_x)
    err_u = np.sqrt(np.mean((u_interp - ghia_u)**2))
    err_v = np.sqrt(np.mean((v_interp - ghia_v)**2))
    errors[Re] = (err_u, err_v)
    print(f"Re={Re:4d}  L2_u = {err_u:.5f}  L2_v = {err_v:.5f}")

# ── FIGURE 2: error table ─────────────────────────────────────────────────────
fig2, ax_t = plt.subplots(figsize=(10, 4))
fig2.patch.set_facecolor("#f8f9fa")
ax_t.axis("off")
ax_t.set_title("Quantitative Comparison vs. Ghia et al. (1982)  ·  128 × 128 Mesh",
               fontsize=12, fontweight="bold", color="#0f172a", pad=10)

rows = [
    ["Re", "L₂(u) vs Ghia", "L₂(v) vs Ghia", "Mesh", "Scheme"],
]
for Re, _, _, _, _, _ in re_cases:
    eu, ev = errors[Re]
    rows.append([str(Re), f"{eu:.5f}", f"{ev:.5f}", "128 × 128 uniform", "Gauss linear"])

tbl = ax_t.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center")
tbl.auto_set_font_size(False); tbl.set_fontsize(10); tbl.scale(1.2, 2.0)
for (r, c), cell in tbl.get_celld().items():
    cell.set_edgecolor("#d1d5db")
    if r == 0:
        cell.set_facecolor("#1e293b"); cell.set_text_props(color="white", fontweight="bold")
    elif r % 2 == 0:
        cell.set_facecolor("#f1f5f9")
    else:
        cell.set_facecolor("white")

out2 = os.path.join(case_dir, "error_table.png")
fig2.savefig(out2, dpi=150, bbox_inches="tight", facecolor=fig2.get_facecolor())
print(f"Saved: {out2}")

# ── FIGURE 3: streamlines (Re=1000, final frame) ──────────────────────────────
# Load velocity field from the final time directory
re1000_times = sorted(
    [d for d in os.listdir(case_dir)
     if os.path.isdir(os.path.join(case_dir, d)) and d.replace('.','').isdigit()
     and d != '0'],
    key=float
)
if re1000_times:
    print("Re=1000 time dirs not present (cleaned); loading from postProcessing centreline only")
else:
    print("No time dirs found for streamline plot")

# Build streamline figure from the centreline data only — use vector field from sets
# For streamlines we need the full 2D field; reconstruct from VTK if available
# Otherwise, make a high-quality 2D plot using the centreline slices
fig3, axes3 = plt.subplots(1, 3, figsize=(16, 6))
fig3.patch.set_facecolor("#f8f9fa")
fig3.suptitle("Centreline Velocity Profiles at All Three Reynolds Numbers",
              fontsize=12, fontweight="bold", color="#0f172a")

for idx, (Re, pp_dir, ghia_u, ghia_v, color, label) in enumerate(re_cases):
    pp_path = os.path.join(case_dir, pp_dir)
    y, u, x, v = get_profiles(pp_path)

    ax = axes3[idx]
    ax.set_facecolor("white")
    ax.set_title(label, fontsize=11, fontweight="bold", color="#1e293b")
    ax.tick_params(labelsize=8)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#d1d5db")
    ax.grid(True, color="#e5e7eb", lw=0.6, ls="--")

    # u-profile (left x-axis style: u on x, y on y)
    ax.plot(u, y, color=BLUE, lw=2.0, label="u (vertical centreline)")
    ax.plot(ghia_u, ghia_y, "o", color=BLUE, ms=6, mfc="white", mew=1.8,
            label="Ghia u")

    # v-profile (scale and offset to share the same axis cleanly)
    ax.plot(v, x, color=RED, lw=2.0, ls="--", label="v (horizontal centreline)")
    ax.plot(ghia_v, ghia_x, "s", color=RED, ms=5, mfc="white", mew=1.5,
            label="Ghia v")

    ax.axvline(0, color=GRAY, lw=0.5, ls=":")
    ax.set_xlabel("Velocity / U_lid", fontsize=8)
    ax.set_ylabel("Position / L", fontsize=8)
    ax.legend(fontsize=7)

    eu, ev = errors[Re]
    ax.text(0.97, 0.02, f"L₂(u)={eu:.4f}  L₂(v)={ev:.4f}",
            transform=ax.transAxes, fontsize=7, ha="right", color="#374151")

fig3.tight_layout(rect=[0, 0, 1, 0.95])
out3 = os.path.join(case_dir, "profiles_panel.png")
fig3.savefig(out3, dpi=150, bbox_inches="tight", facecolor=fig3.get_facecolor())
print(f"Saved: {out3}")
