"""figstyle.py - shared figure style (sizes, fonts, colors) for the journal's figure rules."""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

MM = 1 / 25.4
COL1_MM, COL2_MM, MAXH_MM = 84, 178, 230

for f in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
    p = os.path.join(os.environ.get("FONT_DIR", "/usr/share/fonts/truetype/msttcorefonts"), f)
    if os.path.exists(p):
        font_manager.fontManager.addfont(p)
FONT = "Arial" if any(f.name == "Arial" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": [FONT, "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
    "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "lines.linewidth": 1.0, "legend.frameon": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.default": "regular", "mathtext.fontset": "custom",
    "mathtext.rm": FONT, "mathtext.it": f"{FONT}:italic", "mathtext.bf": f"{FONT}:bold",
    "figure.dpi": 150, "savefig.dpi": 600,
})

C_X, C_Y, C_UNS, C_AUT = "#0072B2", "#D55E00", "#6B6B6B", "#A3A3A3"
INK, MUTED, GRID, BAND = "#222222", "#6B6B6B", "#E3E3E3", "#EFEFEF"
PANEL_PT = 9

def figure(width_mm, height_mm, **kw):
    if width_mm > COL2_MM or height_mm > MAXH_MM:
        raise SystemExit(f"figure {width_mm} x {height_mm} mm exceeds the journal limit ({COL2_MM} x {MAXH_MM} mm)")
    return plt.figure(figsize=(width_mm * MM, height_mm * MM), **kw)

def panel_label(fig, ax_or_xy, letter, dx_mm=0.0, dy_mm=0.0):
    if isinstance(ax_or_xy, tuple):
        x, y = ax_or_xy
    else:
        bb = ax_or_xy.get_position()
        w, h = fig.get_size_inches() / MM
        x, y = bb.x0 + dx_mm / w, bb.y1 + dy_mm / h
    fig.text(x, y, letter, fontsize=PANEL_PT, fontweight="bold", ha="left", va="bottom", color=INK)

def save(fig, out_dir, stem, log=print):
    os.makedirs(out_dir, exist_ok=True)
    w, h = fig.get_size_inches() / MM
    for ext, kw in (("pdf", {}), ("png", {"dpi": 600}), ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})):
        p = os.path.join(out_dir, f"{stem}.{ext}")
        fig.savefig(p, **kw)
        log(f"  wrote {p}  ({w:.0f} x {h:.0f} mm, {os.path.getsize(p) / 1e6:.2f} MB)")
    plt.close(fig)
