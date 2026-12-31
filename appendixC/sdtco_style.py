"""House style for the figures of "Co-Optimizing the Silicon Stack".

Load it at the top of every cell that draws:
    exec(open(os.environ['CS_WORKDIR'] + '/.cache/sdtco_style.py').read())
Change the look of every figure here, not in the figures.
"""
import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Circle, Polygon
from matplotlib.colors import to_rgb

# ---- the figure-style skill's checks (layout, sizes); optional
try:
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}

# ---- type: one sans-serif family (Helvetica metrics), three sizes
FONT = 'Liberation Sans'
FS_TITLE, FS_TEXT, FS_SMALL = 8.5, 7.5, 7      # pt at final size (4.6 in wide)
apply_figure_style(sizes=(FS_TITLE, FS_TEXT, FS_SMALL))
mpl.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': [FONT, 'Liberation Sans', 'DejaVu Sans'],
    'mathtext.fontset': 'custom', 'mathtext.rm': FONT, 'mathtext.it': FONT + ':italic',
    'mathtext.bf': FONT + ':bold', 'mathtext.sf': FONT,
    'axes.linewidth': 0.85, 'xtick.major.width': 0.85, 'ytick.major.width': 0.85,
    'xtick.major.size': 3.0, 'ytick.major.size': 3.0, 'lines.linewidth': 1.4,
    'axes.edgecolor': '#333333', 'axes.labelcolor': '#222222', 'xtick.color': '#333333', 'ytick.color': '#333333',
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.titleweight': 'bold',
    'savefig.pad_inches': 0.02,          # the tight box adds only 0.04 in to the drawn width
})

# ---- palette: five hues, each a dark stroke and a light fill (colour-blind safe, distinct in grey)
INK, MUTED, RULE, PAPER = '#222222', '#5f5f5f', '#bdbdbd', '#f3f3f3'
BLUE, BLUE_L = '#2c5f8a', '#dde8f2'
ORANGE, ORANGE_L = '#c06a17', '#f8e5d2'       # accent: the one thing to look at
GREEN, GREEN_L = '#3c7d4e', '#ddece1'
PURPLE, PURPLE_L = '#6a4c93', '#e8e1f1'
RED, RED_L = '#b0392d', '#f5dcd8'             # alarm only: errors, failures, limits
GREY, GREY_L = MUTED, PAPER

# ---- one fixed colour per level of the stack (Figure 1.5, chapter map, chapter strips)
LEVELS = ['application', 'algorithms', 'architecture', 'circuits', 'devices', 'materials']
LEVEL_NAME = {'application': 'Application and workload', 'algorithms': 'Algorithms and software',
              'architecture': 'Architecture', 'circuits': 'Logic and circuits',
              'devices': 'Devices and interconnect', 'materials': 'Materials, process, integration'}
LEVEL_DARK = {'application': '#5b4a8b', 'algorithms': '#35699e', 'architecture': '#28808c',
              'circuits': '#3f8148', 'devices': '#a8741a', 'materials': '#9a5236'}
def _light(c, f=0.80):
    r, g, b = to_rgb(c); return (r + (1 - r) * f, g + (1 - g) * f, b + (1 - b) * f)
LEVEL_LIGHT = {k: _light(v) for k, v in LEVEL_DARK.items()}

# ---- line weights
LW_MAIN, LW_THIN, LW_GUIDE = 1.4, 0.9, 0.7
LW_WIRE, LW_ARROW = 1.25, 1.3          # schematic wires, flow arrows

def box(ax, x, y, w, h, title=None, sub=None, fc=GREY_L, ec=MUTED, lw=LW_THIN, r=0.05, center=False, fs=None):
    """Rounded box; (x, y) is the lower-left corner unless center=True. Title bold, sub-line in grey."""
    if center: x, y = x - w / 2, y - h / 2
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f'round,pad=0,rounding_size={r}', fc=fc, ec=ec, lw=lw, zorder=2))
    cx = x + w / 2
    if title and sub:
        ax.text(cx, y + h * 0.66, title, ha='center', va='center', fontsize=fs or FS_TEXT, weight='bold', color=INK, zorder=3)
        ax.text(cx, y + h * 0.30, sub, ha='center', va='center', fontsize=FS_SMALL, color=MUTED, linespacing=1.15, zorder=3)
    elif title:
        ax.text(cx, y + h / 2, title, ha='center', va='center', fontsize=fs or FS_TEXT, color=INK, zorder=3)

def arrow(ax, p, q, color=MUTED, lw=LW_ARROW, ms=8, rad=0.0, ls='-', z=4):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle='-|>', mutation_scale=ms, color=color, lw=lw, ls=ls,
                                 connectionstyle=f'arc3,rad={rad}', shrinkA=0, shrinkB=0, zorder=z))

def letter(fig_or_ax, x, y, s):
    """Panel letter: bold, lower case, same family as the text."""
    tgt = fig_or_ax
    tgt.text(x, y, s, fontsize=FS_TITLE + 0.5, weight='bold', va='top', ha='left', color=INK,
             transform=getattr(tgt, 'transAxes', None) or tgt.transFigure)

def save(fig, path, width=4.6):
    fig.savefig(path); check_figure(fig, path, final_width_in=width, min_pt=7); plt.close(fig)

# ---- circuit symbols (unchanged geometry, house line weight)
def fet(ax, x, y, glab=None, gside='L', h=0.7, col=INK, lw=LW_WIRE):
    s = -1 if gside == 'L' else 1
    ax.plot([x, x], [y - h / 2, y + h / 2], color=col, lw=lw)
    ax.plot([x + s * 0.12] * 2, [y - h / 2 + 0.15, y + h / 2 - 0.15], color=col, lw=lw * 1.6)
    ax.plot([x + s * 0.12, x + s * 0.45], [y, y], color=col, lw=lw)
    if glab: ax.text(x + s * 0.5, y, glab, ha='right' if s < 0 else 'left', va='center', fontsize=FS_SMALL, color=INK)
def pfet(ax, x, y, glab=None, gside='L', h=0.7):
    fet(ax, x, y, gside=gside, h=h); s = -1 if gside == 'L' else 1
    ax.plot([x + s * 0.12, x + s * 0.45], [y, y], color='white', lw=LW_WIRE + 0.8); ax.plot([x + s * 0.31, x + s * 0.45], [y, y], color=INK, lw=LW_WIRE)
    ax.add_patch(Circle((x + s * 0.22, y), 0.07, fc='white', ec=INK, lw=LW_WIRE * 0.85, zorder=5))
    if glab: ax.text(x + s * 0.5, y, glab, ha='right' if s < 0 else 'left', va='center', fontsize=FS_SMALL, color=INK)
def gnd(ax, x, y):
    for dx, dy in ((0.15, 0), (0.09, -0.06), (0.03, -0.12)):
        ax.plot([x - dx, x + dx], [y + dy, y + dy], color=INK, lw=LW_WIRE)
