# %% [markdown]
"""
Plot publication-ready cost function convergence (JFM style).

Single panel: J(i)/J(0) vs iterations, read from LBFGS_result.plt in root_sim.
  File columns: iteration | cost function | max |gradient|
Output: PDF + PNG (1200 dpi).
"""

# %%
# ~ LOAD THE FRAMEWORK
# ~ ═══════════════════════════════════════════════════════════════════════════
from framework import *

# %%
# ~ DATA LOADING
# ~ ═══════════════════════════════════════════════════════════════════════════
fpath = root_sim + file_name
if not os.path.exists(fpath):
    log.error(f"File not found: {fpath}")
    sys.exit(1)

cost_data = np.loadtxt(fpath)       #+ (N_iter, 3) - iteration, J, max|grad|
iters     = cost_data[:, 0]
J         = cost_data[:, 1]
log.info(f"Loaded {len(iters)} iterations from {fpath}")

# %%
# ~ MATPLOTLIB / LATEX CONFIGURATION  (mirrors ref_settings_plot.py)
# ~ ═══════════════════════════════════════════════════════════════════════════

mpl.rcParams.update({
    #* LaTeX rendering — Computer Modern, matches JFM typesetting
    "text.usetex":              True,
    "font.family":              "serif",
    "font.serif":               ["Computer Modern Roman"],
    "mathtext.fontset":         "cm",

    #* Font sizes
    "font.size":                12,
    "axes.labelsize":           16,
    "xtick.labelsize":          12,
    "ytick.labelsize":          12,
    "legend.fontsize":          10,

    #* Tick styling
    "xtick.direction":          "in",
    "ytick.direction":          "in",
    "xtick.major.size":         4,
    "xtick.minor.size":         2,
    "ytick.major.size":         4,
    "ytick.minor.size":         2,
    "xtick.major.width":        0.6,
    "xtick.minor.width":        0.4,
    "ytick.major.width":        0.6,
    "ytick.minor.width":        0.4,
    "xtick.top":                True,
    "ytick.right":              True,
    "xtick.minor.visible":      True,
    "ytick.minor.visible":      True,

    #* Axes
    "axes.linewidth":           0.6,

    #* Figure / save quality
    "figure.dpi":               1200,
    "savefig.dpi":              1200,
    "savefig.bbox":             "tight",
    "savefig.pad_inches":       0.02,
})

# %%
# ~ COLOUR & STYLE CONSTANTS
# ~ ═══════════════════════════════════════════════════════════════════════════

col_G = '#B5332E'   #+ matte red

lw_G  = 1.8         #+ line width
alp   = 1.00

lab_size = 12.5     #+ axis label font size  (matches ref)
tck_size = 12       #+ tick label font size
txt_size = 12       #+ panel label font size
dpi      = 1200

# %%
# ~ FIGURE LAYOUT
# ~ ═══════════════════════════════════════════════════════════════════════════

fig_w = 11.0 * 0.35   #+ same width as the cost panel of the reference figure
fig_h = 0.40 * 5.0    #+ 4.0 in

fig, ax = plt.subplots(figsize=(fig_w, fig_h))

# ~ PLOT COST FUNCTION
# ~ ═══════════════════════════════════════════════════════════════════════════

ax.plot(iters, J / J[0],
        color=col_G, lw=lw_G, ls='-',
        alpha=alp, zorder=3)

#* Axis scale
ax.set_yscale('log')
ax.set_xlim([-0.05 * iters[-1], 1.05 * iters[-1]])

#* Tick locators
ax.xaxis.set_major_locator(ticker.MultipleLocator(50))

#* Tick appearance
ax.tick_params(axis='both', which='major',
               labelsize=tck_size, direction='in',
               width=0.6, length=4)
ax.tick_params(axis='both', which='minor',
               direction='in', width=0.4, length=2)

#* Grid
ax.grid(True, which='major', linewidth=0.3, alpha=0.35)

#* Labels
ax.set_xlabel(r'Iterations, $i$', fontsize=lab_size)
ax.set_ylabel(r'$J(i)/J(0)$', fontsize=lab_size, rotation=90, labelpad=6)

# %%
# ~ SAVE
# ~ ═══════════════════════════════════════════════════════════════════════════

if flag_output:
    out_stem = save_loc + 'fig_cost_function'
    fig.savefig(out_stem + '.pdf')
    fig.savefig(out_stem + '.png', dpi=dpi)
    log.info(f"Saved: {out_stem}.pdf / .png")

# %%
