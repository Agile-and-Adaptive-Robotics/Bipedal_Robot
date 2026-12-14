"""Shared style for the appendix trace and overlay figures (matches the existing Appendix F figures).

Figure width is the printed text width (460 pt = 6.39 in), so a 10 pt font prints at 10 pt.
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

WIDE = 6.39           # inches, printed text width
BLUE = "#4477AA"      # extensor cell, solid
RED = "#CC6677"       # flexor cell, dashed
GREEN = "#228833"     # command to a motor layer
BLACK = "#222222"     # reference
GRAY = "#9A9A9A"      # baseline behind an intervention
SOLID, DASHED, DOTTED, DASHDOT = "-", (0, (5, 2)), (0, (1, 1.2)), (0, (6, 2, 1, 2))


def setup():
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
        "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.major.size": 3, "ytick.major.size": 3,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "legend.frameon": False, "axes.unicode_minus": True,
    })


def letters(fig, first_axes):
    """Bold (A), (B), ... in the left margin of each row, centred just above the plot-box top."""
    for ch, ax in zip("ABCDEFGHIJ", first_axes):
        p = ax.get_position()
        fig.text(0.012, p.y1 + 0.004, "(%s)" % ch, ha="left", va="center", fontsize=11, fontweight="bold")


def save(fig, stem, out_dir, png_zoom=2.0):
    import matplotlib.pyplot as plt
    fig.canvas.draw()
    r = fig.bbox
    for tx in fig.texts:
        b = tx.get_window_extent()
        if b.x1 > r.x1 + 0.5 or b.x0 < r.x0 - 0.5 or b.y1 > r.y1 + 0.5 or b.y0 < r.y0 - 0.5:
            raise SystemExit("text runs off the figure edge in %s: %r" % (stem, tx.get_text()))
    small = sorted({round(tx.get_fontsize(), 1) for tx in fig.findobj(matplotlib.text.Text)})
    print("%s: figure %.2f x %.2f in; header text inside the figure; smallest font %.1f pt (ticks and labels)" % (stem, fig.get_figwidth(), fig.get_figheight(), small[0]))
    fig.savefig(str(out_dir / (stem + ".pdf")))
    fig.savefig(str(out_dir / (stem + ".png")), dpi=int(72 * png_zoom))
    plt.close(fig)
