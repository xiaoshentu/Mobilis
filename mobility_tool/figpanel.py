"""Multi-panel figures for papers (v1.86): put several result figures (PNG) into one figure with panel labels
(a), (b), … at a journal width (single column 8.5 cm, 1.5 column 11.4 cm, double column 17.8 cm), and save it as
PNG / TIFF (600 dpi) or PDF. Pure matplotlib, no Tk."""
import math

WIDTHS_CM = {"单栏 8.5 cm": 8.5, "1.5 栏 11.4 cm": 11.4, "双栏 17.8 cm": 17.8}


def grid_shape(n, cols=0):
    """(rows, cols) for n panels: cols given, else as square as possible with at most 3 columns."""
    if n <= 0:
        raise ValueError("没有选择图片")
    c = int(cols) if cols else min(3, math.ceil(math.sqrt(n)))
    c = max(1, min(c, n))
    return math.ceil(n / c), c


def panel_labels(n, style="(a)"):
    abc = "abcdefghijklmnopqrstuvwxyz"
    if n > len(abc):
        raise ValueError("最多 26 个分图")
    fmt = {"(a)": "({})", "a": "{}", "A": "{}", "a)": "{})"}.get(style, "({})")
    return [fmt.format(abc[i].upper() if style == "A" else abc[i]) for i in range(n)]


def compose(paths, out, width_cm=17.8, cols=0, labels="(a)", dpi=600, gap=0.02, fontsize=9):
    """Write the multi-panel figure; returns {"rows", "cols", "size_cm", "file"}. The height follows the aspect ratio
    of the images (each row as tall as its tallest image at the common column width)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt
    imgs = [mpimg.imread(str(p)) for p in paths]
    rows, ncol = grid_shape(len(imgs), cols)
    w_in = width_cm / 2.54
    cell_w = (1 - gap * (ncol - 1)) / ncol
    heights = []
    for r in range(rows):
        row = imgs[r * ncol:(r + 1) * ncol]
        heights.append(max(im.shape[0] / im.shape[1] for im in row) * cell_w * w_in)
    h_in = sum(heights) + gap * w_in * (rows - 1)
    fig = plt.figure(figsize=(w_in, h_in))
    names = panel_labels(len(imgs), labels) if labels else [""] * len(imgs)
    y = h_in
    for r in range(rows):
        y -= heights[r]
        for c in range(ncol):
            k = r * ncol + c
            if k >= len(imgs):
                break
            x = c * (cell_w + gap)
            ax = fig.add_axes([x, y / h_in, cell_w, heights[r] / h_in])
            ax.imshow(imgs[k])
            ax.set_axis_off()
            if names[k]:
                ax.text(0.0, 1.0, names[k], transform=ax.transAxes, ha="left", va="top", fontsize=fontsize,
                        fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.8))
        y -= gap * w_in
    fig.savefig(str(out), dpi=dpi)
    plt.close(fig)
    return {"rows": rows, "cols": ncol, "size_cm": (round(width_cm, 2), round(h_in * 2.54, 2)), "file": str(out)}
