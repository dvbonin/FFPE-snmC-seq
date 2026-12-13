#!/usr/bin/env python3
"""
Shared font and export settings for the preprint figures (matplotlib side).

Text stays as text in the vector outputs, so labels can be moved and retyped in
Illustrator rather than arriving as glyph outlines:

  svg.fonttype = none text as <text> referencing the font by name, not paths

Arial is installed in ~/.fonts, so it is used directly; Nimbus Sans (Helvetica metrics,
system-wide) and DejaVu Sans are fallbacks in case a machine lacks it.

save_figure() writes the PNG for preview and the SVG for editing, the SVG via the
px -> pt patch below, because matplotlib emits
`font: 7px Arial`, a shorthand Illustrator misreads as the wrong size.
"""
import os
import re

import matplotlib

FONT_STACK = ["Arial", "Nimbus Sans", "DejaVu Sans"]

def apply_style():
    """Font and vector-text settings. Call once, before creating any figure."""
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": FONT_STACK,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def _patch_svg(text):
    """`font: [weight ]SIZEpx FAMILY` -> explicit font-size in pt plus font-family."""
    text = re.sub(r"font: (\d+) ([\d.]+)px (.+?)(;|\")",
                  lambda m: f"font-weight: {m.group(1)}; font-size: {m.group(2)}pt; "
                            f"font-family: {m.group(3).strip()}{m.group(4)}", text)
    return re.sub(r"font: ([\d.]+)px (.+?)(;|\")",
                  lambda m: f"font-size: {m.group(1)}pt; "
                            f"font-family: {m.group(2).strip()}{m.group(3)}", text)


def _figure_mode(fig):
    """Resize and strip furniture for a panel being regenerated for the assembled figure.

    SNMC_FIG_W/H give the canvas; SNMC_FIG_NOTITLE/NOLEGEND drop the title and legend the
    layout supplies itself. Text size is absolute pt and does not follow the canvas, so a
    canvas of target_box * (tick_pt / 6) lands the figure's 6 pt labels correctly once the
    panel is scaled into its slot. All unset: the figure is untouched.
    """
    w, h = os.environ.get("SNMC_FIG_W"), os.environ.get("SNMC_FIG_H")
    if w and h:
        fig.set_size_inches(float(w), float(h))
    # NOSUPTITLE drops only the figure-level title, for panels whose per-axes titles
    # the layout keeps (the metagene pair labelled Keratinocytes / Merkel Cell Carcinoma).
    if os.environ.get("SNMC_FIG_NOTITLE") or os.environ.get("SNMC_FIG_NOSUPTITLE"):
        if getattr(fig, "_suptitle", None) is not None:
            fig.suptitle("")
    if os.environ.get("SNMC_FIG_NOTITLE"):
        for ax in fig.axes:
            ax.set_title("")
    if os.environ.get("SNMC_FIG_NOLEGEND"):
        for lg in list(fig.legends):
            lg.remove()
        for ax in fig.axes:
            lg = ax.get_legend()
            if lg is not None:
                lg.remove()
    # A legend laid out for the script's own canvas can be wider than a narrow figure
    # slot, running off the edge. Rebuilding it with fewer columns wraps it instead.
    ncol = os.environ.get("SNMC_FIG_LEGEND_NCOL")
    if ncol:
        for ax in fig.axes:
            old = ax.get_legend()
            if old is None:
                continue
            handles, labels = ax.get_legend_handles_labels()
            if not handles:
                continue
            # Matplotlib fills a multi-column legend column by column, which puts entry 3
            # of 3 at the top right. Permute the entries so they read left to right, top
            # to bottom, leaving any short row at the bottom.
            n, c = len(handles), int(ncol)
            order = [i for j in range(c) for i in range(j, n, c)]
            # Centre it on the figure, not on the axes: the axes sit right of centre by
            # the width of the y labels, and a legend as wide as this one then hangs off
            # the right edge and into the next panel.
            from matplotlib.transforms import blended_transform_factory
            ax.legend([handles[i] for i in order], [labels[i] for i in order],
                      ncol=c, frameon=False, loc="upper center", columnspacing=1.0,
                      bbox_to_anchor=(0.5, -0.08),
                      bbox_transform=blended_transform_factory(fig.transFigure, ax.transAxes))
    # Side-by-side subplots each carrying the same x label overprint at narrow widths.
    # The assembled figure runs one shared label under the pair instead.
    if os.environ.get("SNMC_FIG_SHARED_XLABEL"):
        labels = [ax.get_xlabel() for ax in fig.axes if ax.get_xlabel()]
        if labels:
            for ax in fig.axes:
                ax.set_xlabel("")
            fig.supxlabel(labels[0])
    # One text size per panel, matching the assembled figure. Walking the Text artists
    # catches the sizes passed directly to ax.text()/annotate(), which rcParams cannot.
    uniform = os.environ.get("SNMC_FIG_UNIFORM_PT")
    if uniform:
        import matplotlib.text
        for t in fig.findobj(matplotlib.text.Text):
            t.set_fontsize(float(uniform))
    if w and h:
        # The size change invalidates the layout the script already computed.
        try:
            fig.tight_layout()
        except Exception:
            pass


def save_figure(fig, png_path, **kwargs):
    """PNG (preview) + SVG (editable)."""
    os.makedirs(os.path.dirname(png_path) or ".", exist_ok=True)
    _figure_mode(fig)
    fig.savefig(png_path, **kwargs)
    svg = png_path.replace(".png", ".svg")
    fig.savefig(svg, **kwargs)
    with open(svg, encoding="utf-8") as f:
        patched = _patch_svg(f.read())
    with open(svg, "w", encoding="utf-8") as f:
        f.write(patched)
    return png_path
