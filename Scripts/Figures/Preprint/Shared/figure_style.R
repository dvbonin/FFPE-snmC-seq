# Shared font and export settings for the preprint figures (ggplot2 side).
#
# Text stays as text in the vector outputs, so labels can be moved and retyped in
# Illustrator rather than arriving as glyph outlines. That needs specific devices:
#
#   svglite     writes <text> referencing the font by name. The cairo svg device
#               always converts glyphs to paths, which is what made the earlier
#               SVGs uneditable.
#
# Arial is installed in ~/.fonts. FIGURE_FONT is the single place to change it.

FIGURE_FONT <- "Arial"

# svglite keeps its base fill/stroke in a CSS class block and the per-element colours in
# `style` attributes. Affinity parses neither reliably: it ignores the stylesheet, and it
# lets presentation attributes win over `style` (backwards from the spec). So rewrite each
# shape's effective style as presentation attributes -- class-block defaults overridden by
# that element's own declarations. The `style` attribute is left in place, so renderers
# that follow the spec see exactly what they saw before.
SVG_BASE <- c(fill = "none", stroke = "#000000", "stroke-linecap" = "round",
              "stroke-linejoin" = "round", "stroke-miterlimit" = "10.00")
SVG_SHAPES <- "<(line|polyline|polygon|path|rect|circle)\\b[^>]*>"

# Text is deliberately excluded: it has no presentation attributes of its own, so Affinity
# already falls through to its `style` and renders the right font and size.
svg_attrs_from_style <- function(tag) {
  props <- SVG_BASE
  if (grepl("style='", tag, fixed = TRUE)) {
    decl <- trimws(strsplit(sub(".*style='([^']*)'.*", "\\1", tag), ";")[[1]])
    decl <- decl[nzchar(decl)]
    props[trimws(sub(":.*", "", decl))] <- trimws(sub("^[^:]*:", "", decl))
  }
  sub("^<([a-z]+)", paste0("<\\1 ", paste0(names(props), "='", props, "'", collapse = " ")), tag)
}

inline_svg_defaults <- function(svg_path) {
  txt <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
  hits <- gregexpr(SVG_SHAPES, txt)
  regmatches(txt, hits) <- list(vapply(regmatches(txt, hits)[[1]],
                                       svg_attrs_from_style, character(1)))
  writeLines(txt, svg_path)
}

# PNG for preview, SVG for editing. Pass svg = FALSE
# for a panel whose vector form is too dense to be useful (PubSeq: ~240 MB).
# Figure mode: when a panel is being regenerated to drop straight into the assembled
# preprint figure, SNMC_FIG_W/H give the canvas it should be drawn on and
# SNMC_FIG_NOTITLE/NOLEGEND strip the furniture the layout supplies itself. Text size is
# absolute pt and does not follow the canvas, so drawing the panel on a canvas sized
# target_box * (tick_pt / 6) makes the figure's 6 pt labels come out right once the panel
# is scaled into its slot -- no theme or geom_text surgery needed. Unset: nothing changes.
fig_env_num <- function(key, default) {
  v <- Sys.getenv(key)
  if (nzchar(v)) as.numeric(v) else default
}

fig_env_set <- function(key) nzchar(Sys.getenv(key))

# patchwork composes several plots, where `+` would reach only the last one.
fig_apply <- function(p, x) if (inherits(p, "patchwork")) p & x else p + x

save_figure <- function(plot, png_path, width, height, dpi = 150, svg = TRUE, ...) {
  dir.create(dirname(png_path), recursive = TRUE, showWarnings = FALSE)
  width <- fig_env_num("SNMC_FIG_W", width)
  height <- fig_env_num("SNMC_FIG_H", height)
  if (fig_env_set("SNMC_FIG_NOTITLE")) {
    plot <- fig_apply(plot, ggplot2::labs(title = NULL, subtitle = NULL))
  }
  if (fig_env_set("SNMC_FIG_NOLEGEND")) {
    plot <- fig_apply(plot, ggplot2::theme(legend.position = "none"))
  }
  # The assembled figure runs one text size per panel -- ticks, axis titles, legend
  # entries and plot title all alike. theme_bw's rel() hierarchy has to be collapsed
  # explicitly, element by element, or the inherited sizes survive.
  # A patchwork where every sub-plot carries its own legend spends that width once per
  # sub-plot. Collecting the guides gathers them into a single block, so the plots keep
  # the room instead -- the difference between a squeezed grid and the original's squares.
  if (fig_env_set("SNMC_FIG_COLLECT_GUIDES") && inherits(plot, "patchwork")) {
    plot <- plot + patchwork::plot_layout(guides = "collect")
  }
  # Where a sub-plot title already names the variable, the legend repeating it costs
  # width twice over -- "Mean Methylation" as a legend title is ~48 pt on its own.
  if (fig_env_set("SNMC_FIG_NO_LEGEND_TITLE")) {
    plot <- fig_apply(plot, ggplot2::theme(legend.title = ggplot2::element_blank()))
  }
  # Where two sub-panels sit side by side on the same scale, the assembled figure carries
  # the y axis once -- Fig 1b's "CpGs per Cell Type" shares the scale of "per Cell Count"
  # beside it, so its own axis was cut.
  if (fig_env_set("SNMC_FIG_NO_Y_AXIS")) {
    plot <- fig_apply(plot, ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank()))
  }
  # The UMAP grid in the assembled figure keeps its UMAP1/UMAP2 titles but drops the
  # tick numbers, which on six small plots cost more width than they inform.
  if (fig_env_set("SNMC_FIG_NO_AXIS_TEXT")) {
    plot <- fig_apply(plot, ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank()))
  }
  # Rotating the y axis text costs its line height instead of its full length. The
  # assembled figure does this on the heatmaps: "Pseudobulk" takes ~14 pt upright
  # against ~33 pt flat, and that difference is the matrix's to use.
  ya <- Sys.getenv("SNMC_FIG_YTEXT_ANGLE")
  if (nzchar(ya)) {
    plot <- fig_apply(plot, ggplot2::theme(
      axis.text.y = ggplot2::element_text(angle = as.numeric(ya), hjust = 0.5, vjust = 0.5)))
  }
  # Key size in pt. Six collected legends stacked in one column run taller than the slot
  # at the default key size; shrinking the keys and their spacing brings them inside.
  lk <- Sys.getenv("SNMC_FIG_LEGEND_KEY")
  if (nzchar(lk)) {
    v <- as.numeric(lk)
    plot <- fig_apply(plot, ggplot2::theme(
      legend.key.size = grid::unit(v, "pt"),
      legend.spacing.y = grid::unit(v / 3, "pt"),
      legend.margin = ggplot2::margin(1, 1, 1, 1),
      # ggplot pads the legend box generously; on six small plots that padding is
      # most of the width the UMAPs are missing.
      legend.box.spacing = grid::unit(2, "pt"),
      legend.box.margin = ggplot2::margin(0, 0, 0, 0),
      legend.justification = "left"))
  }
  # "<width>,<height>" in pt. A default colourbar is generous; in a small slot it costs
  # the matrix more room than it is worth.
  cb <- Sys.getenv("SNMC_FIG_COLOURBAR")
  if (nzchar(cb)) {
    v <- as.numeric(strsplit(cb, ",")[[1]])
    plot <- fig_apply(plot, ggplot2::guides(fill = ggplot2::guide_colourbar(
      barwidth = grid::unit(v[1], "pt"), barheight = grid::unit(v[2], "pt"))))
  }
  # A panel's own title can be wider than the slot it occupies, where it would be cut
  # off; SNMC_FIG_TITLE substitutes the shorter wording the assembled figure uses.
  tt <- Sys.getenv("SNMC_FIG_TITLE")
  if (nzchar(tt)) {
    plot <- fig_apply(plot, ggplot2::labs(title = tt))
  }
  # A right-hand legend costs width the narrow slots cannot spare -- the heatmap's
  # colourbar alone takes about a quarter of it. Moving it below frees the full width
  # for the matrix, which is how the assembled figure has it.
  pos <- Sys.getenv("SNMC_FIG_LEGEND_POS")
  if (nzchar(pos)) {
    plot <- fig_apply(plot, ggplot2::theme(legend.position = pos,
                                           legend.direction = if (pos %in% c("bottom", "top"))
                                             "horizontal" else "vertical"))
  }
  u <- Sys.getenv("SNMC_FIG_UNIFORM_PT")
  if (nzchar(u)) {
    u <- as.numeric(u)
    plot <- fig_apply(plot, ggplot2::theme(
      text = ggplot2::element_text(size = u),
      axis.text = ggplot2::element_text(size = u),
      axis.title = ggplot2::element_text(size = u),
      legend.text = ggplot2::element_text(size = u),
      legend.title = ggplot2::element_text(size = u),
      strip.text = ggplot2::element_text(size = u),
      plot.title = ggplot2::element_text(size = u),
      plot.subtitle = ggplot2::element_text(size = u)))
  }
  ggplot2::ggsave(png_path, plot, width = width, height = height, dpi = dpi, ...)
  if (svg) {
    svg_path <- sub("\\.png$", ".svg", png_path)
    ggplot2::ggsave(svg_path, plot, width = width, height = height,
                    # fix_text_size = FALSE: svglite otherwise pins each string's
                    # textLength, which makes Illustrator squeeze edited labels back to
                    # the original width instead of letting them reflow.
                    device = function(filename, ...) svglite::svglite(filename, fix_text_size = FALSE, ...),
                    ...)
    inline_svg_defaults(svg_path)
  }
  invisible(png_path)
}
