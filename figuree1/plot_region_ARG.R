# Extended Data Fig. 1a. Run with Rscript or source() from any directory.
# Panel b is reproduced separately by plot_country_ARG_n_ge_10.R.
local({
  frames <- Filter(function(f) is.character(f$ofile) && length(f$ofile) == 1L, sys.frames())
  filename <- if (length(frames)) frames[[length(frames)]]$ofile else
    sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
  folder <- if (is.na(filename) || !file.exists(filename)) getwd() else
    dirname(normalizePath(filename, mustWork = TRUE))
  samples <- read.delim(file.path(folder, "region_ARG.tsv"), stringsAsFactors = FALSE)
  labels <- read.delim(file.path(folder, "region_ARG_labels.tsv"), stringsAsFactors = FALSE)
  palette <- c("Africa" = "#6CBF84", "Oceania" = "#B38BCB",
               "South America" = "#F6A6B2", "Asia" = "#F3A64A",
               "Europe" = "#999999", "North America" = "#6EC5C1",
               "This Study" = "#E15759", "Hong Kong" = "#E9C95B")
  # x_offset preserves horizontal jitter from the original vector artwork.
  # It carries no quantitative information. Values above the axis limit
  # remain in all summaries and in the density and boxplot calculations.
  samples$x <- match(samples$region, labels$region)
  stopifnot(!anyNA(samples), all(is.finite(samples$copies_per_cell)),
            identical(names(palette), labels$region), all(labels$n == tabulate(samples$x)),
            all(samples$x_offset > -.231 & samples$x_offset < -.109))
  labels$x <- seq_len(nrow(labels))
  samples$region <- factor(samples$region, levels = labels$region)
  # The letters are the published grouping from BH-adjusted Dunn comparisons.
  labels$mean_label <- sprintf("%.2f", vapply(labels$region, function(region)
    mean(samples$copies_per_cell[samples$region == region]), numeric(1)))

  half_violin <- ggplot2::ggproto("RightHalfViolin", ggplot2::GeomViolin,
    draw_group = function(data, panel_scales, coord, ...) {
      data <- data[order(data$y), ]
      right <- data
      right$x <- data$x + data$violinwidth * 0.31
      poly <- rbind(right, data[rev(seq_len(nrow(data))), ], right[1, ])
      ggplot2::GeomPolygon$draw_panel(poly, panel_scales, coord)
    }
  )
  p <- ggplot2::ggplot(samples, ggplot2::aes(x = x, y = copies_per_cell,
                                           group = region, colour = region)) +
    ggplot2::layer(mapping = ggplot2::aes(fill = region), stat = "ydensity",
      geom = half_violin, position = "identity", show.legend = FALSE,
      params = list(width = .62, trim = FALSE, scale = "area", alpha = .82,
                    colour = NA, na.rm = FALSE)) +
    ggplot2::geom_point(ggplot2::aes(x = x + x_offset), alpha = .18,
                        size = .9, shape = 16, stroke = 0) +
    ggplot2::geom_boxplot(width = .082, outlier.shape = NA, linewidth = .6,
                          fill = "white") +
    ggplot2::stat_summary(fun = stats::median, geom = "crossbar", width = .06,
                          linewidth = .6) +
    ggplot2::geom_text(data = labels, ggplot2::aes(y = 9.25, label = mean_label),
                       size = 3.05, vjust = 0) +
    ggplot2::geom_text(data = labels, ggplot2::aes(y = 9.65, label = letters),
                       size = 4.2, vjust = 0) +
    ggplot2::scale_fill_manual(values = palette) +
    ggplot2::scale_colour_manual(values = palette) +
    ggplot2::scale_x_continuous(breaks = labels$x, labels = labels$region,
      limits = c(.77, 8.31), expand = ggplot2::expansion(mult = c(.10,.12))) +
    ggplot2::scale_y_continuous(breaks = seq(0,10,2),
      expand = ggplot2::expansion(mult = c(.02,.02))) +
    ggplot2::labs(x = NULL, y = "Copies per cell") +
    ggplot2::coord_cartesian(ylim = c(0, 10), clip = "off") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = .65),
      axis.line = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_text(size = 14, colour = "black", margin = ggplot2::margin(r = 10)),
      axis.text.x = ggplot2::element_text(angle = 25, hjust = 1, vjust = 1, size = 13,
        colour = "black", margin = ggplot2::margin(t = 10)),
      axis.text.y = ggplot2::element_text(size = 13, colour = "black", margin = ggplot2::margin(r = 4)),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = .42),
      axis.ticks.length = grid::unit(.13, "cm"), legend.position = "none",
      plot.margin = ggplot2::margin(16,20,22,16))
  ggplot2::ggsave(file.path(folder, "region_ARG.pdf"), p, width = 4, height = 3.5, units = "in")
  ggplot2::ggsave(file.path(folder, "region_ARG.png"), p, width = 4, height = 3.5,
                  units = "in", dpi = 600)
  invisible(p)
})
