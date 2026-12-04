base::evalq((function() {
  if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
    old_ctype <- Sys.getlocale("LC_CTYPE")
    suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8"))
    on.exit(suppressWarnings(Sys.setlocale("LC_CTYPE", old_ctype)), add = TRUE)
  }
  frames <- Filter(function(f) is.character(f$ofile) && length(f$ofile) == 1L, sys.frames())
  caller <- if (length(frames)) frames[[length(frames)]]
  script <- if (is.null(caller)) sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]) else caller$ofile
  if (!is.null(caller$owd) && !grepl("^([A-Za-z]:|[/\\\\]|~)", script))
    script <- file.path(caller$owd, script)
  figure_dir <- dirname(normalizePath(script, winslash = "/", mustWork = TRUE))

  required <- c("ggplot2", "patchwork")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Please install required packages: ", paste(missing, collapse = ", "))
  }

  base_dir <- figure_dir
  input_file <- file.path(base_dir, "S6_input.csv")

  d <- read.csv(input_file, stringsAsFactors = FALSE, na.strings = "NA",
                check.names = FALSE, fileEncoding = "UTF-8")
  families <- c("OXA", "KPC", "VIM", "NDM", "IMP")
  settings <- c("Hospital", "WWTP", "Community", "Wet Market")
  cities <- c("BJ", "CQ", "GY", "GZ", "HF", "HK", "HR", "NJ", "SZ", "XA", "XM", "ZB")

  palettes <- list(
    OXA = c(
      "OXA-10" = "\u00235F9EA0", "OXA-347" = "\u002372B77E", "OXA-1" = "\u00239FD58A",
      "OXA-464" = "\u002374C2B3", "OXA-209" = "\u0023E4CF62", "OXA-21" = "\u002375C0C1",
      "OXA-427" = "\u0023B7E0E5", "OXA-147" = "\u00239A84D6", "OXA-36" = "\u0023E39B76",
      "OXA-2" = "\u0023AFC7E8", "OXA-373" = "\u00239DBDE0", "OXA-45" = "\u00237FB8B5",
      "OXA-205" = "\u00234E79A7", "OXA-47" = "\u00238FB6E8", "OXA-256" = "\u0023B7D989",
      "OXA-142" = "\u00237E6BB5", "OXA-198" = "\u0023D6B97A", "OXA-275" = "\u0023E6BAC4",
      "OXA-85" = "\u0023D17C98", "OXA-727" = "\u00238BCB88", "OXA-665" = "\u0023B5658D",
      "Others" = "\u0023D0D0D0"
    ),
    KPC = c(
      "KPC-17" = "\u00238BCB88", "KPC-2" = "\u0023E6BAC4", "KPC-3" = "\u002374C2B3",
      "KPC-16" = "\u0023B7D989", "KPC-22" = "\u0023B5658D", "KPC-9" = "\u00237E6BB5",
      "KPC-14" = "\u00234E79A7", "KPC-13" = "\u0023E39B76", "KPC-5" = "\u00235F9EA0",
      "KPC-11" = "\u0023B7E0E5", "KPC-12" = "\u00237FB8B5", "KPC-4" = "\u0023AFC7E8",
      "KPC-7" = "\u0023D17C98", "KPC-24" = "\u0023D6B97A", "KPC-8" = "\u00238FB6E8",
      "Others" = "\u0023D0D0D0"
    ),
    VIM = c(
      "VIM-1" = "\u00234E79A7", "VIM-2" = "\u0023D6B97A", "VIM-26" = "\u00237FB8B5",
      "VIM-29" = "\u0023B7E0E5", "VIM-18" = "\u00237E6BB5", "VIM-4" = "\u0023E39B76",
      "VIM-20" = "\u002374C2B3", "VIM-14" = "\u0023E6BAC4", "vim-48" = "\u00238BCB88",
      "VIM-25" = "\u0023B5658D", "VIM-31" = "\u00238FB6E8", "VIM-30" = "\u0023D17C98",
      "VIM-7" = "\u0023AFC7E8", "VIM-37" = "\u0023B7D989", "Others" = "\u0023D0D0D0"
    ),
    NDM = c(
      "NDM-10" = "\u0023B7D989", "NDM-14" = "\u00234E79A7", "NDM-1" = "\u0023E6BAC4",
      "NDM-19" = "\u0023B7E0E5", "NDM-2" = "\u002374C2B3", "NDM-5" = "\u00238BCB88",
      "NDM-3" = "\u0023E39B76", "NDM-7" = "\u00238FB6E8", "NDM-15" = "\u00237E6BB5",
      "NDM-17" = "\u0023D6B97A", "NDM-6" = "\u00237FB8B5", "NDM-20" = "\u0023B5658D",
      "NDM-8" = "\u0023AFC7E8", "NDM-18" = "\u0023D17C98", "Others" = "\u0023D0D0D0"
    ),
    IMP = c(
      "IMP-19" = "\u0023B7D989", "IMP-1" = "\u0023E39B76", "IMP-42" = "\u00235F9EA0",
      "IMP-8" = "\u0023D17C98", "IMP-24" = "\u002372B77E", "IMP-4" = "\u00238FB6E8",
      "IMP-18" = "\u00239FD58A", "IMP-55" = "\u0023B7E0E5", "IMP-26" = "\u002374C2B3",
      "IMP-34" = "\u0023AFC7E8", "IMP-37" = "\u0023D6B97A", "IMP-25" = "\u00237FB8B5",
      "IMP-15" = "\u00238BCB88", "IMP-11" = "\u0023B5658D", "IMP-31" = "\u0023E6BAC4",
      "IMP-7" = "\u00237E6BB5", "IMP-48" = "\u00234E79A7", "Others" = "\u0023D0D0D0"
    )
  )

  stopifnot(identical(names(d), c("family", "setting", "city", "variant", "mean_abundance")))
  stopifnot(all(d$family %in% families), all(d$setting %in% settings), all(d$city %in% cities))
  stopifnot(is.numeric(d$mean_abundance), all(is.na(d$mean_abundance) |
             (is.finite(d$mean_abundance) & d$mean_abundance >= 0)))
  stopifnot(!anyDuplicated(d[c("family", "setting", "city", "variant")]))
  cell_key <- interaction(d$family, d$setting, d$city, drop = TRUE)
  stopifnot(nlevels(cell_key) == length(families) * length(settings) * length(cities))
  if (any(vapply(split(is.na(d$mean_abundance), cell_key),
                 function(x) any(x) && !all(x), logical(1)))) {
    stop("A city-setting-family cell cannot mix missing and observed values.")
  }

  gene_labels <- function(x) {
    text <- ifelse(x == "Others", "'Others'",
                   paste0("italic(bla)[italic('", toupper(x), "')]") )
    parse(text = text)
  }

  make_row <- function(family, tag) {
    x <- d[d$family == family, ]
    colors <- palettes[[family]]
    stopifnot(all(x$variant %in% names(colors)))
    x$setting <- factor(x$setting, levels = settings)
    x$city <- factor(x$city, levels = cities)
    x$variant <- factor(x$variant, levels = names(colors))

    na_cells <- unique(x[is.na(x$mean_abundance), c("setting", "city")])
    observed <- x[!is.na(x$mean_abundance), ]
    totals <- aggregate(mean_abundance ~ setting + city, observed, sum)
    maxima <- tapply(totals$mean_abundance, totals$setting, max)
    na_cells$label_y <- 0.025 * unname(maxima[as.character(na_cells$setting)])

    n <- length(colors)
    half <- ceiling(n / 2)
    idx <- as.vector(rbind(seq_len(half), seq_len(half) + half))
    legend_breaks <- names(colors)[idx[idx <= n]]

    ggplot2::ggplot(observed, ggplot2::aes(city, mean_abundance, fill = variant)) +
      ggplot2::geom_col(width = 0.74, colour = NA) +
      ggplot2::geom_text(data = na_cells,
        ggplot2::aes(city, label_y, label = "NA"), inherit.aes = FALSE,
        angle = 90, hjust = 0, size = 2.1, colour = "black") +
      ggplot2::facet_wrap(~setting, ncol = 4, scales = "free_y", drop = FALSE) +
      ggplot2::scale_x_discrete(drop = FALSE) +
      ggplot2::scale_fill_manual(values = colors, limits = names(colors),
        breaks = legend_breaks, labels = gene_labels, drop = FALSE) +
      ggplot2::scale_y_continuous(
        labels = function(z) format(z, scientific = TRUE, digits = 2, trim = TRUE),
        expand = ggplot2::expansion(mult = c(0, 0.06))) +
      ggplot2::labs(x = NULL, y = "Mean abundance", fill = "Variant",
        title = bquote(italic(bla)[italic(.(family))]), tag = tag) +
      ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1, byrow = TRUE)) +
      ggplot2::theme_bw(base_size = 8, base_family = "sans") +
      ggplot2::theme(
        aspect.ratio = 1,
        panel.grid = ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(colour = "black", linewidth = 0.35),
        panel.spacing.x = grid::unit(6, "mm"),
        strip.background = ggplot2::element_rect(fill = "white", colour = "black", linewidth = 0.35),
        strip.text = ggplot2::element_text(size = 8.5, margin = ggplot2::margin(2, 0, 2, 0)),
        axis.text = ggplot2::element_text(colour = "black", size = 7),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
        axis.title.y = ggplot2::element_text(size = 9, margin = ggplot2::margin(r = 4)),
        axis.ticks = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(hjust = 0.5, size = 10, margin = ggplot2::margin(b = 4)),
        plot.title.position = "plot",
        plot.tag = ggplot2::element_text(size = 10),
        plot.margin = ggplot2::margin(3, 6, 3, 3),
        legend.position = "bottom",
        legend.title = ggplot2::element_text(size = 4.5, face = "bold"),
        legend.text = ggplot2::element_text(size = 4.5),
        legend.key.width = grid::unit(1.8, "mm"),
        legend.key.height = grid::unit(2.2, "mm"),
        legend.spacing.x = grid::unit(0.4, "mm"),
        legend.margin = ggplot2::margin(t = 3, b = 0),
        legend.box.margin = ggplot2::margin(0, 0, 0, 0)
      )
  }

  rows <- Map(make_row, families, letters[seq_along(families)])

  grobs <- lapply(rows, ggplot2::ggplotGrob)
  common_widths <- do.call(grid::unit.pmax, lapply(grobs, function(g) g$widths))
  grobs <- lapply(grobs, function(g) { g$widths <- common_widths; g })
  figure <- patchwork::wrap_plots(
    lapply(grobs, function(g) patchwork::wrap_elements(full = g)), ncol = 1)
  pdf_file <- file.path(base_dir, "Figure_S6.pdf")
  png_file <- file.path(base_dir, "Figure_S6.png")
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(pdf_file, figure, width = 11.7, height = 16, units = "in",
                 device = pdf_device, bg = "white", limitsize = FALSE)
  ggplot2::ggsave(png_file, figure, width = 11.7, height = 16, units = "in",
                 dpi = 300, bg = "white", limitsize = FALSE)

  if (interactive()) print(figure)
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
