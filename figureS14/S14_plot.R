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

  root <- figure_dir
  dat <- read.csv(file.path(root, "S14_input.csv"), check.names = FALSE,
                  stringsAsFactors = FALSE, encoding = "UTF-8")

  marker_order <- c("tet(X)", "mcr", "blaVIM", "van", "linezolid resistance",
                    "blaIMP", "blaNDM", "blaKPC", "blaOXA", "Total ARGs", "Tier I ARGs")
  city_order <- c("BJ", "CQ", "GY", "GZ", "HF", "HR", "NJ", "SZ", "XA", "XM", "ZB")
  source_order <- c("Community", "Hospital", "Wet market")
  source_colors <- c("Community" = "\u00236EC5C1", "Hospital" = "\u0023E06C75", "Wet market" = "\u0023E9C95B")
  strip_labels <- c(
    "tet(X)" = "italic(tetX)", "mcr" = "italic(mcr)", "blaVIM" = "italic(bla)[VIM]",
    "van" = "italic(van)", "linezolid resistance" = "italic(linezolid)",
    "blaIMP" = "italic(bla)[IMP]", "blaNDM" = "italic(bla)[NDM]",
    "blaKPC" = "italic(bla)[KPC]", "blaOXA" = "italic(bla)[OXA]",
    "Total ARGs" = "'Total ARGs'", "Tier I ARGs" = "'Tier I ARGs'")

  required <- c("Marker_Label", "City", "Source_Setting", "Normalized_NNLS_Coefficient",
                "Percent", "fit_bray", "fit_r2", "fit_quality")
  stopifnot(all(required %in% names(dat)), nrow(dat) == 363L,
            !anyNA(dat[, required]),
            setequal(dat$Marker_Label, marker_order), setequal(dat$City, city_order),
            setequal(dat$Source_Setting, source_order),
            !anyDuplicated(dat[c("Marker_Label", "City", "Source_Setting")]),
            all(dat$Normalized_NNLS_Coefficient >= 0 & dat$Normalized_NNLS_Coefficient <= 1),
            max(abs(dat$Percent - 100 * dat$Normalized_NNLS_Coefficient)) < 1e-9)

  fit_key <- interaction(dat$Marker_Label, dat$City, drop = TRUE)
  stopifnot(all(table(fit_key) == 3L),
            max(abs(tapply(dat$Normalized_NNLS_Coefficient, fit_key, sum) - 1)) < 1e-10,
            all(tapply(dat$fit_r2, fit_key, function(x) length(unique(x))) == 1L),
            all(tapply(dat$fit_bray, fit_key, function(x) length(unique(x))) == 1L))

  dat$Source_Setting <- factor(dat$Source_Setting, levels = source_order)
  dat$x <- match(dat$City, city_order)
  fits <- dat[!duplicated(dat[c("Marker_Label", "City")]),
               c("Marker_Label", "City", "x", "fit_r2", "fit_bray")]
  stopifnot(nrow(fits) == 121L, sum(fits$fit_r2 < 0) == 32L)

  plot_one <- function(marker, index) {
    d <- dat[dat$Marker_Label == marker, ]
    bad <- fits[fits$Marker_Label == marker & fits$fit_r2 < 0, ]
    show_y <- index %% 3L == 1L
    show_x <- index >= 7L
    p <- ggplot(d, aes(x = x, y = Normalized_NNLS_Coefficient, fill = Source_Setting)) +
      geom_col(width = .74, colour = NA) +

      geom_rect(data = bad, aes(xmin = x - .34, xmax = x + .34, ymin = .005, ymax = .995),
                inherit.aes = FALSE, fill = "\u0023595959", alpha = .18, colour = NA) +
      geom_segment(data = bad, aes(x = x - .31, xend = x + .31, y = .005, yend = .995),
                   inherit.aes = FALSE, colour = "\u0023454545", linewidth = .40) +
      geom_segment(data = bad, aes(x = x - .31, xend = x + .31, y = .995, yend = .005),
                   inherit.aes = FALSE, colour = "\u0023454545", linewidth = .40) +
      facet_wrap(~ Marker_Label, labeller = as_labeller(strip_labels, label_parsed)) +
      scale_x_continuous(breaks = seq_along(city_order), labels = city_order,
                         limits = c(.4, 11.6), expand = c(0, 0)) +
      scale_y_continuous(breaks = seq(0, 1, .25), labels = c("0%", "25%", "50%", "75%", "100%"),
                         expand = c(0, 0)) +

      coord_cartesian(ylim = c(0, 1), expand = FALSE) +
      scale_fill_manual(values = source_colors, breaks = source_order, drop = FALSE,
                         name = "Source setting") +
      labs(x = NULL, y = if (show_y) "Normalized NNLS source-profile resemblance (%)" else NULL) +
      theme_bw(base_size = 10, base_family = "Arial") +
      theme(panel.grid = element_blank(),
            panel.border = element_rect(colour = "black", linewidth = .45),
            strip.background = element_rect(fill = "white", colour = "black", linewidth = .45),
            strip.text = element_text(size = 10, margin = margin(3, 0, 3, 0)),
            axis.text = element_text(colour = "\u0023444444", size = 9),
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            axis.title.y = element_text(size = 11, margin = margin(r = 5)),
            axis.ticks = element_line(colour = "\u0023555555", linewidth = .3),
            axis.ticks.length = grid::unit(2, "pt"),
            plot.margin = margin(3, 3, 3, 3),
            legend.title = element_text(size = 11, face = "bold"),
            legend.text = element_text(size = 9),
            legend.key.height = grid::unit(15, "pt"),
            legend.key.width = grid::unit(15, "pt"),
            legend.margin = margin(2, 2, 2, 2))
    if (!show_y) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
    if (!show_x) p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    p
  }

  panels <- Map(plot_one, marker_order, seq_along(marker_order))
  for (p in panels) {
    built_bars <- ggplot_build(p)$data[[1]]
    stopifnot(nrow(built_bars) == 33L, all(is.finite(built_bars$ymin)),
              all(is.finite(built_bars$ymax)))
  }

  fig <- wrap_plots(c(panels, list(guide_area())), ncol = 3, nrow = 4,
                    widths = rep(1, 3), heights = rep(1, 4),
                    guides = "collect", axis_titles = "collect_y") &
    theme(legend.position = "right", legend.justification = "center")

  ggsave(file.path(root, "S14_reproduced.png"), fig, width = 11.2, height = 12.85,
         units = "in", dpi = 300, bg = "white")
  ggsave(file.path(root, "S14_reproduced.pdf"), fig, width = 11.2, height = 12.85,
         units = "in", device = cairo_pdf, bg = "white")
  ggsave(file.path(root, "S14_reproduced.svg"), fig, width = 11.2, height = 12.85,
         units = "in", device = grDevices::svg, bg = "white")

})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2", "patchwork")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
