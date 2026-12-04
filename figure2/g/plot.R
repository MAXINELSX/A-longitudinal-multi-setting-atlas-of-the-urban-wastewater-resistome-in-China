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

  plot_dir <- figure_dir

  d <- readr::read_csv(file.path(plot_dir, "..", "input", "g/Fig2g.csv"), show_col_types = FALSE)
  settings <- c("Hospital", "WWTP", "Community", "Wet market")
  markers <- c("tet(X)", "mcr", "VIM", "van", "Linezolid", "IMP", "NDM", "KPC", "OXA-48")
  d$Setting <- factor(d$Setting, levels = settings)
  d$Marker_group <- factor(d$Marker_group, levels = rev(markers))
  stopifnot(nrow(d) == 36, all(d$Total_samples > 0),
            all(abs(d$Detection_fraction - d$Detected_samples / d$Total_samples) < 1e-12))

  d$Detection_fraction <- d$Detected_samples / d$Total_samples
  d$Display_label <- sprintf("%.1f", d$Detection_fraction)

  p <- ggplot(d, aes(Setting, Marker_group)) +
    geom_point(aes(size = Detection_fraction, fill = Detection_fraction),
               shape = 21, colour = "white", stroke = .3) +
    geom_text(aes(label = Display_label), size = 2.85) +
    scale_y_discrete(position = "right") +
    scale_size_area(max_size = 12.5, limits = c(0, 1), guide = "none") +
    scale_fill_gradientn(colours = c("\u0023F4F8FB", "\u0023BBD3E5", "\u00237695B6", "\u0023E7B8C2", "\u0023E06C75"),
                         limits = c(0, 1), breaks = seq(0, 1, .2),
                         labels = function(x) sprintf("%.1f", x),
                         name = "Detection fraction") +
    coord_fixed() +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), axis.text = element_text(colour = "black"),
          axis.text.x = element_text(angle = 28, hjust = 1), legend.position = "bottom") +
    guides(fill = guide_colourbar(title.position = "top", title.hjust = .5,
                                  barwidth = grid::unit(32, "mm"), barheight = grid::unit(2.5, "mm")))
  ggsave(file.path(plot_dir, "Fig2g.pdf"), p, width = 3.75, height = 5.8, device = grDevices::cairo_pdf, bg = "white")
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
