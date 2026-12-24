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

  d <- readr::read_csv(file.path(figure_dir, "Fig1e_PC1_PC2.csv"), show_col_types = FALSE)
  stopifnot(nrow(d) == 2614, !anyDuplicated(d$Sample), all(is.finite(d$PC1)), all(is.finite(d$PC2)))

  city_colours <- c(BJ="\u00234E79A7", CQ="\u0023E06C75", GY="\u00236CBF84", GZ="\u00236EC5C1",
                    HF="\u0023F3A64A", HK="\u0023E9C95B", HR="\u0023B38BCB", NJ="\u0023C08F5A",
                    SZ="\u00238FD0C7", XA="\u0023F6A6B2", XM="\u00239AD97C", ZB="\u0023D8B4D8")
  site_shapes <- c(Hospital=17, WWTP=18, Community=16, "Wet Market"=15)

  p <- ggplot(d, aes(PC1, PC2, colour = City, shape = Setting)) +
    geom_point(size = 1.65, alpha = .85, stroke = 0) +
    scale_colour_manual("City", values = city_colours, breaks = names(city_colours)) +
    scale_shape_manual("Setting", values = site_shapes, breaks = names(site_shapes)) +
    coord_equal() +
    labs(x = "PCoA1 (20.4%)", y = "PCoA2 (14.2%)") +
    theme_classic(base_size = 12) +
    theme(legend.position.inside = c(.98, .02), legend.justification.inside = c(1, 0),
          legend.key.height = grid::unit(.42, "cm"),
          legend.key.width = grid::unit(.42, "cm")) +
    guides(colour = guide_legend(position = "top", nrow = 2, byrow = TRUE,
                                 override.aes = list(shape = 16, alpha = 1)),
           shape = guide_legend(position = "inside",
             override.aes = list(colour = "black", alpha = 1)))
  ggsave(file.path(figure_dir, "Fig1e_PCoA.pdf"), p, width = 5.9, height = 5.4, device = grDevices::cairo_pdf, bg = "white")
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
