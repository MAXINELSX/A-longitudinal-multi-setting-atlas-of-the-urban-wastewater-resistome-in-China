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

  pts <- read.csv(file.path(figure_dir, "Fig1d_rarefaction_300perm_SD.csv"))
  settings <- c(Hospital="\u0023E06C75", WWTP="\u00234E79A7", Community="\u00236EC5C1", "Wet Market"="\u0023E9C95B")
  cities <- c(BJ="\u00234E79A7", CQ="\u0023E06C75", GY="\u00236CBF84", GZ="\u00236EC5C1", HF="\u0023F3A64A",
              HK="\u0023E9C95B", HR="\u0023B38BCB", NJ="\u0023C08F5A", SZ="\u00238FD0C7", XA="\u0023F6A6B2",
              XM="\u00239AD97C", ZB="\u0023D8B4D8")

  axes <- labs(x = "Number of Samples", y = "Number of Subtypes")
  main <- ggplot(subset(pts, Panel == "setting"), aes(N, Subtypes, colour = Group)) +
    geom_ribbon(aes(ymin = Subtypes-SD, ymax = Subtypes+SD, fill = Group),
                colour = NA, alpha = .15) +
    geom_line(linetype = "dashed", lineend = "round", linewidth = .85) +
    scale_colour_manual(name = "Setting", values = settings, breaks = names(settings)) +
    scale_fill_manual(name = "Setting", values = settings, breaks = names(settings)) +
    scale_y_continuous(labels = scales::label_comma()) + axes +
    theme_classic(base_size = 15) +
    theme(legend.position = "inside", legend.position.inside = c(.105, .035),
          legend.justification = c(0, 0), legend.background = element_rect(fill="white", colour=NA))

  inset <- ggplot(subset(pts, Panel == "city"), aes(N, Subtypes, colour = Group)) +
    geom_line(linetype = "dashed", lineend = "round", linewidth = .48) +
    scale_colour_manual(name = "City", values = cities, breaks = names(cities)) +
    scale_y_continuous(labels = scales::label_comma()) + axes +
    theme_classic(base_size = 10) +
    theme(legend.position = "right", legend.key.height = grid::unit(.27, "cm"),
          legend.key.width = grid::unit(.50, "cm"), legend.text = element_text(size = 8),
          plot.background = element_rect(fill="white", colour=NA))

  figure <- cowplot::ggdraw(main) +
    cowplot::draw_plot(inset, x = .38, y = .12, width = .615, height = .69)
  ggsave(file.path(figure_dir, "Fig1d_rarefaction_300perm_SD.pdf"), figure, width = 8.2, height = 6.2,
         device = grDevices::cairo_pdf, bg = "white")
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
