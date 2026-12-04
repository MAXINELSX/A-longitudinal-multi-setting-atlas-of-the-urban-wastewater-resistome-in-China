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

  d <- read.csv(file.path(figure_dir, "..", "input", "a/input.csv"), check.names = FALSE)

  cols <- c(MLS = "\u002374C2B3", Aminoglycoside = "\u00234E79A7", Tetracycline = "\u0023E8D98F",
            Multidrug = "\u00237E6BB5", beta_lactam = "\u00237DA34D", Sulfonamide = "\u0023C8A24B",
            Others = "\u0023D0D0D0", Bacitracin = "\u0023D6B97A", Polymyxin = "\u002375C0C1",
            Chloramphenicol = "\u0023B5658D")
  cities <- c("SZ", "GZ", "XM", "GY", "HF", "XA", "CQ", "ZB", "HR", "NJ", "BJ", "HK")
  settings <- c("Hospital", "WWTP", "Community", "Wet Market")
  long <- cbind(d[rep(seq_len(nrow(d)), times = length(cols)), c("site", "city")],
                stack(d[names(cols)]))
  long$city <- factor(long$city, levels = cities)
  long$site <- factor(long$site, levels = settings)

  p <- ggplot(long, aes(city, values, fill = ind)) +
    geom_col(width = .75) +
    facet_wrap(~site, ncol = 2, scales = "free_x") +
    scale_fill_manual("ARG types", values = cols,
                      labels = function(x) sub("beta_lactam", "Beta-lactam", x)) +
    labs(x = NULL, y = "Mean abundance (copies/cell)") +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), strip.background = element_rect(fill = "white"),
          axis.text.x = element_text(angle = 60, hjust = 1), legend.position = "bottom")
  ggsave(file.path(figure_dir, "Fig2a.pdf"), p, width = 8.2, height = 5.8, device = grDevices::cairo_pdf)
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
