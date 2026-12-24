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

  d <- read.delim(file.path(plot_dir, "country_ARG_n_ge_10.txt"),
                  encoding = "UTF-8", quote = "", comment.char = "",
                  stringsAsFactors = FALSE)
  d <- d[d$n >= 10L, , drop = FALSE]

  region_colours <- c(
    "Africa"                   = "\u00236CBF84",
    "Oceania"                  = "\u0023B38BCB",
    "South America"            = "\u0023F6A6B2",
    "Asia"                     = "\u0023F3A64A",
    "Europe"                   = "\u0023999999",
    "North America"            = "\u00236EC5C1",
    "This Study"               = "\u0023E15759",
    "China mainland/HK/Taiwan" = "\u0023E9C95B"
  )
  stopifnot(nrow(d) > 0, !anyDuplicated(d$country),
            all(d$region %in% names(region_colours)),
            all(is.finite(d$mean_copies_per_cell)), all(is.finite(d$sem)), all(d$sem >= 0))

  d <- d[order(-d$mean_copies_per_cell, d$country), ]
  d$region <- factor(d$region, levels = names(region_colours))
  labels <- sprintf("%s (n=%d)", d$country, d$n)
  d$country_label <- factor(labels, levels = labels)

  y_cap <- 12
  d$bar_height <- pmin(d$mean_copies_per_cell, y_cap)
  d$error_low  <- pmin(y_cap, pmax(0, d$mean_copies_per_cell - d$sem))
  d$error_high <- pmin(y_cap, d$mean_copies_per_cell + d$sem)
  d$mean_label <- sprintf("%.2f", d$mean_copies_per_cell)
  d$label_y <- ifelse(d$error_high >= 0.95 * y_cap,
                      0.965 * y_cap, d$error_high + 0.025 * y_cap)

  p <- ggplot(d, aes(country_label, bar_height, fill = region)) +
    geom_col(width = 0.78, colour = NA) +
    geom_errorbar(aes(ymin = error_low, ymax = error_high),
                  width = 0.18, linewidth = 0.45, colour = "black") +
    geom_text(aes(y = label_y, label = mean_label), size = 2.6,
              angle = 90, hjust = 0, vjust = 0.5, colour = "black") +
    scale_fill_manual(values = region_colours, drop = TRUE, name = "Region") +
    labs(x = NULL, y = "Mean copies per cell \u00b1 SEM") +
    scale_y_continuous(breaks = seq(0, y_cap, by = 2),
                       expand = expansion(mult = c(0.02, 0.02))) +
    coord_cartesian(ylim = c(0, y_cap), clip = "on") +
    theme_classic(base_size = 12) +
    theme(
      text = element_text(face = "plain"),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.65),
      axis.line = element_blank(),
      axis.title.y = element_text(size = 14, face = "plain", colour = "black",
                                  margin = margin(r = 10)),
      axis.text.x = element_text(size = 8.5, face = "plain", colour = "black",
                                 angle = 60, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 12, face = "plain", colour = "black"),
      axis.ticks = element_line(colour = "black", linewidth = 0.42),
      panel.grid = element_blank(),
      legend.position = "right",
      plot.margin = margin(16, 18, 22, 16)
    )

  ggsave(file.path(plot_dir, "country_ARG_n_ge_10.pdf"), plot = p,
         width = 16, height = 4.8, units = "in")
  ggsave(file.path(plot_dir, "country_ARG_n_ge_10.png"), plot = p,
         width = 16, height = 4.8, units = "in", dpi = 600)
  if (interactive()) print(p)
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
