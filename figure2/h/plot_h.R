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

  settings <- c("Hospital", "WWTP", "Community", "Wet market")
  site_col <- setNames(c("\u0023E06C75", "\u00234E79A7", "\u00236EC5C1", "\u0023E9C95B"), settings)

  panel_h <- function() {
      d <- as.data.frame(readr::read_csv(file.path(root, "..", "input", "h/Fig2h.csv"), show_col_types = FALSE))
      months <- seq(as.Date("2024-11-01"), as.Date("2025-12-01"), by = "month")
      genes <- c("VIM-1", "KPC-2", "NDM-10", "IMP-1", "vanYM", "mcr-3.1", "tet(X3)", "optrA")
      d$Month <- match(d$YearMonth, format(months, "%Y-%m"))
      d$Gene <- factor(d$Gene, levels = genes)
      d$Setting <- factor(d$Setting, levels = settings)
      stopifnot(!anyNA(d[c("Gene", "Setting", "Month", "Mean_copies_per_cell")]),
                all(table(d$Gene, d$Setting, d$Month) == 1L),
                all(d$Mean_copies_per_cell >= 0))

      curves <- do.call(rbind, lapply(split(d, list(d$Gene, d$Setting)), function(z) {
        z <- z[order(z$Month), ]
        line <- stats::spline(z$Month, z$Mean_copies_per_cell, n = 200, method = "fmm")
        data.frame(Gene = z$Gene[1L], Setting = z$Setting[1L],
                   Month = line$x, Abundance = pmax(0, line$y))
      }))
      gene_titles <- data.frame(
        Gene = factor(genes, levels = genes),
        label = c(sprintf('italic(bla)[italic("%s")]', genes[1:4]),
                  sprintf('italic("%s")', genes[5:8]))
      )
      month_labels <- month.abb[as.integer(format(months, "%m"))]
      ggplot(curves, aes(Month, Abundance, group = Setting)) +
        geom_ribbon(aes(ymin = 0, ymax = Abundance, fill = Setting), alpha = .1,
                    colour = NA, show.legend = FALSE) +
        geom_line(aes(colour = Setting), linewidth = .77, alpha = .85, lineend = "round") +
        geom_point(data = d, aes(y = Mean_copies_per_cell, colour = Setting),
                   size = .52, alpha = .45, show.legend = FALSE) +
        geom_text(data = gene_titles, aes(x = 7.5, y = Inf, label = label),
                  inherit.aes = FALSE, parse = TRUE, vjust = 1.5, size = 3.7) +
        facet_wrap(~Gene, scales = "free_y", ncol = 4) +
        scale_colour_manual("Setting", values = site_col, breaks = settings,
                            labels = c("Hospital", "WWTP", "Community", "Wet Market")) +
        scale_fill_manual(values = site_col) +
        scale_x_continuous(breaks = 1:14, labels = month_labels,
                           expand = expansion(mult = c(.012, .012))) +
        scale_y_continuous(labels = scales::label_scientific(digits = 2),
                           expand = expansion(mult = c(.018, .06))) +
        labs(x = NULL, y = "Mean abundance (copies/cell)") +
        theme_bw(base_size = 11) +
        theme(panel.grid = element_blank(), strip.text = element_blank(),
              strip.background = element_blank(), legend.position = "top",
              panel.spacing = grid::unit(.19, "in"),
              axis.text = element_text(colour = "black"),
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5),
              plot.margin = margin(1, 6, 2, 4))
    }

  root <- figure_dir
  p <- panel_h() + labs(caption = "November 2024 to December 2025", tag = "h")
  target <- file.path(root, "Fig2h_from_CSV.pdf")
  ggsave(target, plot = p, width = 16, height = 6.6, device = grDevices::cairo_pdf)

})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
