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
  previous_locale <- Sys.getlocale("LC_CTYPE")
  on.exit(if (Sys.getlocale("LC_CTYPE") != previous_locale) suppressWarnings(Sys.setlocale("LC_CTYPE", previous_locale)), add = TRUE, after = FALSE)

  if (.Platform$OS.type == "windows") invisible(try(Sys.setlocale("LC_CTYPE", ".UTF-8"), silent = TRUE))

  required <- c("ggplot2", "patchwork")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))

  base_dir <- figure_dir
  d <- read.csv(file.path(base_dir, "FigS13_minimal_data.csv"), check.names = FALSE)
  needed <- c("panel", "predictor", "lag_days", "estimate", "ci_low", "ci_high", "significant")
  stopifnot(all(needed %in% names(d)), nrow(d) == 176L,
            !anyDuplicated(d[c("panel", "predictor", "lag_days")]),
            all(d$significant %in% 0:1), all(d$lag_days %in% c(0, 30, 60, 90)),
            all(is.finite(as.matrix(d[c("estimate", "ci_low", "ci_high")]))),
            all(d$ci_low <= d$estimate & d$estimate <= d$ci_high))

  font_family <- "sans"
  figure_width <- 9.2
  figure_height <- 11.8
  trend_colours <- c(Positive = "\u0023CA7579", Negative = "\u00234E79A7", `Not significant` = "\u00238A8A8A")
  class_colours <- c(
    "Context factors" = "\u0023CA7B69", "Population migration" = "\u00236F95B8",
    "Air pollution" = "\u00238F9EAA", "Digital prescriptions" = "\u0023B494C8",
    "Meteorological factors" = "\u0023AFCB86", "Physicochemical parameters" = "\u0023C2A665"
  )
  network_order <- c("Sulfonamide", "Peptide", "Antihistamine", "PM10", "Air temperature",
                     "Quinolone", "Other antibiotics", "Non NSAIDs", "PM2.5", "Precipitation")
  wwtp_order <- c(network_order[1:5], "NH3-N", network_order[6:10], "TSS")
  panel_order <- list(a = network_order, b = network_order, c = wwtp_order, d = wwtp_order)
  title_class <- function(x) {
    if (x %in% c("PM10", "PM2.5")) return("Air pollution")
    if (x %in% c("Air temperature", "Precipitation")) return("Meteorological factors")
    if (x %in% c("NH3-N", "TSS")) return("Physicochemical parameters")
    "Digital prescriptions"
  }
  title_label <- function(x) switch(x,
    PM10 = expression(PM[10]), `PM2.5` = expression(PM[2.5]),
    `NH3-N` = expression(NH[3]*"-N"), x)

  mini_plot <- function(panel_id, predictor_name, show_x) {
    z <- d[d$panel == panel_id & d$predictor == predictor_name, ]
    z <- z[order(z$lag_days), ]
    stopifnot(nrow(z) == 4L, identical(z$lag_days, c(0L, 30L, 60L, 90L)))
    z$x <- seq_len(4L)
    z$trend <- ifelse(z$significant == 0, "Not significant",
                      ifelse(z$estimate > 0, "Positive", "Negative"))
    span <- diff(range(c(0, z$ci_low, z$ci_high)))
    if (span == 0) span <- 0.01
    z$star_y <- ifelse(z$estimate > 0, z$ci_high + 0.045 * span, z$ci_low - 0.055 * span)
    stars <- z[z$significant == 1, ]
    yrange <- range(c(0, z$ci_low, z$ci_high, stars$star_y)) + c(-1, 1) * 0.045 * span
    colours <- trend_colours
    if (panel_id %in% c("a", "b")) colours["Not significant"] <- "\u00238C8C8C"
    p <- ggplot(z, aes(x, estimate, colour = trend)) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "\u0023595959", linewidth = 0.5) +
      geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.23, linewidth = 0.57) +
      geom_point(shape = 21, fill = "white", size = 2.65, stroke = 0.75) +
      geom_text(data = stars, aes(x = x, y = star_y), label = "*", inherit.aes = FALSE,
                colour = "black", family = font_family, fontface = "bold", size = 5, vjust = 0.55) +
      scale_colour_manual(values = colours, guide = "none") +
      scale_x_continuous(breaks = 1:4, labels = paste0("Lag", c(0, 30, 60, 90)),
                         limits = c(0.4, 4.6), expand = expansion(mult = 0)) +
      scale_y_continuous(breaks = function(lims) pretty(lims, n = 3),
                         labels = function(x) formatC(x, format = "f", digits = 2),
                         expand = expansion(mult = 0)) +
      coord_cartesian(ylim = yrange, clip = "off") +
      labs(title = title_label(predictor_name), x = NULL, y = NULL) +
      theme_bw(base_size = 9, base_family = font_family) +
      theme(panel.grid = element_blank(), panel.border = element_rect(colour = "black", linewidth = 0.5),
            axis.text = element_text(colour = "black", size = 8.2),
            axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
            axis.ticks = element_line(colour = "black", linewidth = 0.35),
            axis.ticks.length = grid::unit(2.1, "pt"),
            plot.title = element_text(colour = class_colours[title_class(predictor_name)],
                                      size = 10.5, hjust = 0.5, margin = margin(b = 5)),
            plot.background = element_rect(fill = "white", colour = NA),
            plot.margin = margin(3, 5, 4, 4))
    if (!show_x) p <- p + theme(axis.text.x = element_blank())
    p
  }

  class_legend <- function() {
    z <- data.frame(x = 0, y = 6:1, name = names(class_colours))
    z$label <- c("Context factors", "Population\nmigration", "Air pollution",
                "Digital\nprescriptions", "Meteorological\nfactors", "Physicochemical\nparameters")
    ggplot(z, aes(x, y)) +
      geom_point(aes(colour = name), shape = 15, size = 4.3, show.legend = FALSE) +
      geom_text(aes(x = 0.16, label = label), hjust = 0, size = 3.05,
                family = font_family, lineheight = 0.95) +
      scale_colour_manual(values = class_colours) +
      annotate("text", x = -0.055, y = 6.9, label = "Variable type", hjust = 0,
               size = 3.3, family = font_family) +
      coord_cartesian(xlim = c(-0.06, 1.06), ylim = c(0.4, 7.2), clip = "off") +
      theme_void() + theme(plot.margin = margin(0, 4, 0, 4),
                           plot.background = element_rect(fill = "white", colour = NA))
  }
  trend_legend <- function() {
    z <- data.frame(x = 0, y = c(3.1, 2.15, 1.2), trend = names(trend_colours))
    z$display_label <- c("Positive", "Negative", "Not statistically\nsignificant")
    ggplot(z, aes(x, y, colour = trend)) +
      geom_errorbar(aes(ymin = y - 0.23, ymax = y + 0.23), linewidth = 0.57, width = 0) +
      geom_point(shape = 21, fill = "white", size = 3.1, stroke = 0.8) +
      geom_text(aes(x = 0.17, label = display_label), colour = "black", hjust = 0,
                size = 3.05, family = font_family) +
      scale_colour_manual(values = trend_colours, guide = "none") +
      annotate("text", x = -0.055, y = 3.95, label = "Association", hjust = 0,
               size = 3.3, family = font_family) +
      coord_cartesian(xlim = c(-0.06, 1.06), ylim = c(0, 5), clip = "off") +
      theme_void() + theme(plot.margin = margin(0, 4, 0, 4),
                           plot.background = element_rect(fill = "white", colour = NA))
  }

  blocks <- list()
  for (id in names(panel_order)) {
    variables <- panel_order[[id]]
    ncols <- length(variables) / 2
    plots <- lapply(seq_along(variables), function(i) mini_plot(id, variables[i], show_x = id == "d" && i > ncols))

    grobs <- lapply(plots, ggplotGrob)
    widths <- do.call(grid::unit.pmax, lapply(grobs, `[[`, "widths"))
    for (row_ids in list(seq_len(ncols), ncols + seq_len(ncols))) {
      heights <- do.call(grid::unit.pmax, lapply(grobs[row_ids], `[[`, "heights"))
      for (i in row_ids) {
        grobs[[i]]$widths <- widths
        grobs[[i]]$heights <- heights
      }
    }
    plots <- lapply(grobs, function(g) wrap_elements(full = g))
    if (id %in% c("a", "b")) {
      legend <- if (id == "a") class_legend() else trend_legend()
      block <- wrap_plots(c(plots, list(legend)), design = "ABCDEK\nFGHIJK")
    } else {
      block <- wrap_plots(plots, ncol = 6, nrow = 2,
                          heights = if (id == "d") c(1, 1.22) else c(1, 1))
    }
    blocks[[id]] <- block + plot_annotation(title = id, theme = theme(
      plot.title = element_text(family = font_family, face = "bold", size = 13, hjust = 0,
                                margin = margin(b = 0)),
      plot.margin = margin(1, 1, 1, 1)))
  }
  figure <- wrap_plots(lapply(blocks, function(p) wrap_elements(full = p)), ncol = 1,
                       heights = c(1, 1, 1, 1.105)) +
    plot_annotation(theme = theme(plot.background = element_rect(fill = "white", colour = NA),
                                  plot.margin = margin(6, 10, 5, 6)))

  pdf_path <- file.path(base_dir, "FigS13_reconstructed.pdf")
  png_path <- file.path(base_dir, "FigS13_reconstructed.png")
  ggsave(pdf_path, figure, device = grDevices::cairo_pdf, width = figure_width,
         height = figure_height, units = "in", bg = "white")
  ggsave(png_path, figure, width = figure_width, height = figure_height,
         units = "in", dpi = 300, bg = "white")

  if (interactive()) print(figure)
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2", "patchwork")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
