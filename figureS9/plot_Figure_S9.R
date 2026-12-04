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

  if (!requireNamespace("ggplot2", quietly = TRUE)) stop('First run install.packages("ggplot2")')

  root <- figure_dir
  out <- file.path(root, "figures")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  settings <- c("Hospital", "WWTP", "Community", "Wet market")
  palette <- c(Hospital = "\u0023E06C75", WWTP = "\u00234E79A7", Community = "\u00236EC5C1", "Wet market" = "\u0023F3A64A")
  y_max <- c(a = 0.75, b = 0.40, c = 0.75, d = 0.40)
  font_family <- "Arial"
  width_inches <- 11.25
  height_inches <- 8.71
  dpi <- 300

  d <- read.csv(file.path(root, "input/sample_fractions.csv"), stringsAsFactors = FALSE)
  labels <- read.csv(file.path(root, "input/panel_letters.csv"), stringsAsFactors = FALSE)
  stopifnot(all(c("sample_id", "setting", "panel", "fraction") %in% names(d)),
            all(c("panel", "setting", "letter") %in% names(labels)))
  if (anyNA(d) || anyNA(labels) || !is.numeric(d$fraction) ||
      any(!is.finite(d$fraction) | d$fraction < 0 | d$fraction > 1)) stop("Invalid sample fractions.")
  if (anyDuplicated(d[c("sample_id", "panel")])) stop("Duplicate sample/panel rows.")
  if (anyDuplicated(labels[c("panel", "setting")]) || nrow(labels) != 16L) stop("Expected 16 unique panel/setting letter rows.")
  expected <- as.vector(outer(letters[1:4], settings, paste, sep = ":"))
  if (!setequal(paste(d$panel, d$setting, sep = ":"), expected) ||
      !setequal(paste(labels$panel, labels$setting, sep = ":"), expected)) stop("Missing or unknown panels/settings.")
  d$setting <- factor(d$setting, levels = settings)
  d$x_id <- as.integer(d$setting)

  GeomFlatViolin <- ggproto("GeomFlatViolin", Geom,
    required_aes = c("x", "y"),
    default_aes = aes(weight = 1, colour = NA, fill = "grey80", linewidth = 0.3, alpha = NA, linetype = "solid"),
    setup_data = function(data, params) {
      if (is.null(data$width)) data$width <- if (is.null(params$width)) 0.54 else params$width
      data$ymin <- ave(data$y, data$group, FUN = min)
      data$ymax <- ave(data$y, data$group, FUN = max)
      data$xmin <- data$x
      data$xmax <- data$x + data$width / 2
      data
    },
    draw_group = function(data, panel_scales, coord) {
      right <- data[order(data$y), ]
      right$x <- right$x + right$violinwidth * (right$xmax - right$xmin)
      left <- data[order(data$y, decreasing = TRUE), ]
      polygon <- rbind(right, left, right[1, ])
      GeomPolygon$draw_panel(polygon, panel_scales, coord)
    },
    draw_key = draw_key_polygon
  )
  geom_flat_violin <- function(data, mapping, ...) {
    layer(data = data, mapping = mapping, geom = GeomFlatViolin, stat = "ydensity",
          position = "identity", inherit.aes = FALSE,
          params = list(trim = TRUE, scale = "area", na.rm = FALSE, ...))
  }

  plots <- lapply(letters[1:4], function(panel) {
    q <- d[d$panel == panel, ]
    lab <- labels[labels$panel == panel, ]
    lab <- lab[match(settings, lab$setting), ]
    lab$x_id <- seq_along(settings)
    lab$median <- vapply(settings, function(s) median(q$fraction[q$setting == s]), numeric(1))
    lab$median_text <- sprintf("%.1f%%", 100 * lab$median)
    upper <- y_max[[panel]]
    ggplot() +
      geom_flat_violin(q, aes(x = x_id, y = fraction, fill = setting, group = setting),
                       width = 0.54, alpha = 0.82, colour = NA) +
      geom_point(data = q, aes(x = x_id - 0.15, y = fraction, colour = setting),
                 position = position_jitter(width = 0.04, height = 0, seed = 123),
                 alpha = 0.15, size = 0.9, shape = 16, stroke = 0) +
      geom_boxplot(data = q, aes(x = x_id, y = fraction, group = setting, colour = setting),
                   width = 0.082, outlier.shape = NA, linewidth = 0.6, fill = "white") +
      stat_summary(data = q, aes(x = x_id, y = fraction, group = setting, colour = setting),
                   fun = median, geom = "crossbar", width = 0.06, linewidth = 0.6) +
      geom_text(data = lab, aes(x = x_id, label = median_text, colour = setting),
                y = upper * 0.82, size = 3.9, vjust = 0, family = font_family) +
      geom_text(data = lab, aes(x = x_id, label = letter, colour = setting),
                y = upper * 0.92, size = 5.7, vjust = 0, family = font_family) +
      scale_fill_manual(values = palette) + scale_colour_manual(values = palette) +
      scale_x_continuous(breaks = 1:4, labels = settings, expand = expansion(mult = c(0.04, 0.06))) +
      scale_y_continuous(breaks = seq(0, upper, if (panel %in% c("a", "c")) 0.25 else 0.1),
                         labels = function(x) paste0(round(100 * x), "%"), expand = expansion(mult = c(0, 0))) +

      coord_cartesian(ylim = c(0, upper), clip = "on") +
      labs(x = NULL, y = NULL) +
      theme_classic(base_size = 12, base_family = font_family) +
      theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.65),
            axis.line = element_blank(), panel.grid = element_blank(),
            axis.text = element_text(colour = "black"),
            axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1, margin = margin(t = 7)),
            axis.ticks.length = unit(0.13, "cm"),
            legend.position = "none", plot.margin = margin(10, 12, 12, 18))
  })
  names(plots) <- letters[1:4]
  draw_combined <- function() {
    grid.newpage()
    for (i in seq_along(plots)) {
      col <- (i - 1) %% 2
      row <- (i - 1) %/% 2
      print(plots[[i]], vp = viewport(x = 0.25 + col * 0.5, y = 0.75 - row * 0.5,
                                      width = 0.485, height = 0.485))
      grid.text(names(plots)[i], x = 0.008 + col * 0.5, y = 0.992 - row * 0.5,
                just = c("left", "top"), gp = gpar(fontsize = 25, fontfamily = font_family))
    }
  }
  save <- function(ext, device) {
    path <- file.path(out, paste0("Figure_S9_R.", ext))
    device(path)
    tryCatch(draw_combined(), finally = dev.off())

  }
  save("png", function(p) png(p, width = width_inches, height = height_inches, units = "in", res = dpi, type = "cairo", bg = "white"))
  save("pdf", function(p) cairo_pdf(p, width = width_inches, height = height_inches, family = font_family, bg = "white"))
  save("svg", function(p) svg(p, width = width_inches, height = height_inches, family = font_family, bg = "white"))

})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2", "grid")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
