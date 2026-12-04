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

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop('Install the plotting dependency first: install.packages("ggplot2")')
  }

  root_dir <- figure_dir
  out_dir <- file.path(root_dir, "figures")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  rate_low <- "\u0023F8F0FB"
  rate_high <- "\u0023B38BCB"
  rate_max <- 0.60
  bubble_max_mm <- 13
  font_family <- "Arial"
  figure_width <- 15.06
  figure_height <- 5.37
  png_dpi <- 300

  group_order <- c(
    "Fosfomycin", "Aminoglycoside", "Fluoroquinolone", "tet(X)",
    "Oxazolidinone", "Vancomycin", "Colistin", "Other beta-lactam",
    "AmpC beta-lactam", "ESBL-related beta-lactam", "Carbapenemase"
  )
  setting_order <- c("Hospital", "WWTP", "Community", "Wet market")
  city_order <- c("GY", "BJ", "HF", "HR", "HK", "CQ", "GZ", "NJ", "SZ", "XA", "XM", "ZB")
  group_labels <- setNames(group_order, group_order)
  group_labels["tet(X)"] <- "Tigecycline/tetX"
  group_labels[c("Other beta-lactam", "AmpC beta-lactam", "ESBL-related beta-lactam")] <-
    c("Other \u03b2-lactam", "AmpC \u03b2-lactam", "ESBL-related \u03b2-lactam")

  read_input <- function(name, columns) {
    path <- file.path(root_dir, "input", name)
    result <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
    missing <- setdiff(columns, names(result))
    if (length(missing)) stop(name, ": missing columns: ", paste(missing, collapse = ", "))
    if (!nrow(result) || anyNA(result[columns])) stop(name, ": empty input or missing values")
    for (column in columns) {
      if (is.character(result[[column]])) {
        result[[column]] <- trimws(result[[column]])
        if (any(!nzchar(result[[column]]))) stop(name, ": blank value in ", column)
      }
    }
    result
  }

  a <- read_input("panel_a.csv", c("ARG_group", "setting", "city", "outlier_rate", "evidence"))
  b <- read_input("panel_b.csv", c("ARG_group", "city", "n_settings", "max_outlier_rate"))
  check_rate <- function(x, label) {
    if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0 | x > 1)) {
      stop(label, " must contain fractions between 0 and 1, not percentage strings.")
    }
  }
  check_rate(a$outlier_rate, "panel_a.outlier_rate")
  check_rate(b$max_outlier_rate, "panel_b.max_outlier_rate")
  if (anyDuplicated(a[c("ARG_group", "setting")])) stop("Duplicate group/setting in panel a")
  if (anyDuplicated(b[c("ARG_group", "city")])) stop("Duplicate group/city in panel b")
  if (nrow(a) != length(group_order) * length(setting_order) ||
      any(!a$ARG_group %in% group_order) || any(!a$setting %in% setting_order)) {
    stop("Panel a must have one row for each of the 11 ARG groups and 4 settings.")
  }
  if (any(!b$ARG_group %in% group_order)) stop("Unknown ARG group in panel b")
  if (any(!a$evidence %in% c("High", "Moderate", "Low"))) stop("Invalid evidence category")
  if (!is.numeric(b$n_settings) || any(!b$n_settings %in% 1:4)) {
    stop("n_settings must be an integer from 1 to 4.")
  }

  a$ARG_group <- factor(a$ARG_group, levels = rev(group_order))
  b$ARG_group <- factor(b$ARG_group, levels = rev(group_order))
  a$setting <- factor(a$setting, levels = setting_order)
  present_cities <- unique(b$city)
  b$city <- factor(b$city, levels = c(city_order[city_order %in% present_cities],
                                      sort(setdiff(present_cities, city_order))))
  a$label <- sprintf("%s\n%.1f%%, %s", a$city, 100 * a$outlier_rate, a$evidence)

  squish_rate <- function(x, range, ...) pmax(range[1], pmin(range[2], x))
  fill_scale <- function() scale_fill_gradient(
    low = rate_low, high = rate_high, limits = c(0, rate_max),
    oob = squish_rate, guide = "none"
  )
  common_theme <- theme_bw(base_size = 10, base_family = font_family) + theme(
    axis.title = element_blank(),
    axis.text = element_text(colour = "black"),
    axis.ticks.length = unit(1.0, "mm"),
    panel.border = element_rect(colour = "\u00233D3D3D", linewidth = 0.55),
    panel.grid.minor = element_blank(),
    legend.position = "none",
    plot.margin = margin(t = 4, r = 4, b = 4, l = 4)
  )

  p_a <- ggplot(a, aes(x = setting, y = ARG_group)) +
    geom_tile(aes(fill = outlier_rate), colour = "white", linewidth = 0.6) +
    geom_text(aes(label = label), size = 2.8, lineheight = 0.90, family = font_family) +
    fill_scale() +
    scale_x_discrete(expand = expansion(add = 0.60)) +
    scale_y_discrete(labels = group_labels, drop = FALSE, expand = expansion(add = 0.60)) +
    common_theme + theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1)
    )

  p_b <- ggplot(b, aes(x = city, y = ARG_group)) +
    geom_point(aes(size = n_settings, fill = max_outlier_rate), shape = 21,
               colour = "\u00233D3D3D", stroke = 0.35, alpha = 0.82) +
    geom_text(aes(label = n_settings), size = 3.0, family = font_family) +
    scale_size_area(max_size = bubble_max_mm, limits = c(0, 4), breaks = 1:4, guide = "none") +
    fill_scale() +
    scale_x_discrete(expand = expansion(add = 0.60), drop = TRUE) +
    scale_y_discrete(labels = group_labels, drop = FALSE, expand = expansion(add = 0.60)) +
    common_theme + theme(
      panel.grid.major = element_line(colour = "\u0023EAEAEA", linewidth = 0.25),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
    )

  draw_figure <- function() {
    grid.newpage()

    print(p_a, vp = viewport(x = 0.230, y = 0.500, width = 0.460, height = 0.985))
    print(p_b, vp = viewport(x = 0.770, y = 0.500, width = 0.460, height = 0.985))
    grid.lines(x = c(0.461, 0.461), y = c(0.092, 0.985), gp = gpar(lwd = 1.0))
    grid.text("a.", x = 0.008, y = 0.975, just = c("left", "top"),
              gp = gpar(fontsize = 20, fontfamily = font_family))
    grid.text("b.", x = 0.536, y = 0.975, just = c("left", "top"),
              gp = gpar(fontsize = 20, fontfamily = font_family))

    colour_ramp <- grDevices::colorRamp(c(rate_low, rate_high), space = "Lab")
    colour_steps <- colour_ramp(seq(0, 1, length.out = 128))
    colour_steps <- grDevices::rgb(colour_steps[, 1], colour_steps[, 2], colour_steps[, 3], maxColorValue = 255)
    grid.text("Max outlier rate", x = 0.465, y = 0.748, just = "left",
              gp = gpar(fontsize = 10.5, fontfamily = font_family))
    grid.raster(matrix(rev(colour_steps), ncol = 1), x = 0.473, y = 0.613,
                width = 0.016, height = 0.223, interpolate = TRUE)
    for (fraction in seq(0, 1, length.out = 7)) {
      grid.text(sprintf("%.0f%%", 100 * rate_max * fraction), x = 0.485,
                y = 0.5015 + 0.223 * fraction, just = "left",
                gp = gpar(fontsize = 9, fontfamily = font_family))
    }
    grid.text("Supported settings", x = 0.465, y = 0.425, just = "left",
              gp = gpar(fontsize = 10.5, fontfamily = font_family))

    for (count in 1:4) {
      ypos <- c(0.365, 0.302, 0.226, 0.136)[count]
      key <- ggplot2::draw_key_point(
        data.frame(shape = 21, colour = "\u00233D3D3D", fill = "white", alpha = 1,
                   size = bubble_max_mm * sqrt(count / 4), stroke = 0.35),
        params = list(), size = bubble_max_mm
      )
      grid.draw(editGrob(key, x = unit(0.480, "npc"), y = unit(ypos, "npc")))
      grid.text(as.character(count), x = 0.505, y = ypos, just = "left",
                gp = gpar(fontsize = 11, fontfamily = font_family))
    }
  }

  export_figure <- function(extension, open_device) {
    target <- file.path(out_dir, paste0("Figure_S5_R.", extension))
    open_device(target)
    tryCatch(draw_figure(), finally = grDevices::dev.off())

  }
  export_figure("png", function(path) grDevices::png(path, width = figure_width,
    height = figure_height, units = "in", res = png_dpi, type = "cairo", bg = "white"))
  export_figure("pdf", function(path) grDevices::cairo_pdf(path, width = figure_width,
    height = figure_height, family = font_family, bg = "white"))
  export_figure("svg", function(path) grDevices::svg(path, width = figure_width,
    height = figure_height, family = font_family, bg = "white"))

})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2", "grid")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
