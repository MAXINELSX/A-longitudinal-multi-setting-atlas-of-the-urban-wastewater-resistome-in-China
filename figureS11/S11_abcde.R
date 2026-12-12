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
  previous_options <- options()[c("stringsAsFactors", "warn")]
  on.exit(options(previous_options), add = TRUE)

  options(stringsAsFactors = FALSE, warn = 1)

  ERROR_BAR <- "SEM"
  FONT_FAMILY <- "Arial"
  PNG_DPI <- 360
  FIGURE_WIDTH <- 917.888 / 72
  FIGURE_HEIGHT <- 805.444 / 72
  EXPORT_SINGLE_PANELS <- TRUE

  required <- c("data.table", "ggplot2", "patchwork", "ragg", "systemfonts")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop(
    "Install missing packages first: install.packages(c(",
    paste(sprintf('"%s"', missing), collapse = ", "), "))"
  )
  if (!ERROR_BAR %in% c("SEM", "SD")) stop("ERROR_BAR must be SEM or SD.")
  if (!FONT_FAMILY %in% systemfonts::system_fonts()$family) {
    stop("Requested font is not installed: ", FONT_FAMILY,
         ". Install it or explicitly change FONT_FAMILY.")
  }

  root <- figure_dir
  data_dir <- file.path(root, "input")
  result_dir <- file.path(root, "results")
  dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
  read_input <- function(name) {
    p <- file.path(data_dir, name)
    if (!file.exists(p)) stop("Input not found: ", p)
    fread(p, sep = "\t", encoding = "UTF-8", showProgress = FALSE,
          colClasses = list(character = c("hospital_code", "quarter")))
  }

  city_order <- c("CQ", "GY", "HF", "NJ", "SZ", "XA", "XM", "ZB")
  city_colors <- c(
    CQ = "\u0023E06C75", GY = "\u00236CBF84", HF = "\u0023F3A64A", NJ = "\u0023C08F5A",
    SZ = "\u00238FD0C7", XA = "\u0023F6A6B2", XM = "\u00239AD97C", ZB = "\u0023D8B4D8"
  )
  class_colors <- c(
    beta_lactam = "\u00237DA34D", Quinolone = "\u00239A84D6",
    Nitroimidazole = "\u0023D17C98", MLS = "\u002374C2B3",
    "Polymyxin/Glycopeptide" = "\u002375C0C1",
    "Sulfonamide/Trimethoprim" = "\u0023C8A24B",
    Tetracycline = "\u0023E8D98F", Others = "\u0023D0D0D0"
  )
  class_labels <- c(
    beta_lactam = "beta_lactam", quinolone = "Quinolone",
    nitroimidazole = "Nitroimidazole", macrolide_lincosamide = "MLS",
    polymyxin_glycopeptide = "Polymyxin/Glycopeptide",
    sulfonamide_trimethoprim = "Sulfonamide/Trimethoprim",
    tetracycline = "Tetracycline"
  )

  stack_order <- list(
    Oral = c("beta_lactam", "Quinolone", "Sulfonamide/Trimethoprim", "Tetracycline", "MLS", "Others"),
    Injection = c("beta_lactam", "Quinolone", "Nitroimidazole", "MLS", "Polymyxin/Glycopeptide", "Others"),
    Total = c("beta_lactam", "Quinolone", "MLS", "Tetracycline", "Nitroimidazole", "Others")
  )

  activity <- read_input("ab_hospital_quarter.tsv")
  activity <- activity[city_code %in% city_order]
  ab_keys <- c("hospital_code", "quarter", "metric")
  stopifnot(nrow(activity) == 86L, uniqueN(activity$hospital_code) == 15L,
            uniqueN(activity[, .(hospital_code, quarter)]) == 43L,
            !anyDuplicated(activity, by = ab_keys),
            all(is.finite(activity$value)), all(activity$value >= 0))
  ab_summary <- activity[, .(
    city = city[1], hospitals = uniqueN(hospital_code), hospital_quarters = .N,
    mean = mean(value), sd = sd(value), sem = sd(value) / sqrt(.N)
  ), by = .(metric, city_code)]
  ab_summary[, error := if (ERROR_BAR == "SEM") sem else sd]
  ab_summary[, error_type := ERROR_BAR]
  ab_summary[, city_index := match(city_code, city_order)]
  setorder(ab_summary, metric, city_index)

  route <- read_input("cde_hospital_quarter_route_class.tsv")
  route <- route[city_code %in% city_order & profile %in% c("Oral", "Injection")]
  route[, valid_patient_days := toupper(as.character(valid_patient_days)) %in% c("TRUE", "1")]
  excluded_quarters <- unique(route[valid_patient_days == FALSE, .(hospital_code, quarter)])
  route <- route[valid_patient_days == TRUE]
  key_columns <- c("hospital_code", "quarter", "profile", "broad_class")
  stopifnot(!anyDuplicated(route, by = key_columns),
            all(is.finite(route$patient_days)), all(route$patient_days > 0),
            all(is.finite(route$ddds)), all(route$ddds >= 0),
            all(is.finite(route$intensity_DDDs100)))

  n_classes <- uniqueN(route$broad_class)
  grid_check <- route[, .(rows = .N, profiles = uniqueN(profile),
    classes = uniqueN(broad_class), denominators = uniqueN(patient_days)),
    by = .(hospital_code, quarter)]
  stopifnot(all(grid_check$rows == 2L * n_classes),
            all(grid_check$profiles == 2L), all(grid_check$classes == n_classes),
            all(grid_check$denominators == 1L))
  route[, recomputed_intensity := 100 * ddds / patient_days]
  stopifnot(max(abs(route$recomputed_intensity - route$intensity_DDDs100)) < 1e-8)

  hospital_class <- route[, .(
    mean_intensity = mean(intensity_DDDs100), valid_quarters = .N
  ), by = .(hospital_code, city_code, city, profile, broad_class, class_name)]
  city_route <- hospital_class[, .(
    mean_intensity = mean(mean_intensity), hospitals = .N,
    hospital_quarters = sum(valid_quarters)
  ), by = .(city_code, city, profile, broad_class, class_name)]

  total_class <- city_route[, .(
    mean_intensity = sum(mean_intensity), hospitals = hospitals[1],
    hospital_quarters = hospital_quarters[1]
  ), by = .(city_code, city, broad_class, class_name)]
  total_class[, profile := "Total"]
  city_class <- rbindlist(list(city_route, total_class), use.names = TRUE)

  totals_long <- city_class[, .(total = sum(mean_intensity)), by = .(city_code, city, profile)]
  totals <- dcast(totals_long, city_code + city ~ profile, value.var = "total")
  totals[, difference := Total - Oral - Injection]
  stopifnot(max(abs(totals$difference)) < 1e-10)
  totals[, city_index := match(city_code, city_order)]
  setorder(totals, city_index)
  for (profile_now in c("Oral", "Injection", "Total")) {
    totals[, (paste0(profile_now, "_label")) := sprintf("%.1f", get(profile_now))]
  }

  plot_data <- rbindlist(lapply(names(stack_order), function(profile_now) {
    d <- copy(city_class[profile == profile_now])
    d[, plot_class := unname(class_labels[broad_class])]
    d[is.na(plot_class) | !plot_class %in% stack_order[[profile_now]], plot_class := "Others"]
    d <- d[, .(mean_intensity = sum(mean_intensity)), by = .(city_code, profile, plot_class)]
    d[, stack_index := match(plot_class, stack_order[[profile_now]])]
    d[, city_index := match(city_code, city_order)]
    setorder(d, city_index, stack_index)
    d[, ymax := cumsum(mean_intensity), by = city_code]
    d[, ymin := ymax - mean_intensity]
    d
  }))
  stopifnot(nrow(plot_data) == 144L)

  theme_s11 <- function(show_x) {
    theme_classic(base_family = FONT_FAMILY, base_size = 12) +
      theme(
        panel.border = element_rect(fill = NA, colour = "\u0023333333", linewidth = 0.45),
        axis.line = element_blank(), panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 18, hjust = 0.5, margin = margin(b = 5)),
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = "topleft",
        axis.title.y = element_text(size = 12, margin = margin(r = 5)),
        axis.title.x = element_text(size = 17, margin = margin(t = 8)),
        axis.text.y = element_text(size = 17, colour = "\u0023222222"),
        axis.text.x = if (show_x) element_text(size = 17, angle = 45, hjust = 1,
          vjust = 1, colour = "black") else element_blank(),
        axis.ticks.x = if (show_x) element_line(linewidth = 0.4) else element_blank(),
        axis.ticks.y = element_line(linewidth = 0.4),
        axis.ticks.length = grid::unit(2, "pt"),
        legend.position = "none", plot.margin = margin(2, 8, 2, 2)
      )
  }
  city_scale <- function() scale_x_continuous(breaks = seq_along(city_order),
    labels = city_order, limits = c(0.4, 8.6), expand = expansion(mult = 0))

  make_activity <- function(metric_now, tag, title, y_title, show_x, upper) {
    d <- copy(ab_summary[metric == metric_now])
    if (ERROR_BAR == "SD") upper <- max(upper, ceiling(max(d$mean + d$error) / 10) * 10 + 2)
    d[, label_y := mean + error + 0.025 * upper]
    ggplot(d, aes(x = city_index, y = mean, fill = city_code)) +
      geom_col(width = 0.52, colour = "\u0023555555", linewidth = 0.4) +
      geom_errorbar(aes(ymin = pmax(0, mean - error), ymax = mean + error),
        width = 0.17, linewidth = 0.6, colour = "\u0023333333") +
      geom_text(aes(y = label_y, label = sprintf("%.1f", mean)),
        family = FONT_FAMILY, size = 11.5 / (72.27 / 25.4), vjust = 0, colour = "\u0023222222") +
      scale_fill_manual(values = city_colors) + city_scale() +
      scale_y_continuous(limits = c(0, upper), breaks = seq(0, upper, by = 10),
        expand = expansion(mult = 0)) +
      labs(title = title, tag = tag, y = y_title, x = if (show_x) "City" else NULL) +
      theme_s11(show_x)
  }

  make_use <- function(profile_now, tag, title, show_x, upper, breaks) {
    d <- copy(plot_data[profile == profile_now])
    t <- copy(totals_long[profile == profile_now])
    t[, city_index := match(city_code, city_order)]
    ggplot() +
      geom_rect(data = d, aes(xmin = city_index - 0.25, xmax = city_index + 0.25,
        ymin = ymin, ymax = ymax, fill = plot_class), colour = "white", linewidth = 0.22) +
      geom_text(data = t, aes(x = city_index, y = total + upper * 0.012,
        label = sprintf("%.1f", total)), family = FONT_FAMILY,
        size = 11.5 / (72.27 / 25.4), vjust = 0, colour = "black") +
      scale_fill_manual(values = class_colors) + city_scale() +
      scale_y_continuous(limits = c(0, upper), breaks = breaks, expand = expansion(mult = 0)) +
      labs(title = title, tag = tag, x = if (show_x) "City" else NULL,
        y = "Mean use intensity\n(DDDs/100 patient-days)") + theme_s11(show_x)
  }

  p_a <- make_activity("inpatient_days_10k", "a", "Inpatient days",
    "Mean inpatient days\n(10,000 patient-days)", FALSE, 40.5)
  p_b <- make_activity("mean_length_of_stay", "b", "Mean length of stay",
    "Mean length of stay\n(days)", TRUE, 34.5)
  p_c <- make_use("Oral", "c", "Oral antimicrobial use by city", FALSE, 13.5, c(0, 5, 10))
  p_d <- make_use("Injection", "d", "Injection antimicrobial use by city", FALSE, 41.2, seq(0, 40, 10))
  p_e <- make_use("Total", "e", "Total antimicrobial use by city", TRUE, 50.3, seq(0, 50, 10))

  legend_items <- data.table(label = names(class_colors), fill = unname(class_colors),
    column = rep(0:1, each = 4), row = rep(4:1, 2))
  legend_plot <- ggplot(legend_items) +
    geom_rect(aes(xmin = column * 2.2, xmax = column * 2.2 + 0.22,
      ymin = row - 0.23, ymax = row + 0.23, fill = label), colour = NA) +
    geom_text(aes(x = column * 2.2 + 0.29, y = row, label = label),
      family = FONT_FAMILY, size = 11.5 / (72.27 / 25.4), hjust = 0) +
    annotate("text", x = 0, y = 5.15, label = "Antibiotic type", hjust = 0,
      family = FONT_FAMILY, fontface = "bold", size = 18 / (72.27 / 25.4)) +
    scale_fill_manual(values = class_colors) +
    coord_cartesian(xlim = c(-0.1, 5.1), ylim = c(0, 6), clip = "off") +
    theme_void(base_family = FONT_FAMILY) +
    theme(legend.position = "none", plot.margin = margin(8, 0, 8, 52))

  figure <- patchwork::wrap_plots(
    A = p_a, B = p_b, L = legend_plot, C = p_c, D = p_d, E = p_e,
    design = "AC\nBD\nLE", widths = c(1, 1), heights = c(1, 1, 1)
  )

  save_plot <- function(plot, stem, width, height) {
    ggsave(file.path(result_dir, paste0(stem, ".png")), plot = plot,
      width = width, height = height, units = "in", dpi = PNG_DPI,
      device = ragg::agg_png, bg = "white", limitsize = FALSE)
    ggsave(file.path(result_dir, paste0(stem, ".pdf")), plot = plot,
      width = width, height = height, units = "in", device = grDevices::cairo_pdf,
      family = FONT_FAMILY, bg = "white", limitsize = FALSE)
  }
  save_plot(figure, "S11_abcde", FIGURE_WIDTH, FIGURE_HEIGHT)
  if (EXPORT_SINGLE_PANELS) {
    panels <- list(a = p_a, b = p_b, c = p_c, d = p_d, e = p_e)
    for (name in names(panels)) save_plot(panels[[name]], paste0("S11_", name), 6.4, 4.5)
  }
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("data.table", "ggplot2")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
