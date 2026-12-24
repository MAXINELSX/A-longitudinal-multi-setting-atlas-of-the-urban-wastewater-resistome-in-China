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
  saved_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (!is.null(saved_seed)) assign(".Random.seed", saved_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  }, add = TRUE)

  if (.Platform$OS.type == "windows") {
    invisible(try(Sys.setlocale("LC_CTYPE", ".UTF-8"), silent = TRUE))
  }

  packages <- c("ggplot2", "patchwork")
  missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_packages)) {
    stop('Install missing packages first: install.packages(c("',
         paste(missing_packages, collapse = '", "'), '"))')
  }

  script_dir <- figure_dir
  input_file <- file.path(script_dir, "Extended_Fig2_minimal_data.csv")
  if (!file.exists(input_file)) stop("Place Extended_Fig2_minimal_data.csv beside this script.")
  output_dir <- dirname(input_file)

  d <- read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  families <- c("OXA", "KPC", "VIM", "NDM", "IMP")
  settings <- c("Hospital", "WWTP", "Community", "Wet market")
  setting_labels <- c("Hospital", "WWTP", "Community", "Wet Market")
  site_palette <- setNames(c("\u0023E06C75", "\u00234E79A7", "\u00236EC5C1", "\u0023E9C95B"), settings)
  stopifnot(identical(names(d), c("Sample", "Setting", "Family", "log10_abundance", "Richness")),
            nrow(d) == 13070L, length(unique(d$Sample)) == 2614L,
            !anyDuplicated(d[c("Sample", "Family")]),
            all(d$Family %in% families), all(d$Setting %in% settings),
            all(is.finite(d$log10_abundance)), all(is.finite(d$Richness)),
            all(d$Richness >= 0), all(d$Richness == floor(d$Richness)))
  for (family in families) {
    stopifnot(identical(as.integer(table(factor(d$Setting[d$Family == family], levels = settings))),
                        c(411L, 1349L, 416L, 438L)))
  }

  abundance_letters <- rbind(c("a","b","b","c"), c("a","b","c","c"),
                            c("a","b","b","b"), c("a","b","b","b"), c("a","b","c","c"))
  richness_letters <- rbind(c("a","a","ab","b"), c("a","b","c","c"),
                           c("a","b","b","c"), c("a","b","b","b"), c("a","b","c","c"))
  stopifnot(abundance_letters[match("VIM",families),match("Wet market",settings)] == "b",
            richness_letters[match("VIM",families),match("Wet market",settings)] == "c")
  expected_abundance_means <- rbind(c("-0.79","-1.11","-1.20","-1.44"),
                                   c("-2.76","-4.42","-4.68","-4.77"),
                                   c("-2.20","-2.91","-2.87","-3.08"),
                                   c("-2.62","-4.31","-4.35","-4.38"),
                                   c("-2.40","-3.96","-4.32","-4.45"))
  expected_richness_means <- rbind(c("75.8","74.6","70.3","68.2"), c("7.7","2.0","1.2","1.0"),
                                  c("14.2","2.2","2.1","2.1"), c("10.0","2.1","1.9","2.2"),
                                  c("15.8","3.6","2.1","2.0"))

  `%||%` <- function(a, b) if (!is.null(a)) a else b
  GeomFlatViolin <- ggproto("GeomFlatViolin", Geom,
    setup_data = function(data, params) {
      data$width <- data$width %||% params$width %||% (resolution(data$x, FALSE) * 0.9)
      data$ymin <- ave(data$y, data$group, FUN = min)
      data$ymax <- ave(data$y, data$group, FUN = max)
      data$xmin <- data$x
      data$xmax <- data$x + data$width / 2
      data
    },
    draw_group = function(data, panel_scales, coord) {
      data$xminv <- data$x
      data$xmaxv <- data$x + data$violinwidth * (data$xmax - data$x)
      right <- data[order(data$y), ]; right$x <- right$xmaxv
      left <- data[order(-data$y), ]; left$x <- left$xminv
      polygon <- rbind(right, left, right[1, ])
      GeomPolygon$draw_panel(polygon, panel_scales, coord)
    },
    draw_key = draw_key_polygon,
    default_aes = aes(weight = 1, colour = NA, fill = "grey80", linewidth = 0.3,
                      alpha = NA, linetype = "solid"),
    required_aes = c("x", "y")
  )
  geom_flat_violin <- function(mapping = NULL, data = NULL, ..., trim = TRUE, scale = "area") {
    layer(data = data, mapping = mapping, stat = "ydensity", geom = GeomFlatViolin,
          position = "identity", show.legend = FALSE, inherit.aes = TRUE,
          params = list(trim = trim, scale = scale, ...))
  }

  SEED <- 20261130L
  set.seed(SEED)
  make_panel <- function(family_index, outcome) {
    family <- families[family_index]
    is_abundance <- outcome == "Abundance"
    z <- d[d$Family == family, ]
    z$Setting <- factor(z$Setting, levels = settings)
    z$x_id <- as.integer(z$Setting)
    z$x_point <- z$x_id - 0.15

    z$value <- if (is_abundance) z$log10_abundance else z$Richness
    means <- vapply(settings, function(s) mean(z$value[z$Setting == s]), numeric(1))
    maxima <- vapply(settings, function(s) max(z$value[z$Setting == s]), numeric(1))
    digits <- if (is_abundance) 2L else 1L
    mean_labels <- sprintf(paste0("%.", digits, "f"), means)
    expected <- if (is_abundance) expected_abundance_means[family_index, ] else expected_richness_means[family_index, ]
    stopifnot(identical(unname(mean_labels), unname(expected)))
    span <- max(0.1, diff(range(z$value)))
    mean_y <- maxima + 0.07 * span
    letter_y <- max(mean_y) + 0.14 * span
    y_upper <- letter_y + 0.14 * span
    y_lower <- if (is_abundance) min(z$value) else 0
    labels <- data.frame(Setting = factor(settings, levels = settings), x_id = 1:4,
                         Mean_label = unname(mean_labels), Mean_y = unname(mean_y),
                         Letters = if (is_abundance) abundance_letters[family_index, ] else richness_letters[family_index, ])
    title <- if (is_abundance) parse(text = sprintf("italic(bla)[italic('%s')]", family))[[1]] else NULL
    y_label <- if (family_index == 1L) {
      if (is_abundance) "log10 abundance" else "Richness"
    } else NULL
    jitter_seed <- SEED + family_index + if (is_abundance) 0L else 5L

    ggplot() +
      geom_flat_violin(data = z, aes(x = x_id, y = value, fill = Setting, group = Setting),
                      width = 0.54, trim = TRUE, alpha = 0.82, colour = NA) +
      geom_point(data = z, aes(x = x_point, y = value, colour = Setting),
                 position = position_jitter(width = 0.04, height = 0, seed = jitter_seed),
                 alpha = 0.15, size = 0.9, shape = 16, stroke = 0) +
      geom_boxplot(data = z, aes(x = x_id, y = value, group = Setting, colour = Setting),
                   width = 0.082, outlier.shape = NA, linewidth = 0.6, fill = "white") +
      stat_summary(data = z, aes(x = x_id, y = value, group = Setting, colour = Setting),
                   fun = median, geom = "crossbar", width = 0.06, linewidth = 0.6) +
      geom_text(data = labels, aes(x = x_id, y = Mean_y, label = Mean_label, colour = Setting),
                size = 2.75, vjust = 0, fontface = "plain") +
      geom_text(data = labels, aes(x = x_id, label = Letters, colour = Setting),
                y = letter_y, size = 3.55, vjust = 0, fontface = "plain") +
      scale_fill_manual(values = site_palette, drop = FALSE) +
      scale_colour_manual(values = site_palette, drop = FALSE) +
      scale_x_continuous(breaks = 1:4, labels = setting_labels,
                         expand = expansion(mult = c(0.04, 0.06))) +
      scale_y_continuous(limits = c(y_lower, y_upper), breaks = scales::breaks_pretty(),
                         expand = expansion(mult = c(0, 0))) +
      coord_cartesian(ylim = c(y_lower, y_upper), clip = "off") +
      labs(title = title, x = NULL, y = y_label) +
      theme_classic(base_size = 12) +
      theme(text = element_text(face = "plain"),
            panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.65),
            axis.line = element_blank(),
            axis.text.x = if (is_abundance) element_blank() else {
              element_text(angle = 45, hjust = 1, vjust = 1, size = 8.7,
                            colour = "black", margin = margin(t = 3))
            },
            axis.text.y = element_text(size = 8.7, colour = "black"),
            axis.title.y = element_text(size = 10.5),
            axis.ticks = element_line(colour = "black", linewidth = 0.42),
            axis.ticks.x = if (is_abundance) element_blank() else element_line(colour = "black", linewidth = 0.42),
            axis.ticks.length = grid::unit(0.12, "cm"),
            panel.grid = element_blank(), legend.position = "none",
            plot.title = element_text(hjust = 0.5, size = 13.5, face = "plain"),
            plot.margin = margin(3, 3, 3, 3))
  }

  panels <- c(lapply(1:5, make_panel, outcome = "Abundance"),
              lapply(1:5, make_panel, outcome = "Richness"))
  p <- patchwork::wrap_plots(panels, ncol = 5, nrow = 2, byrow = TRUE)
  ggsave(file.path(output_dir, "Extended_Fig2_reconstructed.png"), p,
         width = 11.69, height = 6.20, dpi = 600, bg = "white", limitsize = FALSE)
  ggsave(file.path(output_dir, "Extended_Fig2_reconstructed.pdf"), p,
         width = 11.69, height = 6.20, device = grDevices::cairo_pdf, bg = "white", limitsize = FALSE)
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
