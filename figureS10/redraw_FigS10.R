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
  saved_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (!is.null(saved_seed)) assign(".Random.seed", saved_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  }, add = TRUE)

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop('Please install ggplot2 first: install.packages("ggplot2")')
  }

  script_dir <- figure_dir
  data_file <- file.path(script_dir, "FigS10_minimal_data.csv")
  if (!file.exists(data_file)) stop("Place FigS10_minimal_data.csv beside this script.")
  output_dir <- dirname(data_file)

  d <- read.csv(data_file, check.names = FALSE, stringsAsFactors = FALSE,
                na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8-BOM")
  groups <- c("four_setting_shared_core", "setting_restricted_core", "non_core")
  group_labels <- c("Four-setting shared core", "Setting-restricted core", "Non-core")
  palette <- setNames(c("\u0023E06C75", "\u00234E79A7", "\u0023BDBDBD"), groups)
  metrics <- c("dominant_host_fraction", "host_species_richness", "host_shannon",
               "mobile_fraction", "plasmid_fraction", "phage_fraction")
  titles <- c("Dominant host fraction", "Host species richness, log10(x+1)",
              "Host Shannon diversity", "Mobile fraction", "Plasmid fraction", "Phage fraction")
  stopifnot(identical(names(d), c("Subtype", "core_group", metrics)),
            nrow(d) == 1731L, !anyDuplicated(d$Subtype), all(d$core_group %in% groups))
  stopifnot(identical(as.integer(table(factor(d$core_group, levels = groups))), c(386L, 208L, 1137L)))
  for (metric in metrics) {
    stopifnot(is.numeric(d[[metric]]), all(is.na(d[[metric]]) | is.finite(d[[metric]])),
              all(d[[metric]] >= 0, na.rm = TRUE))
    if (grepl("fraction", metric)) stopifnot(all(d[[metric]] <= 1, na.rm = TRUE))
  }

  plot_data <- do.call(rbind, lapply(seq_along(metrics), function(i) {
    data.frame(Subtype = d$Subtype, core_group = factor(d$core_group, levels = groups),
               metric = metrics[i], metric_label = factor(titles[i], levels = titles),
               value = d[[metrics[i]]], stringsAsFactors = FALSE)
  }))
  plot_data <- plot_data[!is.na(plot_data$value), ]
  plot_data$value_plot <- plot_data$value
  is_richness <- plot_data$metric == "host_species_richness"
  plot_data$value_plot[is_richness] <- log10(plot_data$value[is_richness] + 1)
  plot_data$x_id <- as.integer(plot_data$core_group)
  plot_data$x_point <- plot_data$x_id - 0.15

  historical_letters <- list(c("a", "c", "b"), c("a", "c", "b"), c("a", "c", "b"),
                             c("a", "a", "b"), c("a", "a", "b"), c("a", "c", "b"))
  letter_y <- c(1.0945442299057027, 3.5532127167559504, 5.1293906396709446,
                1.1, 1.1, 0.8)
  annotations <- do.call(rbind, lapply(seq_along(metrics), function(i) {
    data.frame(metric_label = factor(rep(titles[i], 3), levels = titles),
               core_group = factor(groups, levels = groups), x_id = 1:3,
               Letters = historical_letters[[i]], letter_y = letter_y[i])
  }))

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
  geom_flat_violin <- function(mapping = NULL, data = NULL, ..., trim = FALSE, scale = "area") {
    layer(data = data, mapping = mapping, stat = "ydensity", geom = GeomFlatViolin,
          position = "identity", show.legend = FALSE, inherit.aes = TRUE,
          params = list(trim = trim, scale = scale, ...))
  }

  set.seed(20261130)
  p <- ggplot() +
    geom_flat_violin(data = plot_data,
                    aes(x = x_id, y = value_plot, fill = core_group,
                        group = interaction(core_group, metric_label)),
                    width = 0.54, trim = FALSE, alpha = 0.82, colour = NA) +
    geom_point(data = plot_data, aes(x = x_point, y = value_plot, colour = core_group),
               position = position_jitter(width = 0.04, height = 0, seed = 20261130),
               alpha = 0.16, size = 0.75, shape = 16, stroke = 0) +
    geom_boxplot(data = plot_data,
                 aes(x = x_id, y = value_plot, group = interaction(core_group, metric_label),
                     colour = core_group), width = 0.085, outlier.shape = NA,
                 linewidth = 0.55, fill = "white") +
    stat_summary(data = plot_data,
                 aes(x = x_id, y = value_plot, group = interaction(core_group, metric_label),
                     colour = core_group), fun = median, geom = "crossbar",
                 width = 0.06, linewidth = 0.55) +
    geom_text(data = annotations, aes(x = x_id, y = letter_y, label = Letters,
                                      colour = core_group), size = 4.2, vjust = 0) +
    facet_wrap(~ metric_label, scales = "free_y", ncol = 3) +
    scale_fill_manual(values = palette, drop = FALSE) +
    scale_colour_manual(values = palette, drop = FALSE) +
    scale_x_continuous(breaks = 1:3, labels = group_labels,
                       expand = expansion(mult = c(0.06, 0.12))) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.20))) +
    coord_cartesian(clip = "off") + labs(x = NULL, y = NULL) +
    theme_classic(base_size = 11) +
    theme(text = element_text(face = "plain"),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.55),
          axis.line = element_blank(),
          axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1, size = 10.5,
                                     colour = "black", margin = margin(t = 8)),
          axis.text.y = element_text(size = 10.5, colour = "black", margin = margin(r = 4)),
          axis.ticks = element_line(colour = "black", linewidth = 0.38),
          axis.ticks.length = grid::unit(0.12, "cm"),
          strip.background = element_rect(fill = "grey90", colour = "black", linewidth = 0.45),
          strip.text = element_text(size = 12, colour = "black"),
          panel.grid = element_blank(), legend.position = "none",
          plot.margin = margin(6, 12, 18, 90))

  ggsave(file.path(output_dir, "FigS10_reconstructed.png"), p,
         width = 12, height = 6.7, dpi = 300, bg = "white")
  ggsave(file.path(output_dir, "FigS10_reconstructed.pdf"), p,
         width = 12, height = 6.7, bg = "white")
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
