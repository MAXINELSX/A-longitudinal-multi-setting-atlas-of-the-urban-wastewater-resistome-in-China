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

  folder <- figure_dir
  samples <- read.csv(file.path(folder, "S4_input.csv"), stringsAsFactors = FALSE)

  colours <- c(Hospital = "\u0023E06C75", WWTP = "\u00234E79A7",
               Community = "\u00236EC5C1", "Wet market" = "\u0023E9C95B")
  settings <- names(colours)

  fixed_letters <- as.matrix(read.table(header = FALSE, row.names = 1,
    colClasses = "character", na.strings = "-", text = "
\u0023      Total richness     Tier I richness
BJ      a  b  a  a         a  a  a  a
CQ      a  a  a  a         a  a  a  a
GY      a  b  ab ab        a  b  ab ab
GZ      ab a  b  ab        a  a  b  a
HF      a  a  a  a         a  b  b  b
HK      -  a  -  a         -  a  -  a
HR      a  a  ab b         a  a  ab b
NJ      a  a  a  a         a  a  a  a
SZ      a  ab a  b         a  ab ab b
XA      a  a  ab b         a  a  a  b
XM      a  a  a  a         a  a  a  a
ZB      a  a  a  a         a  a  a  a
"))

  outcomes <- c("total_richness", "tier1_richness")
  stopifnot(all(c("city", "setting", outcomes) %in% names(samples)))
  samples$city <- factor(samples$city, levels = rownames(fixed_letters))
  samples$setting <- factor(samples$setting, levels = settings)
  counts <- as.matrix(samples[outcomes])
  stopifnot(nrow(samples) > 0, !anyNA(samples[c("city", "setting")]),
            is.numeric(counts), all(is.finite(counts)),
            all(counts >= 0 & counts == floor(counts)))

  GeomRightViolin <- ggproto("GeomRightViolin", GeomViolin,
    setup_data = function(data, params) {
      data <- GeomViolin$setup_data(data, params)
      data$xmin <- data$x
      data
    },
    draw_key = draw_key_polygon
  )

  make_panel <- function(outcome, letters, tag, y_title, y_breaks) {
    dat <- data.frame(city = samples$city, setting = samples$setting,
                      richness = samples[[outcome]])
    dat$x <- as.integer(dat$setting)

    labels <- aggregate(richness ~ city + setting, data = dat, FUN = function(y) {
      c(mean = mean(y), q3 = unname(quantile(y, 0.75)), top = max(y))
    })
    labels$x <- as.integer(labels$setting)
    labels$letter <- letters[cbind(match(labels$city, rownames(letters)), labels$x)]
    stopifnot(!anyNA(labels$letter))
    span <- max(diff(range(dat$richness)), 1)
    labels$mean_label <- sprintf("%.1f", labels$richness[, "mean"])

    labels$mean_y <- pmax(labels$richness[, "q3"] + 0.30 * span,
                          labels$richness[, "top"] + 0.03 * span)
    letter_y <- max(labels$mean_y) + 0.10 * span
    y_upper <- max(letter_y + 0.10 * span, max(dat$richness) + 1)

    label_scale <- 0.70

    ggplot(dat, aes(x = x, y = richness, group = setting,
                    colour = setting, fill = setting)) +
      stat_ydensity(geom = GeomRightViolin, position = "identity", orientation = "x",
                    width = 0.54, scale = "area", trim = FALSE, alpha = 0.82, colour = NA) +
      geom_point(aes(x = x - 0.15),
                 position = position_jitter(width = 0.04, height = 0, seed = 20260920),
                 size = 0.9, alpha = 0.15, shape = 16, stroke = 0, show.legend = FALSE) +
      geom_boxplot(width = 0.082, fill = "white", outlier.shape = NA,
                   linewidth = 0.6, show.legend = FALSE) +
      stat_summary(fun = median, fun.min = median, fun.max = median, geom = "crossbar",
                   width = 0.06, linewidth = 0.6, show.legend = FALSE) +
      geom_text(data = labels, aes(x = x, y = mean_y, label = mean_label, colour = setting),
                size = 4.2 * label_scale, vjust = 0, inherit.aes = FALSE, show.legend = FALSE) +
      geom_text(data = labels, aes(x = x, label = letter, colour = setting),
                y = letter_y, size = 6.2 * label_scale, vjust = 0,
                inherit.aes = FALSE, show.legend = FALSE) +
      facet_wrap(~ city, ncol = 3, drop = FALSE) +
      scale_fill_manual(name = "Setting", values = colours, limits = settings, drop = FALSE) +
      scale_colour_manual(values = colours, limits = settings, guide = "none") +
      guides(fill = guide_legend(override.aes = list(colour = NA))) +
      scale_x_continuous(breaks = seq_along(settings), labels = settings,
                         expand = expansion(mult = c(0.04, 0.06))) +
      scale_y_continuous(limits = c(0, y_upper), breaks = y_breaks,
                         oob = scales::oob_keep, expand = expansion(0)) +
      coord_cartesian(ylim = c(0, y_upper), clip = "on") +
      labs(x = NULL, y = y_title, tag = tag) +
      theme_classic(base_size = 12) +
      theme(text = element_text(face = "plain"),
            panel.grid = element_blank(), axis.line = element_blank(),
            panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.65),
            strip.background = element_blank(),
            strip.text = element_text(face = "plain", colour = "black", size = 12),
            axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1, colour = "black",
                                       size = 13, margin = margin(t = 10)),
            axis.text.y = element_text(colour = "black", size = 13, margin = margin(r = 4)),
            axis.title.y = element_text(size = 14, margin = margin(r = 10)),
            axis.ticks = element_line(colour = "black", linewidth = 0.42),
            axis.ticks.length = grid::unit(0.13, "cm"),
            panel.spacing = grid::unit(0.6, "lines"),
            plot.tag = element_text(face = "plain", size = 13),
            plot.tag.position = c(0.02, 0.978),
            plot.margin = margin(0, 1, 0, 1))
  }

  all_panel <- make_panel("total_richness", fixed_letters[, 1:4], "a",
                          "Detected ARG subtypes per sample", c(0, 500, 1000))
  tier1_panel <- make_panel("tier1_richness", fixed_letters[, 5:8], "b",
                            NULL, seq(0, 100, 20))
  figure <- (wrap_plots(all_panel, tier1_panel, nrow = 1, guides = "collect") +
    plot_annotation(theme = theme(plot.margin = margin(0, 0, 1, 2)))) &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = grid::unit(0, "pt"))

  ggsave(file.path(folder, "Fig_S4.pdf"), figure, width = 17, height = 11.7,
         units = "in", bg = "white", useDingbats = FALSE)
  ggsave(file.path(folder, "Fig_S4.png"), figure, width = 17, height = 11.7,
         units = "in", dpi = 400, bg = "white")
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
