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

  root <- figure_dir
  result_dir <- file.path(root, "results")
  figure_dir <- file.path(root, "figures")
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  axes <- read.csv(file.path(result_dir, "S2_axes_and_tests.csv"), stringsAsFactors = FALSE)

  sample_colors <- c(Hospital = "\u0023E06C75", WWTP = "\u00234E79A7", Community = "\u00236EC5C1", "Wet Market" = "\u0023E9C95B")
  site_colors <- c(Community = "\u002354B8B1", Hospital = "\u0023D95F5F", "Wet Market" = "\u0023D8AE2D", WWTP = "\u00234C78A8")
  site_labels <- c(Hospital = "Hospital", WWTP = "WWTP", Community = "Community", "Wet Market" = "Wet market")
  read_coordinates <- function(panel) {
    read.csv(file.path(result_dir, paste0(panel, "_coordinates.csv")), stringsAsFactors = FALSE)
  }
  axis_title <- function(number, pct) sprintf("PCoA%d (%.1f%%)", number, pct)

  city_panel <- function(dat, info) {
    dat$Setting <- factor(dat$Setting, levels = names(sample_colors))
    group_n <- table(dat$Setting)
    ellipses <- dat[dat$Setting %in% names(group_n)[group_n >= 3], , drop = FALSE]
    p_label <- sprintf("%.3f", info$P_raw)
    r_label <- sprintf("%.4f", info$R2)
    subtitle <- bquote(italic(P) == .(p_label) * "," ~~ italic(R)^2 == .(r_label))
    ggplot(dat, aes(PC1, PC2, colour = Setting)) +
      stat_ellipse(data = ellipses, aes(group = Setting), type = "norm", level = 0.68,
                   linewidth = 0.55, alpha = 0.20, show.legend = FALSE) +
      geom_point(size = 2.3, alpha = 0.90, show.legend = TRUE) +
      scale_colour_manual(values = sample_colors, limits = names(sample_colors), breaks = names(sample_colors),
                          labels = unname(site_labels[names(sample_colors)]), drop = FALSE, name = "Site type") +
      labs(title = info$Scope, subtitle = subtitle, x = axis_title(1, info$PC1_pct), y = axis_title(2, info$PC2_pct)) +
      coord_equal(clip = "off") + theme_classic(base_size = 12, base_family = "sans") +
      theme(axis.line = element_line(linewidth = 0.55, colour = "black"),
            axis.ticks = element_line(linewidth = 0.5), axis.title = element_text(size = 12),
            axis.text = element_text(size = 10, colour = "black"),
            plot.title = element_text(size = 13, face = "plain"),
            plot.subtitle = element_text(size = 10.5, margin = margin(b = 7)),
            plot.margin = margin(8, 10, 8, 10), legend.position = "bottom",
            legend.text = element_text(size = 11), legend.title = element_text(size = 11)) +
      guides(colour = guide_legend(nrow = 1, override.aes = list(size = 3, alpha = 1)))
  }

  city_grid <- function(panel) {
    dat <- read_coordinates(panel)
    info <- axes[axes$Panel == panel, , drop = FALSE]
    stopifnot(nrow(info) == 12L, setequal(dat$City, info$Scope))
    parts <- lapply(seq_len(nrow(info)), function(i) {
      city_panel(dat[dat$City == info$Scope[i], , drop = FALSE], info[i, , drop = FALSE])
    })
    wrap_plots(parts, ncol = 3, nrow = 4, guides = "collect") & theme(legend.position = "bottom")
  }

  site_panel <- function(panel) {
    dat <- read_coordinates(panel)
    info <- axes[axes$Panel == panel, , drop = FALSE]
    stopifnot(nrow(info) == 1L, !anyDuplicated(dat$Site), nrow(dat) == info$N)
    dat$Setting <- factor(dat$Setting, levels = names(site_colors))
    p_label <- if (info$P_raw < 0.001) "P < 0.001" else sprintf("P = %.3f", info$P_raw)
    label <- sprintf("Site-level PERMANOVA (blocked by city)\nSetting: R\u00b2 = %.3f, %s", info$R2, p_label)
    ggplot(dat, aes(PC1, PC2, colour = Setting)) +
      stat_ellipse(aes(group = Setting), type = "norm", level = 0.68, linewidth = 0.7,
                   alpha = 0.28, show.legend = FALSE) +
      geom_point(size = 2.4, alpha = 0.92) +
      annotate("text", x = -Inf, y = Inf, label = label, hjust = -0.025, vjust = 1.15,
               size = 3.25, lineheight = 1.12, family = "sans") +
      scale_colour_manual(values = site_colors, breaks = names(site_colors),
                          labels = unname(site_labels[names(site_colors)]), name = "Setting", drop = FALSE) +
      labs(x = axis_title(1, info$PC1_pct), y = axis_title(2, info$PC2_pct)) +
      coord_equal() + theme_classic(base_size = 12, base_family = "sans") +
      theme(axis.text = element_text(colour = "black"), axis.line = element_line(colour = "black"),
            plot.margin = margin(8, 10, 8, 10),
            legend.title = element_text(size = 11), legend.text = element_text(size = 10))
  }

  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  save_figure <- function(plot, name, width, height) {
    ggsave(file.path(figure_dir, paste0(name, ".pdf")), plot, width = width, height = height,
           units = "in", device = pdf_device, bg = "white")
    ggsave(file.path(figure_dir, paste0(name, ".png")), plot, width = width, height = height,
           units = "in", dpi = 300, bg = "white")
  }

  a <- city_grid("S2a")
  b <- city_grid("S2b")
  c_panel <- site_panel("S2c")
  d <- site_panel("S2d")
  save_figure(a, "S2a", 11.69, 14)
  save_figure(b, "S2b", 11.69, 14)
  save_figure(c_panel, "S2c", 7.2, 5.5)
  save_figure(d, "S2d", 7.2, 5.5)

  tag_panel <- function(plot, label) {
    grob <- if (inherits(plot, "patchwork")) patchworkGrob(plot) else ggplotGrob(plot)
    wrap_elements(full = grob) + labs(tag = label) +
      theme(plot.tag = element_text(size = 21, face = "bold"), plot.tag.position = "topleft",
            plot.margin = margin(4, 3, 2, 4))
  }
  all_panels <- wrap_plots(tag_panel(a, "a"), tag_panel(b, "b"),
                           tag_panel(c_panel, "c"), tag_panel(d + theme(legend.position = "none"), "d"),
                           ncol = 2, heights = c(14, 6.2))
  save_figure(all_panels, "S2abcd", 23.38, 20.2)

})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2", "patchwork")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
