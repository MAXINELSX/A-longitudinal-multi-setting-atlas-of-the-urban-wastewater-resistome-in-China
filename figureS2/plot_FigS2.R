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

  INPUT_XLSX <- file.path(figure_dir, "input", "Genus_Species_rarefaction.xlsx")
  OUTPUT_DIR <- file.path(figure_dir, "figures")
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  FIGURE_WIDTH <- 11.8       # inches
  FIGURE_HEIGHT <- 8.3
  PNG_DPI <- 400
  INSET_POSITION <- c(x = 0.35, y = 0.13, width = 0.635, height = 0.64)

  # Color palettes
  city_palette <- c(
    "BJ" = "#4E79A7", "CQ" = "#E06C75", "GY" = "#6CBF84",
    "GZ" = "#6EC5C1", "HF" = "#F3A64A", "HK" = "#E9C95B",
    "HR" = "#B38BCB", "NJ" = "#C08F5A", "SZ" = "#8FD0C7",
    "XA" = "#F6A6B2", "XM" = "#9AD97C", "ZB" = "#D8B4D8"
  )
  site_palette <- c(
    "Community" = "#6EC5C1", "Hospital" = "#E06C75",
    "Wet market" = "#E9C95B", "WWTP" = "#4E79A7"
  )
  setting_order <- c("Hospital", "WWTP", "Community", "Wet market")


  read_points <- function(sheet, groups) {
    tab <- as.data.frame(readxl::read_xlsx(
      INPUT_XLSX, sheet = sheet, .name_repair = "minimal"
    ), check.names = FALSE)
    stopifnot(identical(names(tab)[1], "Number_of_Samples"), all(groups %in% names(tab)))
    x <- tab[[1]]
    rows <- lapply(groups, function(g) {
      y <- tab[[g]]
      # Omit blank cells beyond each curve's endpoint.
      keep <- which(!is.na(y))
      stopifnot(length(keep) > 0L, all(x[keep] == seq_along(keep)), all(is.finite(y[keep])))
      data.frame(group = g, n_samples = x[keep], expected_richness = y[keep])
    })
    ans <- do.call(rbind, rows)
    ans$group <- factor(ans$group, levels = groups)
    rownames(ans) <- NULL
    ans
  }


  draw_taxon_plot <- function(settings, cities, rank) {
    ylab <- if (rank == "Genus") "Number of Genera" else "Number of Species"

    main <- ggplot(settings, aes(n_samples, expected_richness, colour = group)) +
      geom_line(linewidth = 1.15, linetype = "dashed", lineend = "round") +
      scale_colour_manual(values = site_palette, name = "Setting", breaks = setting_order) +
      scale_x_continuous(limits = c(0, max(settings$n_samples)),
        labels = scales::label_comma(), expand = expansion(mult = c(0.005, 0.025))) +
      scale_y_continuous(limits = c(0, max(settings$expected_richness) * 1.05),
        labels = function(x) ifelse(x == 0, "", scales::comma(x)), expand = expansion(mult = c(0, 0))) +
      labs(x = "Number of Samples", y = ylab) +
      theme_classic(base_size = 21) + theme(
        axis.line = element_line(linewidth = 0.6),
        axis.title.y = element_text(size = 30),
        axis.title.x = element_text(size = 21),
        axis.text = element_text(size = 21, colour = "black"),
        legend.position = "inside", legend.position.inside = c(0.045, 0.035),
        legend.justification = c(0, 0), legend.text = element_text(size = 17),
        legend.title = element_text(size = 17, face = "bold"),
        legend.background = element_rect(fill = "white", colour = NA),
        legend.key.width = grid::unit(0.9, "cm"),
        plot.margin = margin(33, 16, 8, 18)
      )

    inset <- ggplot(cities, aes(n_samples, expected_richness, colour = group)) +
      geom_line(linewidth = 0.75, linetype = "dashed", lineend = "round") +
      scale_colour_manual(values = city_palette, name = "City", breaks = names(city_palette)) +
      scale_x_continuous(limits = c(0, max(cities$n_samples)),
        labels = scales::label_comma(), expand = expansion(mult = c(0.005, 0.025))) +
      scale_y_continuous(labels = scales::label_comma(),
        expand = expansion(mult = c(0.03, 0.05))) +
      labs(x = "Number of Samples", y = ylab) + theme_classic(base_size = 14) +
      theme(
        axis.line = element_line(linewidth = 0.45),
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 16, colour = "black"),
        legend.position = "right", legend.text = element_text(size = 14),
        legend.title = element_text(size = 15, face = "bold"),
        legend.key.height = grid::unit(0.34, "cm"),
        legend.key.width = grid::unit(0.65, "cm"),
        legend.spacing.y = grid::unit(0, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(6, 6, 6, 6)
      )

    cowplot::ggdraw(main) + cowplot::draw_plot(inset,
      x = INSET_POSITION[["x"]], y = INSET_POSITION[["y"]],
      width = INSET_POSITION[["width"]], height = INSET_POSITION[["height"]])
  }

  # A panel consists of the four setting curves and an inset with the 12 cities.
  make_panel <- function(rank, tag) {
    settings <- read_points(paste0(rank, "_setting"), setting_order)
    cities <- read_points(paste0(rank, "_city"), names(city_palette))
    stopifnot(nrow(settings) == 2614L, nrow(cities) == 2614L)
    message("  ", rank, " | ", nrow(settings), " setting points, ", nrow(cities), " city points")
    draw_taxon_plot(settings, cities, rank) +
      cowplot::draw_plot_label(tag, x = 0.014, y = 0.965, hjust = 0, vjust = 1,
                               size = 32, fontface = "bold")
  }
  save_panel <- function(plot, stem, panels = 1) {
    path <- file.path(OUTPUT_DIR, stem)
    ggsave(paste0(path, ".pdf"), plot, width = FIGURE_WIDTH * panels, height = FIGURE_HEIGHT,
           units = "in", device = grDevices::cairo_pdf, bg = "white")
    ggsave(paste0(path, ".png"), plot, width = FIGURE_WIDTH * panels, height = FIGURE_HEIGHT,
           units = "in", dpi = PNG_DPI, device = ragg::agg_png, bg = "white")
  }
  species <- make_panel("Species", "a")
  genera <- make_panel("Genus", "b")
  save_panel(species, "FigS2a")
  save_panel(genera, "FigS2b")
  save_panel(cowplot::plot_grid(species, genera, nrow = 1), "FigS2ab", 2)
  invisible(NULL)
})(), envir = base::new.env(parent = base::asNamespace("ggplot2")))
