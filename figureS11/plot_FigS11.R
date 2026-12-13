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
  monthly <- read.delim(file.path(root, "monthly_panel_data.tsv"),
                        colClasses = c(rep("character", 3L), rep("numeric", 10L)),
                        check.names = FALSE, fileEncoding = "UTF-8")
  keys <- c("City", "Site", "YearMonth")
  type_levels_global <- names(monthly)[-(1:3)]
  stopifnot(identical(names(monthly)[1:3], keys), length(type_levels_global) == 10L,
            tail(type_levels_global, 1L) == "Others", !anyDuplicated(type_levels_global),
            !anyNA(monthly[keys]), !anyDuplicated(monthly[keys]))
  abundance <- as.matrix(monthly[type_levels_global])
  stopifnot(all(is.finite(abundance)), all(abundance >= 0))
  comp_month_full <- data.frame(
    City = rep(monthly$City, times = 10L),
    Site = rep(monthly$Site, times = 10L),
    YearMonth = rep(monthly$YearMonth, times = 10L),
    Type2 = factor(rep(type_levels_global, each = nrow(monthly)), levels = type_levels_global),
    mean_abd = as.vector(abundance)
  )

  site_order <- c("Hospital", "WWTP", "Community", "Wet market")
  city_order <- c("GY", "ZB", "BJ", "HF", "HR", "HK", "CQ", "GZ", "NJ", "SZ", "XA", "XM")

  month_levels <- c("202411", "202412", paste0("2025", sprintf("%02d", 1:12)))
  month_labels <- c("2024-11", "2024-12", paste0("2025-", sprintf("%02d", 1:12)))

  stopifnot(setequal(monthly$City, city_order), setequal(monthly$Site, site_order),
            all(monthly$YearMonth %in% month_levels))
  comp_month_full$YearMonth <- factor(comp_month_full$YearMonth, levels = month_levels, labels = month_labels)

  y_breaks <- 0:3
  y_limits <- c(0, 3)

  my_cols_cns <- c(
    "MLS" = "\u002374C2B3",
    "Aminoglycoside" = "\u00234E79A7",
    "Tetracycline" = "\u0023E8D98F",
    "Multidrug" = "\u00237E6BB5",
    "beta_lactam" = "\u00237DA34D",
    "Sulfonamide" = "\u0023C8A24B",
    "Chloramphenicol" = "\u0023B5658D",
    "Florfenicol" = "\u0023AFC7E8",
    "Trimethoprim" = "\u0023E39A9A",
    "Others" = "\u0023D0D0D0"
  )
  stopifnot(setequal(type_levels_global, names(my_cols_cns)))

  theme_nature <- function(base_size = 13) {
    theme_bw(base_size = base_size) +
      theme(
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        panel.grid.major = element_line(linewidth = 0.3, colour = "grey90"),
        panel.grid.minor = element_blank(),
        axis.line = element_blank(),
        strip.background = element_rect(fill = "white", colour = "black", linewidth = 0.8),
        strip.text = element_text(face = "plain", colour = "black"),
        legend.key = element_blank()
      )
  }

  plot_one_city_for_bigcombine <- function(city_i, comp_month_full) {

    dat_plot <- comp_month_full %>%
      filter(as.character(City) == city_i) %>%
      mutate(
        Site = factor(as.character(Site), levels = site_order)
      )

    if (nrow(dat_plot) == 0) {

      return(NULL)
    }

    p <- ggplot(dat_plot, aes(x = YearMonth, y = mean_abd, fill = Type2)) +
      geom_col(width = 0.74, colour = NA) +
      facet_wrap(
        ~ Site,
        ncol = 2,
        scales = "fixed", drop = FALSE
      ) +
      scale_fill_manual(
        values = my_cols_cns,
        limits = type_levels_global,
        drop = FALSE,
        name = "Type"
      ) +
      scale_x_discrete(limits = month_labels, drop = FALSE) +
      scale_y_continuous(
        breaks = y_breaks,
        labels = y_breaks,
        expand = c(0, 0)
      ) +
      coord_cartesian(ylim = y_limits) +
      labs(
        title = city_i,
        x = NULL,
        y = "Mean abundance (copies/cell)"
      ) +
      theme_nature(base_size = 10) +
      theme(
        plot.title = element_text(size = 13, face = "plain", hjust = 0.5, colour = "black"),
        strip.text = element_text(size = 9, face = "plain", colour = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 6.5, colour = "black"),
        axis.text.y = element_text(size = 7, colour = "black"),
        axis.title.y = element_text(size = 8, colour = "black"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.spacing = unit(0.45, "lines"),
        legend.position = "none",
        plot.margin = margin(3, 3, 3, 3)
      )

    return(p)
  }

  dummy_legend_df <- data.frame(
    YearMonth = factor(
      rep(month_labels[1], length(type_levels_global)),
      levels = month_labels
    ),
    Type2 = factor(type_levels_global, levels = type_levels_global),
    mean_abd = seq_along(type_levels_global)
  )

  p_legend_horizontal <- ggplot(
    dummy_legend_df,
    aes(x = YearMonth, y = mean_abd, fill = Type2)
  ) +
    geom_col() +
    scale_fill_manual(
      values = my_cols_cns,
      limits = type_levels_global,
      drop = FALSE,
      name = "Type"
    ) +
    guides(
      fill = guide_legend(
        title.position = "left",
        title.hjust = 0.5,
        nrow = 2,
        byrow = TRUE,
        keywidth = unit(0.45, "cm"),
        keyheight = unit(0.35, "cm")
      )
    ) +
    theme_void() +
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.title = element_text(
        size = 11,
        face = "plain",
        colour = "black"
      ),
      legend.text = element_text(
        size = 9,
        face = "plain",
        colour = "black"
      ),
      legend.key = element_blank(),
      legend.spacing.x = unit(0.15, "cm"),
      legend.spacing.y = unit(0.05, "cm"),
      legend.margin = margin(0, 0, 0, 0)
    )

  legend_type_horizontal <- cowplot::get_legend(p_legend_horizontal)

  cities <- sort(unique(as.character(comp_month_full$City)))
  plates <- lapply(split(cities, ceiling(seq_along(cities) / 6)), function(group) {
    plots <- lapply(group, plot_one_city_for_bigcombine, comp_month_full = comp_month_full)
    plot_grid(plotlist = plots, ncol = 3, align = "hv")
  })
  render_plates <- function(path, include_legend) {
    cairo_pdf(path, width = 18, height = 12, onefile = TRUE)
    on.exit(dev.off(), add = TRUE)
    print(if (include_legend) plot_grid(legend_type_horizontal, plates[[1]], ncol = 1,
                                       rel_heights = c(0.07, 0.93)) else plates[[1]])
    print(plates[[2]])
  }
  render_plates(file.path(root, "FigS11_city_panels.pdf"), FALSE)
  render_plates(file.path(root, "FigS11.pdf"), TRUE)
  # Export each page of the two-page figure as a separate PNG.
  save_page <- function(page, filename) {
    ragg::agg_png(file.path(root, filename), width = 18, height = 12,
                  units = "in", res = 384, background = "white")
    on.exit(grDevices::dev.off(), add = TRUE)
    print(page)
  }
  save_page(plot_grid(legend_type_horizontal, plates[[1]], ncol = 1,
                      rel_heights = c(0.07, 0.93)), "FigS11_1.png")
  save_page(plates[[2]], "FigS11_2.png")
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2", "dplyr", "cowplot", "grid")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
