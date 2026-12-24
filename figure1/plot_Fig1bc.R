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
  figure_args <- if (is.null(caller)) commandArgs(trailingOnly = TRUE) else character()

  city_palette <- c(
    BJ = "\u00234E79A7", CQ = "\u0023E06C75", GY = "\u00236CBF84", GZ = "\u00236EC5C1",
    HF = "\u0023F3A64A", HK = "\u0023E9C95B", HR = "\u0023B38BCB", NJ = "\u0023C08F5A",
    SZ = "\u00238FD0C7", XA = "\u0023F6A6B2", XM = "\u00239AD97C", ZB = "\u0023D8B4D8"
  )
  site_palette <- c(
    Hospital = "\u0023E06C75", WWTP = "\u00234E79A7",
    Community = "\u00236EC5C1", `Wet Market` = "\u0023E9C95B"
  )
  site_order <- names(site_palette)

  theme_fig1 <- function(base_size = 10) {
    theme_classic(base_size = base_size, base_family = "sans") +
      theme(
        text = element_text(colour = "black"),
        axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35),
        axis.ticks.length = unit(0.10, "cm"),
        strip.background = element_blank(),
        strip.text = element_text(size = base_size),
        panel.grid = element_blank(),
        legend.key = element_blank(),
        plot.margin = margin(5, 5, 5, 5)
      )
  }

  plot_panels_bc <- function(meta) {
    observed_cities <- names(sort(table(as.character(meta$City_Code)), decreasing = TRUE))
    meta$City_Plot <- factor(as.character(meta$City_Code), levels = rev(observed_cities))
    meta$Sample_Type <- factor(as.character(meta$Sample_Type), levels = site_order)

    monthly <- meta %>%
      count(Sample_Type, City_Plot, Month_Plot_Date, name = "Sample_Count")
    month_breaks <- sort(unique(monthly$Month_Plot_Date))
    month_labels <- function(x) {
      labels <- month.abb[as.integer(format(x, "%m"))]
      show_year <- format(x, "%m") == "01" | x == min(month_breaks)
      labels[show_year] <- paste0(labels[show_year], "\n", format(x[show_year], "%Y"))
      labels
    }
    p_month <- ggplot(monthly,
                      aes(x = Month_Plot_Date, y = City_Plot)) +
      geom_point(aes(size = Sample_Count, colour = Sample_Type), alpha = 0.85) +
      facet_wrap(~ Sample_Type, nrow = 1, drop = FALSE) +
      scale_colour_manual(values = site_palette, breaks = site_order,
                          name = "Setting", drop = FALSE) +
      scale_size_continuous(range = c(1.0, 3.4),
                            limits = c(1, max(15, monthly$Sample_Count)),
                            breaks = c(1, 5, 10), name = "Sample count") +
      scale_x_date(breaks = month_breaks, labels = month_labels,
                   expand = expansion(mult = c(0.025, 0.025))) +
      labs(x = NULL, y = NULL, tag = "b") +
      theme_fig1(9.5) +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5,
                                       size = 7.7),
            axis.text.y = element_text(size = 9.5),
            strip.text = element_text(size = 9.5),
            panel.spacing.x = unit(0.15, "cm"),
            legend.position = "bottom",
            legend.direction = "horizontal",
            legend.box = "horizontal",
            legend.title = element_text(size = 8),
            legend.text = element_text(size = 8),
            legend.key.width = unit(0.27, "cm"),
            plot.tag = element_text(size = 19, face = "plain")) +
      guides(colour = guide_legend(order = 1, nrow = 2,
                                   override.aes = list(size = 2.6, alpha = 1)),
             size = guide_legend(order = 2, nrow = 1,
                                 override.aes = list(colour = "black", alpha = 1)))

    sample_stack <- meta %>%
      count(Sample_Type, City_Code, name = "Sample_Count") %>%
      mutate(City_Code = factor(as.character(City_Code), levels = names(city_palette)))
    sample_total <- sample_stack %>%
      group_by(Sample_Type) %>%
      summarise(Total = sum(Sample_Count), .groups = "drop")
    p_sample_bar <- ggplot(sample_stack,
                           aes(x = Sample_Type, y = Sample_Count, fill = City_Code)) +
      geom_col(width = 0.83, position = position_stack(reverse = TRUE)) +
      geom_text(data = sample_total,
                aes(x = Sample_Type, y = Total, label = as.character(Total)),
                inherit.aes = FALSE, vjust = -0.30, size = 3.0) +
      scale_fill_manual(values = city_palette, breaks = names(city_palette),
                        name = "City", drop = FALSE) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.12)),
                         labels = scales::comma_format()) +
      labs(title = "Sample counts", x = NULL, y = NULL) +
      theme_fig1(9.5) +
      theme(plot.title = element_text(hjust = 0.5, size = 10),
            axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
            legend.position = "bottom", legend.title = element_text(size = 8),
            legend.text = element_text(size = 7),
            legend.key.size = unit(0.20, "cm")) +
      guides(fill = guide_legend(nrow = 2, byrow = TRUE))

    depth <- meta %>%
      filter(is.finite(Post_QC_Gbp), Post_QC_Gbp > 0) %>%
      mutate(Log_Depth = log10(Post_QC_Gbp))
    if (!nrow(depth)) stop("No positive Post_QC_Gbp values for panel c.")
    p_depth <- ggplot(depth,
                      aes(x = Log_Depth, y = City_Plot, colour = Sample_Type)) +
      geom_boxplot(width = 0.42, outlier.shape = NA, fill = NA, linewidth = 0.40) +
      geom_point(size = 0.75, alpha = 0.32,
                 position = position_jitter(width = 0, height = 0.10, seed = 2614)) +
      facet_wrap(~ Sample_Type, nrow = 1, drop = FALSE) +
      scale_colour_manual(values = site_palette, breaks = site_order,
                          drop = FALSE) +
      scale_x_continuous(breaks = c(1.3, 1.5, 1.7),
                         labels = function(x) sprintf("%.1f", x),
                         expand = expansion(mult = c(0.03, 0.05))) +
      scale_y_discrete(drop = FALSE) +
      labs(x = expression(log[10] * "(Clean bases [Gbp])"), y = NULL, tag = "c") +
      theme_fig1(9.5) +
      theme(axis.text.y = element_text(size = 9.5),
            axis.text.x = element_text(size = 8.5),
            strip.text = element_blank(),
            panel.spacing.x = unit(0.15, "cm"),
            legend.position = "none",
            plot.tag = element_text(size = 19, face = "plain"))

    depth_stack <- depth %>%
      group_by(Sample_Type, City_Code) %>%
      summarise(Total_TBp = sum(Post_QC_Gbp) / 1000, .groups = "drop") %>%
      mutate(City_Code = factor(as.character(City_Code), levels = names(city_palette)))
    depth_total <- depth_stack %>%
      group_by(Sample_Type) %>%
      summarise(Total = sum(Total_TBp), .groups = "drop")
    p_depth_bar <- ggplot(depth_stack,
                          aes(x = Sample_Type, y = Total_TBp, fill = City_Code)) +
      geom_col(width = 0.83, position = position_stack(reverse = TRUE)) +
      geom_text(data = depth_total,
                aes(x = Sample_Type, y = Total, label = sprintf("%.1f", Total)),
                inherit.aes = FALSE, vjust = -0.30, size = 3.0) +
      scale_fill_manual(values = city_palette, breaks = names(city_palette),
                        drop = FALSE) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
      labs(title = "Total clean bases (Tbp)", x = NULL, y = NULL) +
      theme_fig1(9.5) +
      theme(plot.title = element_text(hjust = 0.5, size = 10),
            axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
            legend.position = "none")

    shared_legend <- cowplot::get_legend(p_month)
    city_legend <- cowplot::get_legend(p_sample_bar)
    row_b <- cowplot::plot_grid(p_month + theme(legend.position = "none"),
                                p_sample_bar + theme(legend.position = "none"),
                                nrow = 1, rel_widths = c(3.55, 1.05),
                                align = "h", axis = "tb")
    row_c <- cowplot::plot_grid(p_depth, p_depth_bar, nrow = 1,
                                rel_widths = c(3.55, 1.05), align = "h", axis = "tb")
    legend_row <- cowplot::plot_grid(shared_legend, city_legend, nrow = 1,
                                     rel_widths = c(3.55, 1.05))
    list(b = row_b, c = row_c, legends = legend_row)
  }

  args <- figure_args
  script_dir <- figure_dir
  input <- if (length(args)) args[[1L]] else file.path(script_dir, "Fig1bc_minimal.csv")
  if (!file.exists(input)) stop("Sequencing input not found: ", input)

  meta <- read.csv(input, stringsAsFactors = FALSE, na.strings = c("", "NA"),
                   colClasses = c(City = "character", Sample_Type = "character",
                                  Month = "character", Post_QC_Gbp = "numeric"))
  stopifnot(all(c("City", "Sample_Type", "Month", "Post_QC_Gbp") %in% names(meta)),
            nrow(meta) > 0L,
            all(meta$City %in% names(city_palette)), all(meta$Sample_Type %in% site_order),
            all(grepl("^[0-9]{4}-(0[1-9]|1[0-2])$", meta$Month)),
            !any(is.infinite(meta$Post_QC_Gbp)),
            !any(meta$Post_QC_Gbp < 0, na.rm = TRUE))

  meta$City_Code <- factor(meta$City, levels = names(city_palette))
  meta$Month_Plot_Date <- as.Date(paste0(meta$Month, "-15"), format = "%Y-%m-%d")
  panels <- plot_panels_bc(meta)

  row_heights <- c(b = 1.12, c = 1.12, legends = 0.26, bottom = 1.55)
  selected_heights <- row_heights[c("b", "c", "legends")]
  height_pt <- round(72 * 10.8 * sum(selected_heights) / sum(row_heights))
  fig1bc <- cowplot::plot_grid(panels$b, panels$c, panels$legends, ncol = 1,
                               rel_heights = selected_heights)
  output <- file.path(dirname(input), "Fig1bc.pdf")
  ggsave(output, plot = fig1bc, width = 14.2, height = height_pt / 72,
         units = "in", device = grDevices::cairo_pdf, bg = "white")
  if (interactive()) print(fig1bc)

})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2", "dplyr", "cowplot", "grid")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
