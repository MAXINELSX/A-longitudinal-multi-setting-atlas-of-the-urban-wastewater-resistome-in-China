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

  type_key <- fread(file.path(root, "arg_type_labels.tsv"))
  city_key <- fread(file.path(root, "city_labels.tsv"))
  carrier_key <- fread(file.path(root, "carrier_labels.tsv"))
  setorder(type_key, plot_order)
  types <- type_key$ARG_type
  N <- length(types)
  # Panels a and c use within-type fractions (0 to 1).
  # Panel b contains log10 values rounded to two decimal places.
  a <- fread(file.path(root, "panel_a_carrier.tsv"))
  b <- fread(file.path(root, "panel_b_counts.tsv"))
  c <- fread(file.path(root, "panel_c_city.tsv"))
  stopifnot(!anyDuplicated(types), !anyNA(types),
            !anyDuplicated(b$ARG_type), setequal(b$ARG_type, types),
            is.numeric(b$log10_n_contigs), all(is.finite(b$log10_n_contigs)),
            all(b$log10_n_contigs >= 0))
  stack <- function(tab, group, order) {
    stopifnot(!anyDuplicated(tab[, c("ARG_type", group), with = FALSE]),
              setequal(tab$ARG_type, types), setequal(tab[[group]], order),
              is.numeric(tab$fraction), all(is.finite(tab$fraction)),
              all(tab$fraction >= 0 & tab$fraction <= 1),
              all(abs(tab[, sum(fraction), by = ARG_type]$V1 - 1) < 1e-10))
    tab[, plot_order := match(ARG_type, types)]
    tab[, stack_order := match(get(group), rev(order))]
    setorder(tab, plot_order, stack_order)
    tab[, pct := 100 * fraction]
    tab[, xmax := cumsum(pct), by=ARG_type]
    tab[, xmin := xmax - pct]
    tab[, y := N + 1L - plot_order]
  }
  stack(a, "Carrier", carrier_key$Carrier)
  stack(c, "City", city_key$City)
  b[, plot_order := match(ARG_type, types)]
  setorder(b, plot_order)
  b[, y := N + 1L - plot_order]

  base_theme <- theme_bw(base_size = 11, base_family = "Arial") +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(colour = "\u0023666666", linewidth = 0.45),
          axis.title.y = element_blank(),
          axis.title.x = element_text(size = 11, margin = margin(t = 5)),
          axis.text = element_text(colour = "\u0023555555"),
          axis.text.x = element_text(size = 9),
          axis.text.y = element_text(size = 11),
          axis.ticks = element_line(colour = "\u0023777777", linewidth = 0.3),
          axis.ticks.length = grid::unit(2, "pt"),
          plot.margin = margin(6, 5, 5, 5),
          legend.title = element_text(size = 10, face = "bold"),
          legend.text = element_text(size = 9),
          legend.key.height = grid::unit(11, "pt"),
          legend.key.width = grid::unit(12, "pt"),
          legend.spacing.y = grid::unit(4, "pt"),
          legend.margin = margin(0, 0, 0, 0))
  y_axis <- function(show_labels = FALSE) {
    scale_y_continuous(limits = c(0.4, N + 0.6), breaks = seq_len(N),
                       labels = if (show_labels) rev(types) else NULL,
                       expand = c(0, 0))
  }
  pct_axis <- function() scale_x_continuous(limits = c(-5, 105),
                                           breaks = seq(0, 100, 25), expand = c(0, 0))
  hidden_y <- theme(axis.ticks.y = element_blank(), axis.text.y = element_blank())

  pa <- ggplot(a, aes(xmin = xmin, xmax = xmax, ymin = y - .42, ymax = y + .42,
                     fill = Carrier)) +
    geom_rect(colour = NA) + pct_axis() + y_axis(TRUE) +
    scale_fill_manual(values = setNames(carrier_key$color, carrier_key$Carrier),
                      breaks = carrier_key$Carrier, name = "Carrier") +
    guides(fill = guide_legend(order = 1)) +
    labs(x = "Genetic compartment composition (%)") + base_theme

  # The bar endpoints are already on the log10 scale. Keep the original tick labels.
  pb <- ggplot(b, aes(xmin = 0, xmax = log10_n_contigs, ymin = y - .42, ymax = y + .42,
                     fill = ARG_type)) +
    geom_rect(colour = NA) + y_axis() +
    scale_x_continuous(limits = c(log10(0.55), 6), breaks = c(0, 2, 4, 6),
                       labels = c("1", "100", "10,000", "1,000,000"), expand = c(0, 0)) +
    scale_fill_manual(values = setNames(type_key$color, type_key$ARG_type),
                      breaks = rev(type_key[show_in_legend == 1L, ARG_type]),
                      name = "ARG type") +
    guides(fill = guide_legend(order = 2)) +
    labs(x = "Number of ARG-carrying contigs (log10 scale)") + base_theme + hidden_y

  pc <- ggplot(c, aes(xmin = xmin, xmax = xmax, ymin = y - .42, ymax = y + .42,
                     fill = City)) +
    geom_rect(colour = NA) + pct_axis() + y_axis() +
    scale_fill_manual(values = setNames(city_key$color, city_key$City),
                      breaks = city_key$City, name = "City") +
    guides(fill = guide_legend(order = 3)) +
    labs(x = "City composition (%)") + base_theme + hidden_y

  fig <- (pa | pb | pc) + plot_layout(widths = c(1, 1, 1), guides = "collect") +
    plot_annotation(tag_levels = "a", theme = theme(plot.tag = element_text(size = 13)))
  fig <- fig & theme(legend.position = "right", legend.box = "vertical")
  ggsave(file.path(root, "S9_reproduced.png"), fig, width = 16.5, height = 11.67,
         units = "in", dpi = 300, bg = "white")
  ggsave(file.path(root, "S9_reproduced.pdf"), fig, width = 16.5, height = 11.67,
         units = "in", device = cairo_pdf, bg = "white")
  ggsave(file.path(root, "S9_reproduced.svg"), fig, width = 16.5, height = 11.67,
         units = "in", device = grDevices::svg, bg = "white")
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("data.table", "ggplot2", "patchwork")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
