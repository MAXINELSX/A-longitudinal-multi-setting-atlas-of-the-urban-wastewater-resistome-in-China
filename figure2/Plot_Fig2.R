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

  draw_fig2_from_data <- function(data_dir, output) {
    source(file.path(dirname(data_dir),"d","fig2d_statistics.R"), local=TRUE)
    infile <- function(panel, name) file.path(data_dir, panel, name)
    read_table <- function(panel, name) {
      as.data.frame(readr::read_csv(infile(panel, name), show_col_types = FALSE))
    }
    settings <- c("Hospital", "WWTP", "Community", "Wet market")
    site_col <- setNames(c("\u0023E06C75", "\u00234E79A7", "\u00236EC5C1", "\u0023E9C95B"), settings)
    region_col <- c(Africa="\u00236CBF84", Oceania="\u0023B38BCB", "South America"="\u0023F6A6B2",
                    Asia="\u0023F3A64A", Europe="\u0023999999", "North America"="\u00236EC5C1",
                    "This Study"="\u0023E15759", "Hong Kong"="\u0023E9C95B")
    arg_colours <- c(
      Aminoglycoside="\u00234E79A7", "Antibacterial fatty acid"="\u00237FB8B5", Bacitracin="\u0023D6B97A",
      Bicyclomycin="\u00238BCB88", Bleomycin="\u0023E39B76", Chloramphenicol="\u0023B5658D",
      Defensin="\u0023B7D989", Edeine="\u00238FB6E8", Factumycin="\u0023D17C98", Florfenicol="\u0023AFC7E8",
      Fosfomycin="\u0023B7E0E5", "Fusidic acid"="\u0023E6BAC4", MLS="\u002374C2B3", Multidrug="\u00237E6BB5",
      Mupirocin="\u00235F9EA0", Novobiocin="\u002372B77E", "Other peptide antibiotics"="\u00239FD58A",
      "Pleuromutilin/Tiamulin"="\u0023E4CF62", Polymyxin="\u002375C0C1", Puromycin="\u00239DBDE0",
      Quinolone="\u00239A84D6", Rifamycin="\u0023A9C98A", Streptothricin="\u00236DBDE3",
      Sulfonamide="\u0023C8A24B", "Tetracenomycin C"="\u0023D8BB92", Tetracycline="\u0023E8D98F",
      Trimethoprim="\u0023E39A9A", Tunicamycin="\u00239AA3A8", Vancomycin="\u0023AFC9A0",
      "Beta-lactam"="\u00237DA34D", Unclassified="\u0023BDBDBD")

    panel_a <- function() {
      d <- read_table("a", "input.csv")

      cols <- c(MLS = "\u002374C2B3", Aminoglycoside = "\u00234E79A7", Tetracycline = "\u0023E8D98F",
                Multidrug = "\u00237E6BB5", beta_lactam = "\u00237DA34D", Sulfonamide = "\u0023C8A24B",
                Others = "\u0023D0D0D0", Bacitracin = "\u0023D6B97A", Polymyxin = "\u002375C0C1",
                Chloramphenicol = "\u0023B5658D")
      cities <- c("SZ", "GZ", "XM", "GY", "HF", "XA", "CQ", "ZB", "HR", "NJ", "BJ", "HK")
      settings <- c("Hospital", "WWTP", "Community", "Wet Market")
      long <- cbind(d[rep(seq_len(nrow(d)), times = length(cols)), c("site", "city")],
                    stack(d[names(cols)]))
      long$city <- factor(long$city, levels = cities)
      long$site <- factor(long$site, levels = settings)

      ggplot(long, aes(city, values, fill = ind)) +
        geom_col(width = .75) +
        facet_wrap(~site, ncol = 2, scales = "free_x") +
        scale_fill_manual("ARG types", values = cols,
                          labels = function(x) sub("beta_lactam", "Beta-lactam", x)) +
        labs(x = NULL, y = "Mean abundance (copies/cell)") +
        guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
        theme_bw(base_size = 9.5) +
        theme(panel.grid = element_blank(), strip.background = element_rect(fill = "white"),
              axis.text.x = element_text(angle = 60, hjust = 1), legend.position = "bottom", legend.key.width = grid::unit(.24, "in"),
              legend.margin = margin(0, 0, 0, 0), legend.text = element_text(size = 7.4))
    }

    cloud <- function(panel, palette, value, group, y_title) {
      d <- read_table(panel, "input.csv")
      labs <- read_table(panel, "labels.csv")
      labs <- labs[match(names(palette), labs$Group), ]
      d$group <- factor(d[[group]], names(palette))
      d$x <- as.integer(d$group)
      d$y <- d[[value]]
      labs$x <- seq_along(palette)
      stopifnot(!anyNA(d$group), all(as.integer(table(d$group)) == labs$N))
      points <- d
      if (panel == "d") {
        checks <- fig2d_statistics(d, setNames(labs$Letter, labs$Group))
        stopifnot(checks$kruskal$N == 5010L, sum(d$Show_point) == 5010L)
        stopifnot(isTRUE(all.equal(as.numeric(checks$groups$Mean), as.numeric(labs$Mean), tolerance = 1e-10)))
        points <- d[d$Show_point, , drop = FALSE]
      }
      means <- tapply(d$y, d$group, mean)
      labs$mean_text <- sprintf(if (panel == "b") "%.1f" else "%.2f", means[labs$Group])

      dens <- ggplot_build(ggplot(d, aes(x, y, group = group)) +
        geom_violin(trim = FALSE, scale = "area"))$data[[1]]
      width <- if (panel == "d") .31 else .162
      polygons <- do.call(rbind, lapply(split(dens, dens$group), function(z) {
        x <- as.numeric(z$x)
        data.frame(x = c(x + width * z$violinwidth, rev(x)), y = c(z$y, rev(z$y)),
                   group = names(palette)[z$group[1]])
      }))
      if (panel == "d") {
        curves <- lapply(split(d$y, d$group), density, from = 0, to = 10, n = 1024)
        peak <- max(vapply(curves, function(z) max(z$y), numeric(1)))
        polygons <- do.call(rbind, lapply(seq_along(curves), function(i) {
          z <- curves[[i]]
          data.frame(x = c(i, i + width * z$y / peak, i), y = c(0, z$x, 10), group = names(curves)[i])
        }))
      }
      if (panel == "b") {
        span <- diff(range(d$y))
        labs$mean_y <- as.numeric(tapply(d$y, d$group, quantile, .75)) + .30 * span
        labs$letter_y <- max(labs$mean_y) + .10 * span
        top <- labs$letter_y[1] + .08 * span
        breaks <- c(0, 500, 1000)
      } else {
        top <- 10
        labs$mean_y <- if (panel == "d") 9.04 else 8.8
        labs$letter_y <- if (panel == "d") 9.63 else 9.4
        breaks <- seq(0, 10, 2)
      }

      character_size <- if (panel == "d") 2.8 else 3.4
      ggplot() +
        geom_polygon(data = polygons, aes(x, y, group = group, fill = group), alpha = .82) +
        geom_point(data = points, aes(x - width/2, y, colour = group),
          position = position_jitter(width = width/6, height = 0, seed = 42),
          size = .68, shape = 16, alpha = .16) +
        geom_boxplot(data = d, aes(x, y, group = group, colour = group),
          width = width * .28, fill = "white", outlier.shape = NA, linewidth = .45) +
        geom_text(data = labs, aes(x, mean_y, label = mean_text, colour = Group),
                  vjust = 0, size = character_size) +
        geom_text(data = labs, aes(x, letter_y, label = Letter, colour = Group),
                  vjust = 0, size = character_size) +
        scale_x_continuous(breaks = seq_along(palette), labels = names(palette)) +
        scale_y_continuous(breaks = breaks, expand = expansion(0)) +
        scale_fill_manual(values = palette) + scale_colour_manual(values = palette) +
        coord_cartesian(ylim = c(0, top)) +
        ggplot2::labs(x = NULL, y = y_title) +
        theme_bw(base_size = 10) +
        theme(panel.grid = element_blank(), legend.position = "none", axis.text = element_text(colour = "black"),
              axis.text.x = element_text(angle = 30, hjust = 1))
    }

    panel_e <- function() {
      d <- read_table("e", "Fig2e.csv")
      d$Setting <- factor(d$Setting, levels = settings)
      d$core <- with(d, Prevalence_pct >= 70 & Mean_copies_per_cell >= 1e-5)
      baseline <- 1.801e-9
      d$plot_y <- ifelse(d$Mean_copies_per_cell == 0, baseline, d$Mean_copies_per_cell)
      labels <- subset(d, !is.na(Label))

      labels$Label <- vapply(labels$Label, function(x) paste(strwrap(x, width = 29), collapse = "\n"), character(1))
      ggplot(d, aes(Prevalence_pct, plot_y)) +
        geom_point(aes(colour = ARG_class, alpha = core), size = 1.3, stroke = 0) +
        geom_vline(xintercept = 70, linetype = 2, linewidth = .4, colour = "grey65") +
        geom_hline(yintercept = 1e-5, linetype = 2, linewidth = .4, colour = "grey65") +
        ggrepel::geom_text_repel(max.time = Inf, max.iter = 10000, data = labels, aes(label = Label), size = 2.15,
          seed = 123, box.padding = .24, point.padding = .10, min.segment.length = 0,
          nudge_x = -12, segment.colour = "grey55", segment.size = .22, max.overlaps = Inf) +
        facet_wrap(~Setting, ncol = 2) +
        scale_x_continuous(breaks = seq(0, 100, 20), expand = expansion(mult = c(.01, .02))) +
        scale_y_log10(limits = c(baseline, 1.3), breaks = 10^c(-6, -3, 0),
                      labels = scales::label_log(), expand = expansion(0)) +
        scale_colour_manual(values = arg_colours, guide = "none") +
        scale_alpha_manual(values = c("FALSE" = .16, "TRUE" = .72), guide = "none") +
        labs(x = "Prevalence (%)", y = "Mean abundance (copies/cell)") +
        theme_bw(base_size = 12) +
        theme(panel.grid = element_blank(), strip.background = element_rect(fill = "white"),
              axis.text = element_text(colour = "black"))
    }

    draw_f <- function() {
      d <- read_table("f", "Fig2f.csv")
      tree <- read_table("f", "Fig2f_tree.csv")
      d <- d[order(d$Plot_index), ]
      types <- unique(d$ARG_class)
      stopifnot(all(types %in% names(arg_colours)))

      span <- ceiling((max(d$Plot_index) * 4) / 3)
      xy <- function(index, r) {
        angle <- pi/2 - 2*pi*(index - .5)/span
        cbind(r*cos(angle), r*sin(angle))
      }
      sector <- function(start, end, inner, outer, fill) {
        i <- seq(start, end, length.out = max(4, ceiling(end-start)+1))
        graphics::polygon(rbind(xy(i, outer), xy(rev(i), inner)), col = fill, border = NA)
      }

      type_log <- tapply(log10(d$Core_setting_mean_copies_per_cell), d$ARG_class, mean)
      height <- .015 + .105 * (type_log - min(type_log))/diff(range(type_log))
      graphics::par(fig = c(.371, .803, top_y(.112), top_y(.671)), mar = c(0,0,0,0),
          xaxs = "i", yaxs = "i")
      graphics::plot.new()
      graphics::plot.window(c(-1.48, .98), c(-.95,.95), asp = 1)

      for (i in seq_len(nrow(tree))) {
        points_i <- seq(tree$Index_from[i], tree$Index_to[i], length.out = 80)
        radius_i <- seq(tree$Radius_from[i], tree$Radius_to[i], length.out = 80)
        graphics::lines(xy(points_i, radius_i), col = "grey62", lwd = 1)
      }
      for (type in types) {
        block <- d[d$ARG_class == type, ]
        lim <- range(block$Plot_index) + c(-.5,.5)
        sector(lim[1], lim[2], .525, .595, arg_colours[type])
        sector(lim[1], lim[2], .775, .775+height[type], arg_colours[type])
        graphics::points(xy(mean(lim), .37), pch = 16, col = arg_colours[type], cex = .8)
        for (s in seq_along(settings)) {
          member <- block[[settings[s]]]
          runs <- rle(member)
          ends <- cumsum(runs$lengths)
          starts <- c(1, head(ends,-1)+1)
          inner <- .623 + (4-s)*.032
          for (k in seq_along(ends)) {
            fill <- if (runs$values[k] == 1) site_col[s] else "\u0023ECECEC"
            sector(block$Plot_index[starts[k]]-.5, block$Plot_index[ends[k]]+.5,
                   inner, inner+.024, fill)
          }
        }
      }

      comb <- aggregate(list(n=rep(1, nrow(d))), d[settings], sum)
      comb <- comb[order(-rowSums(comb[settings]), -comb$n), ]
      x <- seq(-1.00, -.055, length.out = nrow(comb))
      y <- seq(.085, .33, length.out = 4)
      for (s in seq_along(settings)) {
        graphics::text(-1.07, y[s], paste(sum(d[[settings[s]]]), settings[s]), adj = 1, cex = .73)
        graphics::points(-1.038, y[s], pch = 15, col = site_col[s], cex = .9)
      }
      for (i in seq_len(nrow(comb))) {
        included <- which(as.integer(comb[i,settings]) == 1)
        graphics::points(rep(x[i],4), y, pch = 16, col = "grey87", cex = .55)
        graphics::segments(x[i], min(y[included]), x[i], max(y[included]), lwd = 1.4)
        graphics::points(rep(x[i],length(included)), y[included], pch = 16, cex = .57)
        colour <- if (length(included) == 1) site_col[included] else "grey55"
        top <- .39 + .47 * comb$n[i]/max(comb$n)
        graphics::rect(x[i]-.029, .39, x[i]+.029, top, border = NA, col = colour)
        graphics::text(x[i], top+.025, comb$n[i], cex = .72)
      }
    }

    panel_g <- function() {
      d <- read_table("g", "Fig2g.csv")
      settings <- c("Hospital", "WWTP", "Community", "Wet market")
      groups <- c("tet(X)", "mcr", "VIM", "van", "Linezolid", "IMP", "NDM", "KPC", "OXA-48")
      d$Setting <- factor(d$Setting, levels = settings)
      d$Marker_group <- factor(d$Marker_group, levels = rev(groups))
      stopifnot(nrow(d) == 36, all(d$Total_samples > 0),
                all(abs(d$Detection_fraction - d$Detected_samples / d$Total_samples) < 1e-12))
      d$Detection_fraction <- d$Detected_samples / d$Total_samples
      d$Display_label <- sprintf("%.1f", d$Detection_fraction)

      ggplot(d, aes(Setting, Marker_group)) +
        geom_point(aes(size = Detection_fraction, fill = Detection_fraction),
                   shape = 21, colour = "grey88", stroke = .35) +
        geom_text(aes(label = Display_label), size = 3.7) +
        scale_y_discrete(position = "right", labels = rev(c("tetX", "mcr", "vim", "van",
          "linezolid", "blaIMP", "blaNDM", "blaKPC", "blaOXA-48"))) +
        scale_size(range = c(5, 13), limits = c(0, 1), guide = "none") +
        scale_fill_gradientn("Detection fraction", limits = c(0, 1),
          colours = c("\u0023F7FBFF", "\u0023D6E6F2", "\u00234E79A7", "\u0023F3C6CC", "\u0023E06C75"),
          breaks = seq(0, 1, .2), labels = function(x) sprintf("%.1f", x)) +
        coord_fixed() +
        labs(x = NULL, y = NULL) +
        theme_bw(base_size = 11) +
        theme(panel.grid = element_blank(), legend.position = "bottom",
              axis.text.x = element_text(angle = 30, hjust = 1),
              axis.text.y = element_text(face = "italic", colour = "black")) +
        guides(fill = guide_colourbar(title.position = "top", title.hjust = .5,
          barwidth = grid::unit(46, "mm"), barheight = grid::unit(2.7, "mm")))
    }

    panel_h <- function() {
      d <- read_table("h", "Fig2h.csv")
      months <- seq(as.Date("2024-11-01"), as.Date("2025-12-01"), by = "month")
      genes <- c("VIM-1", "KPC-2", "NDM-10", "IMP-1", "vanYM", "mcr-3.1", "tet(X3)", "optrA")
      d$Month <- match(d$YearMonth, format(months, "%Y-%m"))
      d$Gene <- factor(d$Gene, levels = genes)
      d$Setting <- factor(d$Setting, levels = settings)
      stopifnot(!anyNA(d[c("Gene", "Setting", "Month", "Mean_copies_per_cell")]),
                all(table(d$Gene, d$Setting, d$Month) == 1L),
                all(d$Mean_copies_per_cell >= 0))

      curves <- do.call(rbind, lapply(split(d, list(d$Gene, d$Setting)), function(z) {
        z <- z[order(z$Month), ]
        line <- stats::spline(z$Month, z$Mean_copies_per_cell, n = 200, method = "fmm")
        data.frame(Gene = z$Gene[1L], Setting = z$Setting[1L],
                   Month = line$x, Abundance = pmax(0, line$y))
      }))
      gene_titles <- data.frame(
        Gene = factor(genes, levels = genes),
        label = c(sprintf('italic(bla)[italic("%s")]', genes[1:4]),
                  sprintf('italic("%s")', genes[5:8]))
      )
      month_labels <- month.abb[as.integer(format(months, "%m"))]
      ggplot(curves, aes(Month, Abundance, group = Setting)) +
        geom_ribbon(aes(ymin = 0, ymax = Abundance, fill = Setting), alpha = .1,
                    colour = NA, show.legend = FALSE) +
        geom_line(aes(colour = Setting), linewidth = .77, alpha = .85, lineend = "round") +
        geom_point(data = d, aes(y = Mean_copies_per_cell, colour = Setting),
                   size = .52, alpha = .45, show.legend = FALSE) +
        geom_text(data = gene_titles, aes(x = 7.5, y = Inf, label = label),
                  inherit.aes = FALSE, parse = TRUE, vjust = 1.5, size = 3.7) +
        facet_wrap(~Gene, scales = "free_y", ncol = 4) +
        scale_colour_manual("Setting", values = site_col, breaks = settings,
                            labels = c("Hospital", "WWTP", "Community", "Wet Market")) +
        scale_fill_manual(values = site_col) +
        scale_x_continuous(breaks = 1:14, labels = month_labels,
                           expand = expansion(mult = c(.012, .012))) +
        scale_y_continuous(labels = scales::label_scientific(digits = 2),
                           expand = expansion(mult = c(.018, .06))) +
        labs(x = NULL, y = "Mean abundance (copies/cell)") +
        theme_bw(base_size = 11) +
        theme(panel.grid = element_blank(), strip.text = element_blank(),
              strip.background = element_blank(), legend.position = "top",
              panel.spacing = grid::unit(.19, "in"),
              axis.text = element_text(colour = "black"),
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5),
              plot.margin = margin(1, 6, 2, 4))
    }

    page_height <- 18.7
    top_height <- 12.4 / page_height
    top_y <- function(y) 1 - top_height + top_height * y
    grDevices::cairo_pdf(output, width = 19.6, height = page_height, bg = "white")
    on.exit(grDevices::dev.off(), add = TRUE)
    draw_f()
    place <- function(p, x, y, w, h) {
      vp <- grid::viewport(x = x, y = y, width = w, height = h, just = c("left", "bottom"))
      print(p, vp = vp, newpage = FALSE)
    }
    grid::pushViewport(grid::viewport(x = 0, y = 1, width = 1, height = top_height,
                                      just = c("left", "top")))
    place(panel_a(), .014, .520, .361, .462)
    place(cloud("b", site_col, "Richness", "Setting", "Richness"), .390, .715, .181, .271)
    place(cloud("c", site_col, "Copies_per_cell", "Setting", "Copies per cell"), .584, .715, .18, .271)
    place(cloud("d", region_col, "Copies_per_cell", "Group", "Copies per cell"), .778, .715, .214, .271)
    grid::grid.lines(x = c(.946, .984), y = c(.711, .711), gp = grid::gpar(lwd = .7))
    grid::grid.text("China", x = .965, y = .701, gp = grid::gpar(fontsize = 8.5))
    place(panel_e(), .014, .038, .362, .459)
    place(panel_g(), .796, .098, .19, .562)

    key <- names(arg_colours)
    for (i in seq_along(key)) {
      x <- .403 + ((i-1) %% 6) * .099
      y <- .076 - ((i-1) %/% 6) * .0124
      grid::grid.circle(x, y, r = grid::unit(.88, "mm"),
                        gp = grid::gpar(fill = arg_colours[key[i]], col = NA))
      grid::grid.text(key[i], x = x+.006, y = y, just = "left", gp = grid::gpar(fontsize = 6.8))
    }
    grid::grid.text("ARG types", x=.396, y=.098, just="left", gp=grid::gpar(fontsize=10))
    label_x <- c(a=.004, b=.375, c=.571, d=.764, e=.004, f=.375, g=.786)
    label_y <- c(a=.988, b=.988, c=.988, d=.988, e=.509, f=.675, g=.675)
    for (tag in names(label_x)) {
      grid::grid.text(tag, x=label_x[tag], y=label_y[tag], just=c("left","top"),
                      gp=grid::gpar(fontsize=19, fontface="bold"))
    }
    grid::popViewport()

    place(panel_h(), .013, .023, .98, 1 - top_height - .027)
    grid::grid.text("h", x = .004, y = 1 - top_height - .002,
                    just = c("left", "top"), gp = grid::gpar(fontsize = 19, fontface = "bold"))
    for (i in 0:3) {
      grid::grid.text("2024", x = .062 + i * .243, y = .014,
                      just = "centre", gp = grid::gpar(fontsize = 8.5))
      grid::grid.text("2025", x = .260 + i * .243, y = .014,
                      just = "right", gp = grid::gpar(fontsize = 8.5))
    }
    invisible(output)
  }

  run_fig2 <- function() {
    if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
      old_ctype <- Sys.getlocale("LC_CTYPE")
      suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8"))
      on.exit(suppressWarnings(Sys.setlocale("LC_CTYPE", old_ctype)), add = TRUE)
    }
    root <- figure_dir
    input <- file.path(root, "input")
    packages <- c("ggplot2", "readr", "ggrepel", "scales")
    missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))

    redrawn <- file.path(root, "Fig2a-h_from_CSV.pdf")
    staged <- tempfile(pattern = "Fig2_", fileext = ".pdf")
    on.exit(unlink(staged), add = TRUE)
    draw_fig2_from_data(input, staged)
    if (!file.copy(staged, redrawn, overwrite = TRUE)) stop("Cannot save ", redrawn)

    final <- file.path(root, "Fig2a-h.pdf")
    if (!file.copy(staged, final, overwrite = TRUE)) stop("Cannot save ", final)

    invisible(c(final, redrawn))
  }

  run_fig2()
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
