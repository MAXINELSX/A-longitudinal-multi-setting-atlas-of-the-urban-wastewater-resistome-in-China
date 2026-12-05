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

  plot_dir <- figure_dir
  source(file.path(plot_dir, "fig2d_statistics.R"), local = TRUE)
  d <- read.csv(file.path(plot_dir, "..", "input", "d/input.csv"), encoding = "UTF-8", check.names = FALSE)
  colours <- c(Africa = "\u00236CBF84", Oceania = "\u0023B38BCB", "South America" = "\u0023F6A6B2",
               Asia = "\u0023F3A64A", Europe = "\u0023999999", "North America" = "\u00236EC5C1",
               "This Study" = "\u0023E15759", "Hong Kong" = "\u0023E9C95B")

  letters_d <- c(Africa = "b", Oceania = "cde", "South America" = "bce", Asia = "cd",
                 Europe = "a", "North America" = "a", "This Study" = "be", "Hong Kong" = "d")
  stats_d <- fig2d_statistics(d, letters_d)
  labels_d <- read.csv(file.path(plot_dir, "..", "input", "d", "labels.csv"), encoding = "UTF-8")
  labels_d <- labels_d[match(stats_d$groups$Group, labels_d$Group), ]
  stopifnot(all(stats_d$groups$N_analysis == labels_d$N),
            isTRUE(all.equal(stats_d$groups$Mean, labels_d$Mean, tolerance = 1e-10)))
  stopifnot(nrow(d) == 5010L, sum(d$Show_point) == 5010L, stats_d$kruskal$N == nrow(d))

  pdf(file.path(plot_dir, "Fig2d_from_data.pdf"), width = 6.2, height = 4.1, useDingbats = FALSE)
  par(mar = c(5.7, 3.7, 0.6, 0.5), mgp = c(2.3, 0.55, 0), tcl = -0.24, las = 1)
  plot(NA, xlim = c(0.45, 8.55), ylim = c(0, 10), xaxs = "i", yaxs = "i",
       axes = FALSE, xlab = "", ylab = "Copies per cell")
  set.seed(2)
  for (i in seq_along(colours)) {
    group <- names(colours)[i]
    members <- d$Group == group
    y <- d$Copies_per_cell[members]
    y_points <- d$Copies_per_cell[members & d$Show_point]
    colour <- colours[i]
    dens <- density(y, from = 0, to = 10)
    polygon(c(i, i + 0.30 * dens$y / max(dens$y), i), c(0, dens$x, 10),
            col = adjustcolor(colour, 0.85), border = NA)
    points(i - 0.17 + runif(length(y_points), -0.065, 0.065), y_points,
           pch = 16, cex = 0.37, col = adjustcolor(colour, 0.4))
    boxplot(y, at = i, add = TRUE, axes = FALSE, outline = FALSE, boxwex = 0.10,
            col = "white", border = colour, staplewex = 0, whisklty = 1)
    text(i, 9.62, letters_d[group], col = colour, cex = 0.91)
    text(i, 9.12, sprintf("%.2f", mean(y)), col = colour, cex = 0.82)
  }
  axis(2, at = seq(0, 10, 2))
  axis(1, at = seq_along(colours), labels = FALSE)
  text(seq_along(colours), -0.24, names(colours), adj = 1, srt = 38, xpd = NA, cex = 0.85)
  segments(6.68, -2.55, 8.2, -2.55, xpd = NA)
  text(7.44, -2.94, "China", xpd = NA, cex = 0.86)
  box()
  dev.off()

  final <- file.path(plot_dir, "Fig2d.pdf")
  if (!file.copy(file.path(plot_dir, "Fig2d_from_data.pdf"), final, overwrite = TRUE)) stop("Cannot save ", final)
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
