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

  d <- readr::read_csv(file.path(figure_dir, "..", "input", "b/input.csv"), show_col_types = FALSE)
  colours <- c(Hospital = "\u0023E06C75", WWTP = "\u00234E79A7",
               Community = "\u00236EC5C1", "Wet market" = "\u0023E9C95B")

  letters_by_setting <- c(Hospital = "a", WWTP = "a", Community = "a", "Wet market" = "b")
  stopifnot(all(d$Setting %in% names(colours)), all(is.finite(d$Richness)))

  grDevices::cairo_pdf(file.path(figure_dir, "Fig2b.pdf"), width = 3.6, height = 3.55)
  par(mar = c(3.5, 3.7, 0.45, 0.4), mgp = c(2.35, .55, 0), tcl = -.23,
      las = 1, family = "sans", cex = .9)
  plot(NA, xlim = c(.55, 4.55), ylim = c(0, 1360), xaxs = "i", yaxs = "i",
       axes = FALSE, xlab = "", ylab = "ARG subtype richness")
  axis(2, at = c(0, 250, 500, 750, 1000, 1250))
  axis(1, at = 1:4, labels = FALSE)
  text(1:4, par("usr")[3] - .025 * 1360, names(colours), srt = 28, adj = 1, xpd = NA)
  box()
  set.seed(42)
  for (i in seq_along(colours)) {
    setting <- names(colours)[i]
    y <- d$Richness[d$Setting == setting]
    colour <- unname(colours[i])
    points(i - runif(length(y), .045, .20), y, pch = 16, cex = .34,
           col = adjustcolor(colour, alpha.f = .28))
    den <- density(y, from = min(y), to = max(y))
    polygon(c(i, i + .32 * den$y / max(den$y), i),
            c(min(y), den$x, max(y)), col = adjustcolor(colour, .85), border = NA)
    q <- quantile(y, c(.25, .5, .75))
    rect(i + .015, q[1], i + .08, q[3], col = "white", border = colour, lwd = 1)
    segments(i + .015, q[2], i + .08, q[2], col = colour, lwd = 1.2)
    text(i, 1300, letters_by_setting[setting], cex = .93)
    text(i, 1205, sprintf("%.1f", mean(y)), cex = .90)
  }
  invisible(dev.off())
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
