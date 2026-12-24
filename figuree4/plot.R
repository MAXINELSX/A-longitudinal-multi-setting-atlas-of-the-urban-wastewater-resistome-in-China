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

  inputdata <- readRDS(file.path(figure_dir, 'inputdata.rds'))

  circle <- function(x, y, radius, fill, border = NA, width = 0.7) {
    symbols(x, y, circles = radius, inches = FALSE, bg = fill, fg = border, lwd = width, add = TRUE)
  }
  draw_text <- function(labels) {
    for (i in seq_len(nrow(labels))) {
      row <- labels[i, ]
      text(row$x, row$y, row$text, adj = c(row$align, 0.5), cex = row$size / 10,
           col = row$colour, font = row$font)
    }
  }

  cairo_pdf(file.path(figure_dir, 'ARG_networks.pdf'), width = 184/25.4, height = 169/25.4, pointsize = 10, family = "Arial", bg = "white")
  par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", xpd = NA, lend = "round", family = "sans")
  plot.new()
  plot.window(xlim = c(0, 184), ylim = c(169, 0), asp = 1)

  for (panel in inputdata) {
    nodes <- panel$nodes
    edges <- panel$edges
    accent <- panel$accent
    draw_text(panel$heading)
    bar <- panel$bar
    segments(bar[1], bar[2], bar[3], bar[2], col = accent, lwd = 2.7)

    draw_edges <- function(e, colour, width) {
      segments(nodes$x[e$from], nodes$y[e$from], nodes$x[e$to], nodes$y[e$to], col = colour, lwd = width)
    }
    draw_edges(edges, edges$colour, edges$width)
    with(subset(nodes, eligible), circle(x, y, radius, fill))
    with(subset(nodes, !eligible), points(x, y, pch = 4, cex = .29, lwd = .48, col = "#9BA5A9"))

    ring <- panel$ring
    circle(ring["x"], ring["y"], ring["radius"], adjustcolor(accent, alpha.f = .14), "white", 3.3)
    circle(ring["x"], ring["y"], ring["radius"], NA, accent, 1.65)
    focus <- edges[panel$focus_edges, ]
    draw_edges(focus, "white", 2.6)
    draw_edges(focus, accent, 1.45)
    tips <- nodes[panel$focus_nodes, ]
    radii <- rep(.78, nrow(tips))
    circle(tips$x, tips$y, radii, tips$colour, "white", .65)
    circle(tips$x, tips$y, radii, NA, "#283138", .45)
    lines(panel$leader, col = "white", lwd = 2.25)
    lines(panel$leader, col = accent, lwd = .95)
    draw_text(panel$note)
  }
  invisible(dev.off())
  invisible(NULL)
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
