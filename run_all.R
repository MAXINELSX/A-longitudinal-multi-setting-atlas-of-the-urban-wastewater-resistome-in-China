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

  scripts <- c(
    "figure2/Plot_Fig2.R",
    "figure1/plot_Fig1bc.R",
    "figure1/plot_Fig1d_300perm_SD.R",
    "figure1/plot_Fig1e.R",
    "figure2/a/plot.R",
    "figure2/b/plot.R",
    "figure2/c/plot.R",
    "figure2/d/plot.R",
    "figure2/e/plot.R",
    "figure2/f/plot.R",
    "figure2/g/plot.R",
    "figure2/h/plot_h.R",
    "figure3/plot_Fig3a_e.R",
    "figure4/plot_Fig4.R",
    "figure5/plot_Fig5.R",
    "figure6/plot_Figure6.R",
    "figuree1/plot_country_ARG_n_ge_10.R",
    "figuree2/redraw_Extended_Fig2.R",
    "figuree3/plot_ED3.R",
    "figuree4/plot.R",
    "figuree5/plot_abcde.R",
    "figureS2/03_plot_S2abcd.R",
    "figureS3/plot_FigS3.R",
    "figureS4/plot_S4.R",
    "figureS5/plot_Figure_S5.R",
    "figureS6/plot_S6.R",
    "figureS7/replot_S7.R",
    "figureS8/redraw_FigS8.R",
    "figureS9/plot_Figure_S9.R",
    "figureS10/plot_FigS10.R",
    "figureS11/S11_abcde.R",
    "figureS12/plot_WWTP.R",
    "figureS13/redraw_FigS13.R",
    "figureS14/S14_plot.R"
  )
  for (entry in scripts) {
    base::source(file.path(figure_dir, entry), local = new.env(), encoding = "UTF-8")
  }
  invisible(NULL)
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
