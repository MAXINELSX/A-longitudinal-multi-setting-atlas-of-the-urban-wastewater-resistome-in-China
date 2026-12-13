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

  other_scripts <- c(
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
    "figuree3/plot_ED3.R"
  )
  supplementary <- c(
    "figureS2/plot_FigS2.R",
    "figureS3/03_plot_S3abcd.R",
    "figureS4/plot_FigS4.R",
    "figureS5/plot_S5.R",
    "figureS6/plot_Figure_S6.R",
    "figureS7/plot_S7.R",
    "figureS8/plot_Figure_S8.R",
    "figureS9/replot_S9.R",
    "figureS10/redraw_FigS10.R",
    "figureS11/plot_FigS11.R",
    "figureS12/S12_abcde.R",
    "figureS13/plot_FigS13_WWTP.R",
    "figureS14/redraw_FigS14.R",
    "figureS15/S15_plot.R"
  )

  # This bundle runs on its own or in a complete checkout of the figure repository.
  use_other <- !("--supplementary-only" %in% commandArgs(trailingOnly = TRUE)) &&
    any(file.exists(file.path(figure_dir, other_scripts)))
  scripts <- if (use_other) c(other_scripts, supplementary) else supplementary
  missing <- scripts[!file.exists(file.path(figure_dir, scripts))]
  if (length(missing)) stop("Missing plotting scripts\n", paste(missing, collapse = "\n"))

  message("S1 is supplied as manuscript artwork.")
  grDevices::pdf(NULL)
  device <- grDevices::dev.cur()
  on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(device), add = TRUE)
  for (entry in scripts) {
    message("[Plot] ", entry)
    base::source(file.path(figure_dir, entry), local = new.env(), encoding = "UTF-8")
  }
  message("Completed ", length(scripts), " plotting scripts.")
  invisible(NULL)
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
