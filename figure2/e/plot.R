# Run with Rscript --vanilla or source() from R. All input paths are relative.
local({
  frames <- Filter(function(f) is.character(f$ofile) && length(f$ofile)==1L, sys.frames())
  if(length(frames)) {
    caller <- frames[[length(frames)]]
    script <- caller$ofile
    if(!is.null(caller$owd) && !grepl("^([A-Za-z]:|[/\\\\]|~)",script))
      script <- file.path(caller$owd,script)
  } else {
    script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
  }
  here <- dirname(normalizePath(script,winslash="/",mustWork=TRUE))
  root <- if(file.exists(file.path(here,"R","common.R"))) here else dirname(here)
  for(file in c("common.R","panels_a_c.R","panels_d_e.R","panels_f_g.R","export.R"))
    source(file.path(root,"R",file),local=TRUE,encoding="UTF-8")
  args <- commandArgs(trailingOnly=TRUE)
  ids <- if(identical(root,here)) "all" else basename(here)
  if("--panels" %in% args && identical(root,here)) ids <- c("all",letters[1:7])
  render_fig2(root,panels=ids,full_range="--full-range" %in% args,make_png="--png" %in% args,
              vertical_f="--vertical-f" %in% args)
})
