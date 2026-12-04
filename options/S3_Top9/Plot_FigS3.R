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

  show_all_classes <- FALSE

  draw_figs3 <- function(folder, full = FALSE) {
    d <- read.csv(file.path(folder, "FigS3_input.csv"), check.names = FALSE, fileEncoding = "UTF-8-BOM")
    ids <- c("City", "Setting", "YearMonth", "N_samples")
    colours <- c(MLS="\u002374C2B3", Aminoglycoside="\u00234E79A7", Tetracycline="\u0023E8D98F",
      Multidrug="\u00237E6BB5", beta_lactam="\u00237DA34D", Sulfonamide="\u0023C8A24B", Others="\u0023D0D0D0",
      Bacitracin="\u0023D6B97A", Polymyxin="\u002375C0C1", Chloramphenicol="\u0023B5658D",
      "Antibacterial fatty acid"="\u00237FB8B5", Bicyclomycin="\u00238BCB88", Bleomycin="\u0023E39B76",
      capO="\u0023A3A3A3", Defensin="\u0023B7D989", Edeine="\u00238FB6E8", Factumycin="\u0023D17C98",
      Florfenicol="\u0023AFC7E8", Fosfomycin="\u0023B7E0E5", "Fusidic acid"="\u0023E6BAC4", Mupirocin="\u00235F9EA0",
      Novobiocin="\u002372B77E", "Other peptide antibiotics"="\u00239FD58A", "Pleuromutilin/Tiamulin"="\u0023E4CF62",
      Puromycin="\u00239DBDE0", Quinolone="\u00239A84D6", Rifamycin="\u0023A9C98A", Streptothricin="\u00236DBDE3",
      "Tetracenomycin C"="\u0023D8BB92", Trimethoprim="\u0023E39A9A", Tunicamycin="\u00239AA3A8", Vancomycin="\u0023AFC9A0")
    months <- format(seq(as.Date("2024-11-01"), as.Date("2025-12-01"), by="month"), "%Y-%m")
    cities <- c("BJ","CQ","GY","GZ","HF","HK","HR","NJ","SZ","XA","XM","ZB")
    settings <- c("Hospital","WWTP","Community","Wet Market")
    classes <- setdiff(names(d), ids)
    stopifnot(all(ids %in% names(d)), !anyDuplicated(d[c("City","Setting","YearMonth")]),
              all(d$City %in% cities), all(d$Setting %in% settings), all(d$YearMonth %in% months),
              all(d$N_samples > 0), all(classes %in% names(colours)),
              all(vapply(d[classes], is.numeric, logical(1))))
    abundance <- as.matrix(d[classes])
    stopifnot(all(is.finite(abundance)), all(abundance >= 0))

    display <- c("MLS","Aminoglycoside","Tetracycline","Multidrug","beta_lactam","Sulfonamide",
                 "Others","Bacitracin","Polymyxin","Chloramphenicol")
    top9 <- setdiff(display, "Others")
    stopifnot(all(top9 %in% classes))
    if (full) {
      display <- c(top9, setdiff(classes, top9))
      bars <- abundance[,display,drop=FALSE]
    } else {
      bars <- cbind(abundance[,top9,drop=FALSE],
                    Others=rowSums(abundance[,setdiff(classes, top9),drop=FALSE]))[,display]
    }
    stopifnot(max(abs(rowSums(bars) - rowSums(abundance))) < 1e-10)
    upper <- max(1, ceiling(max(rowSums(bars))))
    ticks <- seq(0, upper, by=max(1, floor(upper/5)))
    output <- file.path(folder, if (full) "FigS3_all_classes.pdf" else "FigS3_Top9.pdf")
    grDevices::pdf(output, width=16.5, height=11.2, pointsize=10, useDingbats=FALSE)
    on.exit(grDevices::dev.off(), add=TRUE)
    for (page in 1:2) {
      graphics::layout(rbind(matrix(1:24,4,6,byrow=TRUE), rep(25,6)),
             heights=c(1,1.12,1,1.12,if (full) .57 else .25))
      graphics::par(cex=.92, oma=c(.18,1.5,.75,.35), mgp=c(1.75,.4,0), family="Helvetica", tcl=-.2)
      for (i in 1:24) {
        row <- (i-1) %/% 6
        col <- (i-1) %% 6
        city <- cities[(page-1)*6 + (row %/% 2)*3 + col %/% 2 + 1]
        setting <- settings[2*(row %% 2) + col %% 2 + 1]
        left <- col %% 2 == 0
        top <- row %% 2 == 0
        graphics::par(mar=c(if (top) .55 else 3.7, if (left) 2.05 else .25,
                  if (top) 3.75 else 1.75, if (left) .25 else .85))
        graphics::plot.new()
        graphics::plot.window(c(.45,14.55), c(0,upper), xaxs="i", yaxs="i")
        abline(h=ticks,col="\u0023E6E8E9",lwd=.6)
        idx <- which(d$City == city & d$Setting == setting)
        x <- match(d$YearMonth[idx], months)
        base <- numeric(length(idx))
        for (cl in rev(display)) {
          height <- bars[idx,cl]
          if (length(x)) graphics::rect(x-.39,base,x+.39,base+height,col=colours[cl],border=NA)
          base <- base + height
        }
        box(col="\u00233F4447",lwd=.8)
        if (left) axis(2,at=ticks,las=1,cex.axis=.8,lwd=0,lwd.ticks=.6)
        if (!top) {
          axis(1,at=1:14,labels=FALSE,lwd=0,lwd.ticks=.5)
          graphics::text(1:14,-.024*upper,months,adj=1,srt=53,xpd=NA,cex=.78)
        }
        strip <- upper + .085*upper
        graphics::rect(.45,upper,14.55,strip,col="\u0023F8F9F9",border="\u00233F4447",xpd=NA,lwd=.8)
        graphics::text(7.5,(upper+strip)/2,sub("Wet Market","Wet market",setting),cex=.88,xpd=NA)
        if (top && left) mtext(city,side=3,line=2,at=14.55,font=2,cex=.98)
      }
      graphics::par(mar=rep(0,4))
      graphics::plot.new()
      legend("center",legend=sub("^beta_lactam$","Beta-lactam",display),
             fill=unname(colours[display]),border=NA,bty="n",ncol=if (full) 7 else 10,
             x.intersp=.45,cex=if (full) .8 else .93)
      mtext("Mean ARG abundance (copies/cell)",side=2,outer=TRUE,line=.1,cex=1)
    }

    invisible(output)
  }

  run_figs3 <- function() {
    if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
      old_locale <- Sys.getlocale("LC_CTYPE")
      Sys.setlocale("LC_CTYPE", ".UTF-8")
      on.exit(Sys.setlocale("LC_CTYPE", old_locale), add=TRUE)
    }
    draw_figs3(figure_dir, show_all_classes)
  }
  run_figs3()
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
