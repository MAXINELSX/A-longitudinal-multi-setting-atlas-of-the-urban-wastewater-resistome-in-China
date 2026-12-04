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

  figure_folder <- figure_dir
  for (pkg in c("rsvg", "scales", "qpdf", "png")) {
    if (!requireNamespace(pkg, quietly = TRUE))
      stop(sprintf("Install %s with install.packages('%s'), then source this script again.", pkg, pkg))
  }
  read_input <- function(filename) {
    read.csv(file.path(figure_folder, "input", filename), stringsAsFactors = FALSE,
             check.names = FALSE, na.strings = c("", "NA"), encoding = "UTF-8")
  }
  settings <- c("Hospital", "WWTP", "Community", "Wet Market")
  tiers <- paste("Tier", c("I", "II", "III", "IV"))
  site_colour <- setNames(c("\u0023E06C75", "\u00234E79A7", "\u00236EC5C1", "\u0023E9C95B"), settings)
  classes <- c("Aminoglycoside", "Sulfonamide", "MLS", "Tetracycline", "Multidrug",
               "Beta-lactam", "Florfenicol", "Trimethoprim", "Chloramphenicol",
               "Polymyxin", "Quinolone", "Rifamycin", "Bleomycin", "Streptothricin", "Fosfomycin")
  class_colour <- setNames(c("\u00234E79A7", "\u0023C8A24B", "\u002374C2B3", "\u0023E8D98F", "\u00237E6BB5",
                             "\u00237DA34D", "\u0023AFC7E8", "\u0023E39A9A", "\u0023B5658D", "\u002375C0C1",
                             "\u00239A84D6", "\u0023A9C98A", "\u0023E39B76", "\u00236DBDE3", "\u0023B7E0E5"), classes)
  cities <- c("SZ", "XM", "GZ", "GY", "XA", "CQ", "ZB", "HF", "HR", "BJ", "NJ", "HK")
  months <- format(seq(as.Date("2024-11-01"), as.Date("2025-12-01"), by = "month"), "%Y-%m")
  key <- function(x) gsub("_$", "", gsub("[^a-z0-9]+", "_", tolower(x)))
  collapse <- function(x) paste(x, collapse = "\n")
  path_xy <- function(x, y, close = FALSE) {
    paste0("M", paste(sprintf("%.4f,%.4f", x, y), collapse = " L"), if (close) " Z" else "")
  }
  rect <- function(x, y, w, h, fill, extra = "") {
    sprintf('<rect x="%.4f" y="%.4f" width="%.4f" height="%.4f" fill="%s" %s/>',
            x, y, w, h, fill, extra)
  }
  dot <- function(x, y, radius, fill, extra = "") {
    sprintf('<circle cx="%.4f" cy="%.4f" r="%.4f" fill="%s" %s/>', x, y, radius, fill, extra)
  }

  node_layout <- read.csv(text = "Name,Colour,X,Width,Center_y,Height_per_subtype,Out_top,Out_span,In_top,In_span,Border_dx,Border_dy
Aminoglycoside,\u00234e79a7,768.554993,20.122986,29.974915,0.676268,7.380675,49.785477,0,0,0.413879 -0.015137 20.107849 20.536865,-0.490336 0.490333 0.490333 -0.490336
Beta-lactam,\u0023bdbdbd,768.554993,20.122986,91.250427,0.499471,68.001459,49.110574,0,0,-0.321716 -0.014709 20.108276 19.80127,-0.497876 0.497871 0.497871 -0.497876
Multidrug,\u00237e6bb5,768.554993,20.122986,150.747437,0.719238,127.947372,44.722627,0,0,-0.014587 -0.46759 19.655396 20.108398,-0.49692 0.496939 0.496939 -0.49692
MLS,\u002374c2b3,768.314026,20.122986,196.753418,0.663569,183.505305,27.17118,0,0,-0.065796 0.065186 20.188232 20.05719,-0.48581 0.515388 0.515388 -0.48581
Tetracycline,\u0023e8d98f,768.554993,20.122986,232.016968,0.628937,221.51181,19.745404,0,0,-0.014587 0.146423 20.268433 20.108398,-0.521972 0.522003 0.522003 -0.521972
Trimethoprim,\u0023e39a9a,768.539978,20.122986,255.649445,0.600295,252.092541,9.113378,0,0,0.161133 0.000122 20.123108 20.284119,-0.48421 0.544498 0.544498 -0.48421
Quinolone,\u00239a84d6,768.539978,20.122986,275.59848,0.600295,272.041269,9.113241,0,0,0.109741 0.000732 20.122742 20.232727,-0.454545 0.544474 0.544474 -0.454545
Others,\u0023d0d0d0,768.620972,20.122986,300.613495,0.549219,291.98989,16.201359,0,0,-0.080566 -0.241577 19.881409 20.042419,-0.507512 0.507508 0.507508 -0.507512
Chloramphenicol,\u0023b5658d,768.539978,20.122986,324.764465,0.708649,319.026652,11.47583,0,0,0 20.122986 20.122986 0,-0.475376 -0.475376 0.475449 0.475449
Polymyxin,\u002375c0c1,768.539978,20.122986,344.628937,0.598361,341.337891,6.581899,0,0,0 20.122986 20.122986 0,-0.5 -0.5 0.5 0.5
Tier I,\u0023e06c75,928.749023,20.122986,51.562378,0.63799,22.85963,59.405171,22.859901,59.404868,0 20.122986 20.122986 0,-0.502534 -0.502534 0.502538 0.502538
Tier II,\u0023f3c178,928.749023,20.122986,138.555908,0.586884,96.195896,84.719909,96.195703,84.720315,0 20.122986 20.122986 0,-0.506368 -0.506368 0.495445 0.495445
Tier III,\u00238fb6e8,928.749023,20.122986,232.831512,0.639391,194.847065,77.969227,194.846746,77.969598,0 20.122986 20.122986 0,-0.49371 -0.49371 0.505467 0.505467
Tier IV,\u00235b8db8,928.749146,20.188965,296.710983,0.630914,286.747334,20.926953,286.747191,20.927093,0.150879 -0.000122 20.121887 20.273865,-0.496487 0.519137 0.519137 -0.496487
Hospital,\u0023e06c75,1088.942017,20.123047,53.715942,0.176427,0,0,22.859483,64.806028,-0.193726 0.014282 20.137329 19.929321,-0.501121 0.501107 0.501107 -0.501121
WWTP,\u00234e79a7,1088.957031,20.123047,131.226929,0.177262,0,0,101.596145,61.262081,-0.160889 0.160156 20.283081 19.962158,-0.503369 0.505677 0.505677 -0.503369
Community,\u00236ec5c1,1088.957031,20.123047,207.348022,0.178112,0,0,176.789051,63.118016,0.321167 0.000122 20.122192 20.444214,-0.502258 0.506209 0.506209 -0.502258
Wet Market,\u0023e9c95b,1088.957031,20.123047,279.755951,0.177649,0,0,253.837732,53.8367,-0.000244 0.44873 20.571777 20.122803,-0.501169 0.508431 0.508431 -0.501169", check.names = FALSE, stringsAsFactors = FALSE)

  venn_layout <- read.csv(text = "Settings,X,Y,Radius
Community,1269.627441,66.60305,22.906982
Community + Wet Market,1336.040771,103.368454,20.078003
Wet Market,1402.454285,66.602806,20.075989
Hospital + Community,1250.856445,109.978546,20.078003
Hospital + Community + Wet Market,1291.779609,151.686646,20.075
Hospital + WWTP + Community + Wet Market,1335.730408,198.413162,31.414001
WWTP + Community + Wet Market,1381.671082,151.803864,20.075012
WWTP + Wet Market,1420.195259,111.844238,20.075
Hospital,1192.886475,151.803623,31.416504
Hospital + Wet Market,1257.174011,222.546486,20.075989
Hospital + WWTP + Wet Market,1302.845649,240.259949,20.075
Hospital + WWTP + Community,1370.667725,237.89106,20.074219
WWTP + Community,1416.488037,222.546097,20.072021
WWTP,1477.747871,151.686646,20.075
Hospital + WWTP,1335.91687,283.813263,20.078247", check.names = FALSE, stringsAsFactors = FALSE)

  curve_adjustments <- read.csv(text = "Source,Target,dx1,dy1,dx2,dy2
Tier III,Wet Market,-43.933502,-0.319,-2.578522,0.25
Tier IV,Hospital,-14.153534,6.377014,-0.436493,0.197006
Aminoglycoside,Tier III,-0.21402,-0.030998,-7.256989,-1.003998", check.names = FALSE, stringsAsFactors = FALSE)

  flow_plot <- function(dat) {
    types <- head(node_layout$Name, 10)
    stopifnot(all(dat$ARG_class %in% types), all(dat$Tier %in% tiers),
              !anyDuplicated(dat[c("ARG_class", "Tier")]), all(dat[settings] >= 0),
              all(dat$Subtypes >= 0))
    left <- data.frame(source = dat$ARG_class, target = dat$Tier, n = rowSums(dat[settings]))
    by_tier <- rowsum(as.matrix(dat[settings]), dat$Tier)
    right <- as.data.frame(as.table(by_tier), stringsAsFactors = FALSE)
    names(right) <- c("source", "target", "n")
    edges <- rbind(left, right)
    edges <- edges[edges$n > 0, , drop = FALSE]
    geom <- node_layout
    rownames(geom) <- geom$Name
    edge_y <- function(side) {
      outgoing <- identical(side, "source")
      other <- if (outgoing) "target" else "source"
      top <- if (outgoing) "Out_top" else "In_top"
      span <- if (outgoing) "Out_span" else "In_span"
      y <- numeric(nrow(edges))
      for (nm in unique(edges[[side]])) {
        ix <- which(edges[[side]] == nm)
        ix <- ix[order(geom[edges[[other]][ix], "Center_y"])]
        n <- edges$n[ix]
        y[ix] <- geom[nm, top] + geom[nm, span] * (cumsum(n) - n / 2) / sum(n)
      }
      y
    }
    y0 <- edge_y("source")
    y1 <- edge_y("target")
    x0 <- ifelse(edges$source %in% types, 788.663, 948.871)
    x1 <- ifelse(edges$source %in% types, 928.748, 1088.956)
    xm <- (x0 + x1) / 2

    ix <- match(paste(edges$source,edges$target),paste(curve_adjustments$Source,curve_adjustments$Target))
    offsets <- curve_adjustments[ix,c("dx1","dy1","dx2","dy2")]
    offsets[is.na(offsets)] <- 0
    links <- sprintf(paste0('<path d="M%.3f,%.3f C%.3f,%.3f %.3f,%.3f %.3f,%.3f"',
                            ' fill="none" stroke="%s" stroke-width="%.4f" stroke-opacity="%.6f"/>'),
                     x0, y0, xm+offsets$dx1, y0+offsets$dy1, xm+offsets$dx2, y1+offsets$dy2,
                     x1, y1, geom[edges$source, "Colour"],
                     pmax(1.095, .238688 * edges$n), ifelse(edges$source %in% types, .399994, .580002))
    counts <- c(tapply(dat$Subtypes, dat$ARG_class, sum), tapply(dat$Subtypes, dat$Tier, sum),
                colSums(dat[settings]))
    n <- as.numeric(counts[geom$Name])
    n[is.na(n)] <- 0
    h <- geom$Height_per_subtype * n
    fills <- rect(geom$X, geom$Center_y - h / 2, geom$Width, h, geom$Colour,'fill-opacity=".899994"')
    outlines <- vapply(seq_len(nrow(geom)),function(i) {
      xs <- geom$X[i] + as.numeric(strsplit(geom$Border_dx[i]," ",fixed=TRUE)[[1]])
      ys <- geom$Center_y[i] + h[i]*as.numeric(strsplit(geom$Border_dy[i]," ",fixed=TRUE)[[1]])
      sprintf('<path d="%s" fill="none" stroke="\u0023333333" stroke-opacity=".899994" stroke-width=".766"/>',
              path_xy(xs,ys,TRUE))
    },character(1))
    nodes <- c(rbind(fills,outlines))
    t1 <- colSums(dat[dat$Tier == "Tier I", settings, drop = FALSE])
    list(marks = c(links[order(-edges$n)], nodes),
         labels = c(setNames(n, paste0("b_", key(geom$Name))),
                    setNames(t1, paste0("b_t1_", key(settings)))))
  }

  ring_sector <- function(cx, cy, r, start, end, colour) {
    inner <- r * .602
    if (end - start >= 2 * pi - 1e-9) {
      middle <- (r + inner) / 2
      return(c(dot(cx, cy, middle, "none", sprintf('stroke="%s" stroke-width="%.4f"', colour, r-inner)),
               dot(cx, cy, r, "none", 'stroke="white" stroke-width=".747"'),
               dot(cx, cy, inner, "none", 'stroke="white" stroke-width=".747"')))
    }
    point <- function(rad, a) sprintf("%.4f,%.4f", cx-rad*sin(a), cy-rad*cos(a))
    large <- as.integer(end-start > pi)
    d <- sprintf("M%s A%.4f,%.4f 0 %d 0 %s L%s A%.4f,%.4f 0 %d 1 %s Z",
                 point(r,start), r,r,large,point(r,end), point(inner,end),
                 inner,inner,large,point(inner,start))
    sprintf('<path d="%s" fill="%s" stroke="white" stroke-width=".747" stroke-linejoin="round"/>',
            d, colour)
  }
  venn_plot <- function(dat) {
    stopifnot(all(dat$Settings %in% venn_layout$Settings), all(dat$ARG_class %in% classes),
              all(dat$Subtypes >= 0), !anyDuplicated(dat[c("Settings", "ARG_class")]))
    totals <- setNames(numeric(nrow(venn_layout)), venn_layout$Settings)
    marks <- list()
    sector_order <- c("Aminoglycoside","Bleomycin","Chloramphenicol","Florfenicol",
                      "Fosfomycin","MLS","Multidrug","Polymyxin","Quinolone","Rifamycin",
                      "Streptothricin","Sulfonamide","Tetracycline","Trimethoprim","Beta-lactam")
    for (i in seq_len(nrow(venn_layout))) {
      pos <- venn_layout[i, ]
      rows <- dat[dat$Settings == pos$Settings & dat$Subtypes > 0, ]
      if (!nrow(rows)) next
      rows <- rows[order(match(rows$ARG_class, sector_order)), ]
      totals[i] <- sum(rows$Subtypes)
      ang <- c(0, cumsum(rows$Subtypes) / totals[i] * 2 * pi)
      marks[[i]] <- unlist(lapply(seq_len(nrow(rows)), function(j)
        ring_sector(pos$X, pos$Y, pos$Radius, ang[j], ang[j+1], class_colour[rows$ARG_class[j]])))
    }
    list(marks = unlist(marks), labels = setNames(totals, paste0("c_", key(names(totals)))))
  }

  pcoa_plot <- function(samples) {
    p <- samples[complete.cases(samples[c("PCoA1","PCoA2")]), ]
    px <- function(a) 207.7444 + 293.6124*a
    py <- function(a) 473.4720 - 272.2062*a
    ellipses <- lapply(settings, function(site) {
      m <- as.matrix(p[p$Setting == site, c("PCoA1","PCoA2")])
      if (nrow(m)<3 || det(cov(m)) <= .Machine$double.eps) return(character())
      angle <- seq(0, 2*pi, length.out = 52)
      xy <- cbind(cos(angle), sin(angle)) %*% chol(cov(m)) * sqrt(2*qf(.68, 2, nrow(m)-1))
      xy <- sweep(xy, 2, colMeans(m), "+")
      sprintf('<path d="%s" fill="none" stroke="%s" stroke-width="1.28" stroke-opacity=".180389"/>',
              path_xy(px(xy[,1]),py(xy[,2])), site_colour[site])
    })

    point <- sprintf(paste0('<path transform="translate(%.4f %.4f)" ',
                     'd="M3.526,0 C3.526,4.703 -3.526,4.703 -3.526,0 ',
                     'C-3.526,-4.703 3.526,-4.703 3.526,0 Z" ',
                     'fill="%s" fill-opacity=".92157"/>'),
                     px(p$PCoA1),py(p$PCoA2), site_colour[p$Setting])
    c(unlist(ellipses), point)
  }
  abundance_plot <- function(samples, letters) {
    xpos <- setNames(c(461.640,540.019,618.398,696.766),settings)
    py <- function(z) 627.8757 - 56.0100*z
    groups <- split(samples$Copies_per_cell, factor(samples$Setting, levels=settings))
    dens <- lapply(groups,function(v) if(length(v)>1 && diff(range(v))>0) density(v) else NULL)
    ymax <- max(vapply(dens,function(z) if(is.null(z)) 0 else max(z$y),numeric(1)))
    violins <- boxes <- list()
    for (site in settings) {
      v <- groups[[site]]
      if (!length(v)) next
      x <- xpos[site]
      col <- site_colour[site]
      z <- dens[[site]]
      if (!is.null(z)) {
        ix <- z$x >= 0
        yy <- c(0, z$x[ix])
        dd <- c(approx(z$x,z$y,0,rule=2)$y, z$y[ix])
        shape <- path_xy(c(x + 21.162*dd/ymax, x, x),py(c(yy,tail(yy,1),0)),TRUE)
        violins[[site]] <- sprintf('<path d="%s" fill="%s" fill-opacity=".820007"/>',shape,col)
      }
      quart <- unname(quantile(v,c(.25,.5,.75)))
      fence <- 1.5*(quart[3]-quart[1])
      whisk <- range(v[v >= quart[1]-fence & v <= quart[3]+fence])
      seg <- function(x0,y0,x1,y1,w) sprintf(
        '<path d="M%.4f,%.4f L%.4f,%.4f" stroke="%s" stroke-width="%.3f"/>',x0,y0,x1,y1,col,w)
      boxes[[site]] <- c(seg(x,py(whisk[2]),x,py(whisk[1]),1.28),
        rect(x-3.215,py(quart[3]),6.43,py(quart[1])-py(quart[3]),"white",
             sprintf('stroke="%s" stroke-width="1.28"',col)),
        seg(x-3.215,py(quart[2]),x+3.215,py(quart[2]),2.56),
        seg(x-2.35,py(quart[2]),x+2.35,py(quart[2]),3.2))
    }
    x <- xpos[samples$Setting] + 78.375*(samples$Jitter_x-.15)
    points <- dot(x,py(samples$Copies_per_cell),1.054,site_colour[samples$Setting],'fill-opacity=".149002"')
    labels <- c(setNames(sprintf("%.2f",vapply(groups,mean,numeric(1))),paste0("e_mean_",key(settings))),
                setNames(letters$Letter,paste0("e_letter_",key(letters$Setting))))
    list(marks=c(unlist(violins),points,unlist(boxes)),labels=labels)
  }

  city_plot <- function(dat) {
    dat <- dat[order(match(dat$Setting, settings), match(dat$City, cities)), ]
    counts <- dat[c("City", "Setting", "N_samples")]
    by_class <- as.matrix(dat[classes])
    stopifnot(all(counts$City %in% cities), all(counts$Setting %in% settings),
              !anyDuplicated(counts[c("City", "Setting")]), all(is.finite(counts$N_samples)),
              all(counts$N_samples > 0 & counts$N_samples == floor(counts$N_samples)),
              sum(counts$N_samples) == 2614L, all(is.finite(by_class)), all(by_class >= 0))

    mean_all <- colSums(sweep(by_class, 1L, counts$N_samples, "*")) / sum(counts$N_samples)
    ranked <- names(mean_all)[order(-mean_all, names(mean_all))]
    top <- head(ranked, 9L)
    pooled <- setdiff(ranked, top)
    bars <- cbind(by_class[, top, drop = FALSE],
                  Others = rowSums(by_class[, pooled, drop = FALSE]))
    stopifnot(max(abs(rowSums(bars) - rowSums(by_class))) < 1e-12)
    palette <- c(class_colour, Others = "\u0023D0D0D0")
    facet <- match(counts$Setting, settings) - 1L
    x <- c(76.984, 399.684)[facet %% 2L + 1L] + 27.068 * (match(counts$City, cities) - 1L)
    baseline <- c(929.015, 1183.805)[facet %/% 2L + 1L]
    stacked <- numeric(nrow(counts))
    marks <- list()
    for (name in rev(colnames(bars))) {
      value <- bars[, name]
      stacked <- stacked + value
      marks[[name]] <- rect(x - 10.015, baseline - 114.833 * stacked, 20.03,
                            114.833 * value, palette[[name]])
    }
    list(marks = unlist(marks, use.names = FALSE),
         labels = colnames(bars), pooled = pooled, palette = palette)
  }

  city_legend <- function(chart, full_figure) {
    label <- function(x, y, text, size) {
      sprintf('<text x="%.3f" y="%.3f" font-family="Arial, sans-serif" font-size="%s">%s</text>',
              x, y, size, text)
    }
    items <- function(labels, y, step) {
      pos <- y + (seq_along(labels) - 1L) * step
      c(rect(730, pos - 13, 16, 16, unname(chart$palette[labels])),
        label(752, pos, labels, 13.35))
    }
    legend <- c(label(730, 793, "ARG type", 16),
                items(chart$labels, 817, if (full_figure) 20 else 23))

    if (full_figure)
      legend <- c(legend, label(730, 1033, "Additional types in c", 13.35),
                  items(chart$pooled, 1059, 19))
    collapse(legend)
  }
  monthly_plot <- function(dat) {
    row_order <- c(classes[1:5], "Florfenicol","Beta-lactam",classes[8:10],
                   "Rifamycin","Quinolone",classes[13:15])
    stopifnot(all(dat$Month %in% months),all(dat$Setting %in% settings),
              all(dat$ARG_class %in% row_order),all(dat$Mean_copies_per_cell>=0),
              !anyDuplicated(dat[c("Setting","Month","ARG_class")]))
    abundance <- dat$Mean_copies_per_cell
    row_mean <- ave(abundance,dat$Setting,dat$ARG_class,FUN=mean)
    relative <- ifelse(row_mean>0,(abundance-row_mean)/row_mean,0)
    cap <- max(abs(quantile(relative,c(.05,.95))))
    position <- if(cap>0) (pmax(-1,pmin(1,relative/cap))+1)/2 else rep(.5,length(relative))
    fills <- scales::gradient_n_pal(c("\u00234E79A7","\u0023F7F7F7","\u0023D7301F"))(position)
    limits <- quantile(abundance[abundance>0],c(.05,.95),names=FALSE)
    diameter <- rep(1.27517, length(abundance))
    if(all(is.finite(limits)) && diff(limits)>0) {
      logval <- log10(pmax(limits[1],pmin(limits[2],abundance)))
      diameter <- 1.27517 + 8.10457*sqrt((logval-log10(limits[1]))/diff(log10(limits)))
    }
    x <- 952.3725 + 38.068*(match(dat$Month,months)-1)
    y <- 523.662 + 204.506*(match(dat$Setting,settings)-1) - 13.1445*(match(dat$ARG_class,row_order)-1)
    dot(x,y,diameter/2,fills,'stroke="\u0023ADADAD" stroke-width=".31"')
  }

  blank_page <- function(file,w,h) {
    objects <- c("<< /Type /Catalog /Pages 2 0 R >>",
                 "<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
                 sprintf("<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %.4f %.4f] /Resources << >> >>", w,h))
    text <- "%PDF-1.4\n"
    offsets <- integer(length(objects))
    for(i in seq_along(objects)) {
      offsets[i] <- nchar(text,type="bytes")
      text <- paste0(text,i," 0 obj\n",objects[i],"\nendobj\n")
    }
    start <- nchar(text,type="bytes")
    text <- paste0(text,"xref\n0 4\n0000000000 65535 f \n",
                   paste(sprintf("%010d 00000 n \n",offsets),collapse=""),
                   "trailer\n<< /Size 4 /Root 1 0 R >>\nstartxref\n",start,"\n%%EOF\n")
    writeBin(charToRaw(text),file)
  }
  panel_boxes <- list(all=c(0,0,1535.51,1218.21),a=c(0,0,739,344),b=c(729,0,389,351),
                      c=c(1127,0,409,329),d=c(0,342,391,333),e=c(385,343,354,334),
                      f=c(0,676,870,542),g=c(751,329,785,885))
  draw_figure5 <- function(panel="all", output_dir=file.path(figure_folder,"figures"), dpi=300) {
    panel <- match.arg(tolower(panel),names(panel_boxes))
    parts <- if(panel=="all") letters[1:7] else panel
    marks <- setNames(vector("list",length(parts)),parts)
    labels <- character()
    if(any(c("a","b") %in% parts)) counts <- read_input("Fig5b_flows.csv")
    if("a" %in% parts) {
      core <- read_input("Fig5a_core.csv")
      core_n <- setNames(core$Subtypes,core$Stage)
      in_contigs <- unname(core_n["Core in contigs"])
      tier_n <- tapply(counts$Subtypes,factor(counts$Tier,levels=tiers),sum,default=0)
      labels <- c(a_all=unname(core_n["Core in at least one setting"]),a_contigs=in_contigs,
                  a_excluded=in_contigs-sum(tier_n),setNames(as.numeric(tier_n),paste0("a_",key(tiers))))
    }
    if("b" %in% parts) {
      flow <- flow_plot(counts)
      marks$b <- flow$marks
      labels <- c(labels,flow$labels)
    }
    if("c" %in% parts) {
      venn <- venn_plot(read_input("Fig5c_intersections.csv"))
      marks$c <- venn$marks
      labels <- c(labels,venn$labels)
    }
    if (any(c("d", "e") %in% parts)) {
      samples <- read_input("Fig5de_samples.csv")
      expected <- c(Hospital = 411L, WWTP = 1349L, Community = 416L, "Wet Market" = 438L)
      counts <- table(factor(samples$Setting, levels = names(expected)))
      paired_coordinates <- complete.cases(samples[c("PCoA1", "PCoA2")])
      if (nrow(samples) != 2614L || anyDuplicated(samples$Sample) ||
          !identical(as.integer(counts), unname(expected)) || sum(paired_coordinates) != 2613L ||
          any(!is.finite(samples$Copies_per_cell))) {
        stop("Fig5de_samples.csv must contain 2614 unique samples, all four setting totals, and 2613 complete PCoA coordinates. Read ", nrow(samples), " rows.")
      }
    }
    if("d" %in% parts) marks$d <- pcoa_plot(samples)
    if("e" %in% parts) {
      abundance <- abundance_plot(samples,read_input("Fig5e_letters.csv"))
      marks$e <- abundance$marks
      labels <- c(labels,abundance$labels)
    }
    if ("f" %in% parts) {
      bars <- city_plot(read_input("Fig5f_city_means.csv"))
      marks$f <- bars$marks
    }
    if("g" %in% parts) marks$g <- monthly_plot(read_input("Fig5g_month_means.csv"))
    artwork <- readLines(file.path(figure_folder,"layout","Fig5_artwork.svg"),encoding="UTF-8",warn=FALSE)
    elements <- lapply(parts,function(p) {
      i <- match(paste("<!-- panel",p,"-->"),artwork)
      j <- match(paste("<!-- end",p,"-->"),artwork)
      layer <- artwork[(i+1):(j-1)]
      layer[match(paste("<!-- draw",p,"-->"),layer)] <- collapse(marks[[p]])
      if (p == "f") {
        slot <- which(layer == "<!-- legend f -->")
        stopifnot(length(slot) == 1L)
        layer[slot] <- city_legend(bars, panel == "all")
      }
      layer <- collapse(layer)
      for(nm in names(labels)) layer <- gsub(paste0("{{",nm,"}}"),labels[[nm]],layer,fixed=TRUE)
      if(grepl("{{", layer,fixed=TRUE)) stop("Unresolved label in panel ",p)
      layer
    })
    box <- panel_boxes[[panel]]
    w <- box[3]; h <- box[4]
    header <- artwork[match("<defs>",artwork):match("</defs>",artwork)]
    scene <- function(canvas_w,canvas_h,view) {
      root <- sprintf(paste0('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" ',
                      'width="%.6f" height="%.6f" viewBox="%s" preserveAspectRatio="none">'),
                      canvas_w,canvas_h,paste(format(view,scientific=FALSE,trim=TRUE,digits=12),collapse=" "))
      charToRaw(enc2utf8(collapse(c(root,header,'<rect x="-5" y="-5" width="1550" height="1235" fill="white"/>',
                                    unlist(elements),"</svg>"))))
    }
    dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
    stem <- file.path(output_dir, paste0("Fig5", if (panel == "all") "" else panel))
    svg <- scene(w,h,box)
    bitmap <- rsvg::rsvg_nativeraster(svg,width=round(w*dpi/72),height=round(h*dpi/72))
    png::writePNG(bitmap,paste0(stem,".png"),dpi=dpi)
    if(w==round(w) && h==round(h)) {
      rsvg::rsvg_pdf(svg,paste0(stem,".pdf"))
    } else {
      empty <- tempfile(fileext=".pdf"); stamp <- tempfile(fileext=".pdf")
      on.exit(unlink(c(empty,stamp)),add=TRUE)
      blank_page(empty,w,h)

      cw <- ceiling(w); ch <- ceiling(h)
      k <- min(w/cw,h/ch)
      stamp_box <- c(box[1]+(w-k*cw)/2,box[2]+(h-k*ch)/2,k*cw,k*ch)
      rsvg::rsvg_pdf(scene(cw,ch,stamp_box),stamp)
      qpdf::pdf_overlay_stamp(empty,stamp,paste0(stem,".pdf"))
    }
    invisible(stem)
  }

  requested <- figure_args
  if (!length(requested)) requested <- names(panel_boxes)
  for (panel in requested) draw_figure5(panel)
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
