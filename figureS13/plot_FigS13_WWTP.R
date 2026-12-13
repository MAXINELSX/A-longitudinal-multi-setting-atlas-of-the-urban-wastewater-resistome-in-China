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

  if (.Platform$OS.type=="windows" && !isTRUE(l10n_info()[["UTF-8"]]))
    invisible(suppressWarnings(try(Sys.setlocale("LC_CTYPE",".UTF-8"),silent=TRUE)))
  folder <- figure_dir

  read_input <- function(sheet) {
    data <- read.delim(file.path(folder, "input", paste0(sheet, ".tsv")), check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    if ("stars" %in% names(data)) {
      data$stars <- as.character(data$stars)
      data$stars[is.na(data$stars)] <- ""
    }
    data
  }
  rf <- read_input("ab_RF")
  lag_model <- read_input("cd_LMM")

  class_colours <- c("Context factors"="\u0023C97868", "Population migration"="\u00236F95B8",
    "Air pollution"="\u00238F9EAA", "Antibiotic consumption"="\u0023D8B4D8",
    "Digital prescriptions"="\u0023B494C8", "Meteorological factors"="\u0023AFCB86",
    "Hospital profile"="\u0023E06C75", "Hospital continuity"="\u0023F3A64A",
    "Physicochemical parameters"="\u0023C2A665")
  effect_colours <- c("Positive"="\u0023D96871", "Negative"="\u00234E79A7", "Not significant"="\u0023878787")
  main <- "WWTP" == "Figure6"
  canvas_width <- 1749.84
  canvas_height <- 1233.5

  panel_letters <- read.csv(text = 'panel,x,baseline,size,stretch
a,10.0,240.8486,36.0,1.0
b,10.0,748.6211,36.0,1.0
c,630.8003,241.2437,35.9716,0.95326869
d,616.9585,753.1201,35.9716,0.95326869', stringsAsFactors = FALSE, check.names = FALSE, na.strings = character())

  ink <- character()
  add <- function(markup) ink <<- c(ink, markup)
  number <- function(x) formatC(x, digits = 4, format = "f", decimal.mark = ".")
  escape <- function(s) {
    s <- gsub("&", "&amp;", s, fixed=TRUE)
    s <- gsub("<", "&lt;", s, fixed=TRUE)
    gsub(">", "&gt;", s, fixed=TRUE)
  }
  line <- function(x, y, x2, y2, colour="black", width=.7, dash="") {
    add(sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s"%s/>',
        number(x),number(y),number(x2),number(y2),colour,number(width),
        if (nzchar(dash)) sprintf(' stroke-dasharray="%s"', dash) else ""))
  }
  rect <- function(x,y,w,h,fill="none",stroke="none",width=.6) {
    add(sprintf('<rect x="%s" y="%s" width="%s" height="%s" fill="%s" stroke="%s" stroke-width="%s"/>',
                number(x),number(y),number(w),number(h),fill,stroke,number(width)))
  }
  label <- function(x,y,s,size,angle=0,align="middle",colour="black",bold=FALSE,
                    narrow=FALSE,stretch=1,markup=FALSE) {
    font <- "Arial,Liberation Sans,sans-serif"
    if (narrow) stretch <- stretch*.82
    add(sprintf(paste0('<text transform="translate(%s %s) rotate(%s) scale(%s 1)" ',
        'x="0" y="%s" font-family="%s" font-size="%s" font-weight="%s" ',
        'fill="%s" text-anchor="%s">%s</text>'),
        number(x),number(y),number(angle),number(stretch),number(.335*size),font,number(size),
        if (bold) "bold" else "normal",colour,align,if (markup) s else escape(s)))
  }
  panel_tag <- function(panel) {
    tag <- panel_letters[match(panel, panel_letters$panel), ]
    add(sprintf(paste0('<text id="letter-%s" transform="translate(%.4f %.4f) scale(%.8f 1)" ',
                       'x="0" y="0" font-family="Arial" font-weight="normal" ',
                       'font-size="%.4f" fill="black">%s</text>'),
                panel, tag$x, tag$baseline, tag$stretch, tag$size, panel))
  }
  symbol_at <- function(x,y,shape,colour,radius,width) {
    if (shape=="Oral") {
      pts <- sprintf("%s,%s %s,%s %s,%s",number(x),number(y-radius*1.16),
                     number(x-radius*1.11),number(y+radius*.86),number(x+radius*1.11),number(y+radius*.86))
      add(sprintf('<polygon points="%s" fill="white" stroke="%s" stroke-width="%s"/>',pts,colour,number(width)))
    } else if (shape=="Combined") {
      rect(x-radius*.83,y-radius*.83,radius*1.66,radius*1.66,"white",colour,width)
    } else {
      add(sprintf('<circle cx="%s" cy="%s" r="%s" fill="white" stroke="%s" stroke-width="%s"/>',
                  number(x),number(y),number(radius),colour,number(width)))
    }
  }
  radial_xy <- function(cx,cy,r,angle) c(cx+r*sinpi(angle/180),cy-r*cospi(angle/180))
  sector <- function(cx,cy,inner,outer,lo,hi,fill,width) {
    if (outer<=inner || hi<=lo) return(invisible(NULL))
    a <- radial_xy(cx,cy,outer,lo)
    b <- radial_xy(cx,cy,outer,hi)
    c1 <- radial_xy(cx,cy,inner,hi)
    d <- radial_xy(cx,cy,inner,lo)
    large <- as.integer(hi-lo>180)
    coords <- function(p) paste(number(p),collapse=" ")
    path <- sprintf("M %s A %s %s 0 %d 1 %s L %s A %s %s 0 %d 0 %s Z",
                    coords(a),number(outer),number(outer),large,coords(b),coords(c1),
                    number(inner),number(inner),large,coords(d))
    add(sprintf('<path d="%s" fill="%s" stroke="white" stroke-width="%s"/>',path,fill,number(width)))
  }
  ring_type <- read.delim(file.path(folder,"radial_percentage_layout.tsv"),
                          stringsAsFactors=FALSE,check.names=FALSE)
  percentage <- function(x) paste0(formatC(x,format="f",digits=1,decimal.mark="."),"%")

  draw_rf <- function(panel,cx,cy) {
    d <- rf[rf$panel==panel,]
    d <- d[order(d$order),]
    classes <- unique(d$predictor_class)
    share <- vapply(classes,function(cl) {
      p <- unique(d$class_pct[d$predictor_class==cl])
      stopifnot(length(p)==1,p>0)
      p
    },numeric(1))
    stopifnot(abs(sum(share)-100)<1e-6, !anyDuplicated(d$order),
              all(classes %in% names(class_colours)), all(is.finite(d$importance_pct)))
    inner <- if (main) 75.5 else 211.86
    outer <- if (main) 89 else 243.453
    base <- if (main) c(a=13.634,b=13.399,c=17.2,d=17.2)[panel] else 46.46

    tip <- if (main) d$bar_tip_pt else base + 57.61*log10(1+pmax(0,d$importance_pct))
    ends <- c(0,cumsum(share)*3.6)
    for (k in seq_along(classes)) {
      cl <- classes[k]
      ids <- which(d$predictor_class==cl)
      bounds <- seq(ends[k],ends[k+1],length.out=length(ids)+1)
      sector(cx,cy,inner,outer,ends[k],ends[k+1],class_colours[cl],if (main) .5 else 1.2)
      for (j in seq_along(ids))
        sector(cx,cy,base,tip[ids[j]],bounds[j],bounds[j+1],class_colours[cl],if (main) .45 else 1)
      mid <- mean(ends[c(k,k+1)])
      type <- ring_type[ring_type$panel == panel & ring_type$class == cl,,drop=FALSE]
      stopifnot(nrow(type)==1L)
      display <- percentage(share[k])
      offsets <- if (nchar(display)==nchar(type$template_text)) type$offsets else "0"

      font_style <- if (type$font == "Arial Narrow") {
        'font-family="Arial" font-stretch="condensed"'
      } else sprintf('font-family="%s"', type$font)
      add(sprintf(paste0('<g transform="rotate(%.7f %.5f %.5f)">',
                         '<text transform="matrix(%s)" x="%s" y="0" %s ',
                         'font-weight="bold" font-size="1" fill="%s">%s</text></g>'),
                  mid-type$template_mid,cx,cy,type$matrix,offsets,font_style,type$colour,display))
    }
    guides <- leader_layout[leader_layout$panel==panel,,drop=FALSE]
    for (i in seq_len(nrow(guides))) {
      g <- guides[i,]
      add(sprintf('<path d="%s" fill="none" stroke="%s" stroke-width="%s" stroke-dasharray="%s"/>',
                  g$path,g$colour,number(g$width),g$dash))
    }

    positions <- label_layout[label_layout$panel==panel,]
    for (i in seq_len(nrow(positions))) {
      z <- positions[i,]
      r <- d[match(z$order,d$order),]
      name <- if (!is.na(z$alias) && nzchar(z$alias)) z$alias else r$predictor
      val <- paste0(percentage(r$importance_pct),r$stars)
      style <- list(size=z$size,angle=z$rotation,stretch=z$width_pct/100)
      if (z$label=="two_lines") {
        do.call(label,c(list(x=z$x,y=z$y-9,s=name,align="end"),style))
        do.call(label,c(list(x=z$x,y=z$y+13,s=val,align="end",bold=TRUE),style))
      } else {
        s <- switch(z$label,name=escape(name),value=escape(val),
                    pair=if (main) paste(escape(name),escape(val)) else
                        paste0(escape(name),' <tspan font-weight="bold">',escape(val),'</tspan>'))
        do.call(label,c(list(x=z$x,y=z$y,s=s,markup=TRUE),style))
      }
    }
    hub <- if (!main) c(if (panel=="a") "Total ARG" else "Tier I ARG","WWTP") else
      switch(panel,a=c("Total","ARG"),b=c("Tier I","ARG"),c=c("Total","ARG"),
             d=c("Clinical","& broader","ARG"))
    font_size <- if (main) 8 else 20
    for (i in seq_along(hub))
      label(cx,cy+(i-(length(hub)+1)/2)*(if (main) 8.35 else 22),hub[i],font_size,
            bold=TRUE,narrow=(!main || panel=="d"))
    if (main) label(44,cy-81,if (panel %in% c("a","b")) "Four settings" else "Hospital",
                    8,align="start",bold=TRUE)
  }

  draw_lag_panel <- function(z) {
    d <- lag_model[lag_model$panel==z$panel & lag_model$predictor==z$predictor,]
    d <- d[order(d$lag_days),]
    stopifnot(identical(as.numeric(d$lag_days),c(0,30,60,90)),all(d$association %in% names(effect_colours)),
              all(d$ci_low<=d$estimate), all(d$estimate<=d$ci_high))
    x <- z$x
    y <- z$top
    w <- z$width
    h <- z$height
    lower <- z$ymin
    upper <- z$ymax
    ticks <- seq(z$tick_min,z$tick_max,length.out=1+round((z$tick_max-z$tick_min)/z$step))
    tick_labels <- strsplit(z$tick_labels,"|",fixed=TRUE)[[1]]
    if (min(d$ci_low)<lower || max(d$ci_high)>upper) {
      ticks <- pretty(range(c(0,d$ci_low,d$ci_high)),n=4)
      lower <- min(ticks)
      upper <- max(ticks)
      tick_labels <- sprintf("%.2f",ticks)
    }
    Y <- function(v) y+h*(upper-v)/(upper-lower)
    large <- !main
    rect(x,y,w,h,"white")
    line(x,Y(0),x+w,Y(0),"\u0023575757",if (large) .95 else .8,if (large) "4 4" else "3 3")
    for (j in seq_along(ticks)) {
      v <- ticks[j]
      line(x-if (large) 4 else 2.5,Y(v),x,Y(v),width=if (large) 1 else .65)
      label(x-if (large) 9 else 5,Y(v),tick_labels[j],
            if (large) 15.5 else 8.2,align="end")
    }
    for (i in seq_len(nrow(d))) {
      xc <- x+w*((i-.4)/4.2)
      colour <- effect_colours[d$association[i]]
      cap <- if (large) 4.8 else 2.3
      pen <- if (large) 1.4 else 1
      top <- Y(d$ci_high[i])
      bottom <- Y(d$ci_low[i])
      line(xc,top,xc,bottom,colour,pen)
      line(xc-cap,top,xc+cap,top,colour,pen)
      line(xc-cap,bottom,xc+cap,bottom,colour,pen)
      symbol_at(xc,Y(d$estimate[i]),"Injection",colour,if (large) 5 else 3.15,pen)
      if (d$association[i]!="Not significant") {
        star_offset <- if (large) 8 else 3.5
        star_y <- if (large || d$association[i]=="Positive") max(y+star_offset,top-star_offset) else
                    min(y+h-star_offset,bottom+star_offset)
        label(xc,star_y+star_offset*.25,"*",if (large) 30 else 16,bold=TRUE)
      }
      if (z$panel==tail(unique(axis_layout$panel),1) &&
          z$predictor %in% c("Emigration","NSAIDs","beta-lactam","Tetracycline","CODCr")) {
        line(xc,y+h,xc,y+h+if (large) 5 else 3,width=if (large) 1 else .65)
        label(xc,y+h+if (large) 9 else 5,paste0("Lag",d$lag_days[i]),
              if (large) 18 else 8.5,angle=-90,align="end")
      }
    }
    rect(x,y,w,h,"none","black",if (large) 1.4 else .85)
    cls <- if (z$predictor %in% c("Immigration","Emigration")) "Population migration" else
      if (z$predictor %in% c("pH","CODCr")) "Physicochemical parameters" else "Digital prescriptions"
    label(x+w/2,y-if (large) 14 else 7.5,z$predictor,if (large) 19 else 10.4,colour=class_colours[cls])
  }

  draw_legend <- function() {
    if (main) {
      label(661,15,"Variable type",10,align="start",bold=TRUE)
      for (i in seq_len(8)) {
        y <- 39+(i-1)*19
        rect(645,y-5,10,10,class_colours[i])
        label(662,y,names(class_colours)[i],9.7,align="start")
      }
      label(682,194,"Association",10,align="start",bold=TRUE)
      for (i in seq_along(effect_colours)) {
        x <- 672; y <- 215+(i-1)*23
        colour <- effect_colours[i]
        line(x,y-10,x,y+10,colour,.85)
        symbol_at(x,y,"Injection",colour,4.4,1.05)
        if (i==3) {
          label(x+10,y-3,"Not statistically",9,align="start")
          label(x+10,y+8,"significant",9,align="start")
        } else label(x+10,y,names(effect_colours)[i],9.5,align="start")
      }
      label(682,297,"Route",10,align="start",bold=TRUE)
      for (i in seq_along(c("Oral","Injection","Combined"))) {
        route <- c("Oral","Injection","Combined")[i]; y <- 316+(i-1)*21
        symbol_at(672,y,route,"black",4.2,1.1)
        label(684,y,route,9.5,align="start")
      }
    } else {
      label(170,42,"Variable type",24,align="start")
      keys <- c("Context factors","Population migration","Air pollution","Digital prescriptions",
                "Meteorological factors","Physicochemical parameters")
      for (i in seq_along(keys)) {
        x <- c(145,440,727)[(i+1)%/%2]
        y <- if (i%%2) 100 else 153
        rect(x,y-12,25,25,class_colours[keys[i]])
        label(x+40,y,keys[i],24,align="start")
      }
      label(1107,42,"Association",24,align="start")
      for (i in seq_along(effect_colours)) {
        x <- c(1114,1244,1404)[i]; y <- 123
        line(x,y-23,x,y+23,effect_colours[i],1.2)
        symbol_at(x,y,"Injection",effect_colours[i],10.8,1.25)
        label(x+23,y,if (i==3) "Not statistically significant" else names(effect_colours)[i],22,align="start")
      }
    }
  }

  label_layout <- read.csv(text = 'panel,order,label,alias,x,y,rotation,size,width_pct
a,13,pair,,320.106,568.745,-60.125,18,73.34
a,18,pair,,241.637,460.814,-3.585,18,73.03
a,9,pair,,429.7,585.126,72.393,17,73.67
a,14,pair,,290.806,559.87,-48.254,18,73.65
a,11,pair,,372.926,585.912,-83.866,20,77.1
a,7,pair,,480.501,557.534,48.651,20,73.05
a,8,pair,,461.656,583.137,60.522,17,72.56
a,16,pair,,258.15,510.601,-24.513,20,73.26
a,24,pair,,371.837,310.535,83.728,20,72.87
a,6,pair,,505.897,536.908,35.712,20,73.22
a,23,pair,,335.842,309.742,70.055,18,72.94
a,15,pair,,269.007,538.884,-36.384,20,72.9
a,10,pair,,402.245,599.939,84.263,20,76.88
a,5,pair,,529.124,514.338,23.842,20,72.8
a,12,pair,,342.223,590.536,-71.995,20,80.83
a,2,pair,,436.622,314.25,-70.277,20,80.81
a,1,pair,,404.296,304.658,-83.426,20,80.75
a,20,pair,,253.464,388.612,25.225,20,81.2
a,21,pair,,278.837,357.024,41.1,20,80.84
a,22,pair,,315.954,341.851,56.974,20,81.34
a,19,pair,,252.171,429.427,9.35,20,80.6
a,4,pair,,541.284,447.131,0,20,80.83
a,3,pair,,504.304,342.497,0,20,81.08
a,17,two_lines,,145.0,511,0,17,75.32
b,11,pair,,369.201,1099.398,-82.036,19,73.34
b,18,pair,,241.606,961.028,3.39,19,72.99
b,12,pair,,333.786,1103.328,-68.162,16,73.67
b,8,pair,,455.302,1086.313,59.779,20,73.66
b,10,pair,,401.972,1110.906,84.09,19,73.04
b,16,pair,,255.453,1013.523,-18.394,20,73.28
b,14,pair,,285.67,1067.344,-43.851,20,73.05
b,7,pair,,488.192,1077.99,47.05,17,76.59
b,6,pair,,502.975,1048.599,34.322,20,81.36
b,13,pair,,305.285,1094.024,-56.579,20,72.9
b,9,pair,,431.537,1109.863,72.507,20,76.88
b,5,pair,,528.683,1025.6,21.594,20,76.84
b,15,pair,,267.502,1042.023,-31.123,20,80.83
b,2,pair,,437.502,836.812,-69.318,20,80.81
b,1,pair,,404.155,830.673,-83.106,20,80.75
b,20,pair,,262.862,885.98,33.909,20,81.2
b,21,pair,,295.131,856.473,50.828,20,80.84
b,22,pair,,337.744,848.417,67.748,20,81.34
b,19,pair,,256.33,929.63,16.99,20,80.6
b,4,pair,,540.941,958.425,0,20,80.83
b,3,pair,,504.347,860.519,0,20,81.08
b,17,two_lines,,137.0,1031,0,16,75.32
b,23,pair,,99.328,777.663,0,20,80.95
b,24,pair,,98.459,755.495,0,20,77.63', stringsAsFactors = FALSE, check.names = FALSE, na.strings = character())

  leader_layout <- read.delim(file.path(folder, "radial_leaders.tsv"),
                              stringsAsFactors=FALSE, check.names=FALSE)

  axis_layout <- read.csv(text = 'panel,predictor,x,top,width,height,ymin,ymax,step,tick_min,tick_max,tick_labels
c,Immigration,699.742,263.531,163.91,194.14,-0.3016143,0.6323104,0.2,-0.2,0.6,-0.20|0.00|0.20|0.40|0.60
c,Phenolic biocides,912.114,263.531,163.91,194.14,-0.0628027,0.1637982,0.05,-0.05,0.15,-0.05|0.00|0.05|0.10|0.15
c,Aminoglycoside,1124.48,263.531,163.91,194.14,-0.1040204,0.2604523,0.1,-0.1,0.2,-0.10|0.00|0.10|0.20
c,MLS,1332.641,263.531,163.91,194.14,-0.0800729,0.1752368,0.1,0.0,0.1,0.00|0.10
c,pH,1545.008,263.531,163.91,194.14,-0.1733173,0.0951492,0.1,-0.1,0.0,-0.10|0.00
c,Emigration,699.742,495.02,163.91,194.14,-0.6303177,0.2745721,0.2,-0.6,0.2,-0.60|-0.40|-0.20|0.00|0.20
c,NSAIDs,912.114,495.02,163.91,194.14,-0.048728,0.3175461,0.1,0.0,0.3,0.00|0.10|0.20|0.30
c,beta-lactam,1124.48,495.02,163.91,194.14,-0.2186651,0.2314197,0.1,-0.2,0.2,-0.20|-0.10|0.00|0.10|0.20
c,Tetracycline,1332.641,495.02,163.91,194.14,-0.0320173,0.2080182,0.05,0.0,0.2,0.00|0.05|0.10|0.15|0.20
c,CODCr,1545.008,495.02,163.91,194.14,-0.0395445,0.4664785,0.1,0.0,0.4,0.00|0.10|0.20|0.30|0.40
d,Immigration,699.742,730.785,163.069,194.14,-0.2417546,0.6177869,0.2,-0.2,0.6,-0.20|0.00|0.20|0.40|0.60
d,Phenolic biocides,911.273,730.785,163.069,194.14,-0.07448,0.089726,0.04,-0.04,0.08,-0.04|0.00|0.04|0.08
d,Aminoglycoside,1122.799,730.785,163.069,194.14,-0.0761901,0.1911754,0.1,0.0,0.1,0.00|0.10
d,MLS,1334.324,730.785,163.069,194.14,-0.016611,0.1959657,0.05,0.0,0.15,0.00|0.05|0.10|0.15
d,pH,1545.849,730.785,163.069,194.14,-0.1154615,0.1057577,0.05,-0.1,0.1,-0.10|-0.05|0.00|0.05|0.10
d,Emigration,699.742,962.273,163.069,194.14,-0.6720502,0.2460136,0.25,-0.5,0.0,-0.50|-0.25|0.00
d,NSAIDs,911.273,962.273,163.069,194.14,-0.0723674,0.2111645,0.1,0.0,0.2,0.00|0.10|0.20
d,beta-lactam,1122.799,962.273,163.069,194.14,-0.229879,0.1549149,0.1,-0.2,0.1,-0.20|-0.10|0.00|0.10
d,Tetracycline,1334.324,962.273,163.069,194.14,-0.0411689,0.1270963,0.04,-0.04,0.12,-0.04|0.00|0.04|0.08|0.12
d,CODCr,1545.849,962.273,163.069,194.14,-0.0303624,0.3582088,0.1,0.0,0.3,0.00|0.10|0.20|0.30', stringsAsFactors = FALSE, check.names = FALSE, na.strings = character())

  draw_figure <- function() {
    ink <<- character()

    art <- c(x=9.9522, y=30.6132, w=1699.7040, h=1191.3840)
    add(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%.4fpt" height="%.4fpt" viewBox="%.4f %.4f %.4f %.4f">',
                art["w"],art["h"],art["x"],art["y"],art["w"],art["h"]))
    rect(art["x"],art["y"],art["w"],art["h"],"white")
    if (main) {
      cx <- c(a=165.59,b=168.84,c=167.35,d=165.91)
      cy <- c(a=92.98,b=275.52,c=457.10,d=649.40)
      for (p in names(cx)) {
        add(sprintf('<g id="panel-%s">',p))
        draw_rf(p,cx[p],cy[p])
        panel_tag(p)
        add("</g>")
      }
    } else {
      for (p in c("a","b")) {
        add(sprintf('<g id="panel-%s">',p))
        draw_rf(p,387.3513,if (p=="a") 451.6852 else 969.6611)
        panel_tag(p)
        add("</g>")
      }
    }
    for (p in unique(axis_layout$panel)) {
      add(sprintf('<g id="panel-%s">',p))
      for (i in which(axis_layout$panel==p)) draw_lag_panel(axis_layout[i,])
      panel_tag(p)
      add("</g>")
    }
    draw_legend()
    add("</svg>")
    svg <- file.path(folder,"FigS13_WWTP_replot.svg")
    writeLines(enc2utf8(ink),svg,useBytes=TRUE)
    pdf <- sub("[.]svg$", ".pdf", svg)
    content <- charToRaw(enc2utf8(paste(ink, collapse = "\n")))
    rsvg::rsvg_pdf(content, file = pdf)
    rsvg::rsvg_png(content, file = sub("[.]svg$", ".png", svg), width = 2400L)
    invisible(svg)
  }

  draw_figure()
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
