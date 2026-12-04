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
  rf <- read_input("abcd_RF")
  lag_model <- read_input("ef_LMM_4dp")
  hospital_model <- read_input("gh_LMM")

  class_colours <- c("Context factors"="\u0023C97868", "Population migration"="\u00236F95B8",
    "Air pollution"="\u00238F9EAA", "Antibiotic consumption"="\u0023D8B4D8",
    "Digital prescriptions"="\u0023B494C8", "Meteorological factors"="\u0023AFCB86",
    "Hospital profile"="\u0023E06C75", "Hospital continuity"="\u0023F3A64A",
    "Physicochemical parameters"="\u0023C2A665")
  effect_colours <- c("Positive"="\u0023D96871", "Negative"="\u00234E79A7", "Not significant"="\u0023878787")
  main <- "Figure6" == "Figure6"
  canvas_width <- 773.154
  canvas_height <- 752.273

  panel_letters <- read.csv(text = 'panel,x,baseline,size,stretch
a,25.7998,17.2037,25.0,1.0
b,25.7998,188.9312,25.0,1.0
c,25.7998,374.9312,25.0,1.0
d,25.7998,565.0812,25.0,1.0
e,267.6248,17.2037,25.0,1.0
f,267.6248,188.9312,25.0,1.0
g,258.0703,375.2164,25.0,1.0
h,258.8652,594.5982,25.0,1.0', stringsAsFactors = FALSE, check.names = FALSE, na.strings = character())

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

  draw_b <- function(d,cx,cy) {
    cls <- unique(d$predictor_class)
    stopifnot(nrow(d)==21L,!anyDuplicated(d$predictor), all(is.finite(d$importance_pct)),abs(sum(d$importance_pct)-100)<1e-6)
    d <- d[order(match(d$predictor_class,cls),-d$importance_pct),]
    positive <- pmax(d$importance_pct,0)
    share <- vapply(cls,function(k) 100*sum(positive[d$predictor_class==k])/sum(positive),numeric(1))
    stopifnot(abs(sum(share)-100)<1e-8,all(share>0),all(table(factor(d$predictor_class,levels=cls))==c(2,3,12,2,2)))
    ends <- c(0,cumsum(share)*3.6)
    inner <- 75.5
    outer <- 89
    base <- 13.399
    tip <- base + (inner-base-1.25)*log10(1+positive)/max(log10(1+positive))
    mid <- numeric(nrow(d))
    xy <- function(r,angle) radial_xy(cx,cy,r,angle)
    for (k in seq_along(cls)) {
      ids <- which(d$predictor_class==cls[k])
      bds <- seq(ends[k],ends[k+1],length.out=length(ids)+1L)
      mid[ids] <- (bds[-1]+bds[-length(bds)])/2
      sector(cx,cy,inner,outer,ends[k],ends[k+1],class_colours[cls[k]],.5)
      for (j in seq_along(ids)) sector(cx,cy,base,tip[ids[j]],bds[j],bds[j+1],class_colours[cls[k]],.45)
      ang <- mean(ends[c(k,k+1)])
      q <- xy((inner+outer)/2,ang)
      label(q[1],q[2],percentage(share[k]),8,angle=if(ang>90 && ang<270) ang-180 else ang,bold=TRUE,stretch=if(share[k]<4) .84 else 1)
    }
    guide <- function(i,r1,r2) {
      if (r1>=r2) return(invisible(NULL))
      a <- xy(r1,mid[i])
      b <- xy(r2,mid[i])
      line(a[1],a[2],b[1],b[2],"\u00237C8993",.33,"1.3 1.15")
    }
    link <- function(i,x,y) {
      q <- xy(outer+.7,mid[i])
      t <- x+sign(q[1]-x)*2.4
      add(sprintf('<path d="M %.4f %.4f C %.4f %.4f %.4f %.4f %.4f %.4f L %.4f %.4f" fill="none" stroke="%s" stroke-width="0.33" stroke-dasharray="1.3 1.15"/>',
          q[1],q[2],.55*q[1]+.45*t,q[2],.3*q[1]+.7*t,y,t,y,x,y,"\u00237C8993"))
    }
    val <- paste0(percentage(d$importance_pct),d$stars)
    for(i in 1:2) {
      q <- xy(55,mid[i])
      label(q[1],q[2],val[i],7.6,angle=mid[i]-90,stretch=.89)
      y <- cy-88.5+(i-1)*9
      link(i,234.5,y)
      label(236.7,y,d$predictor[i],8,align="start",stretch=.82)
      guide(i,69.3,74.8)
    }
    for(i in 3:5) {
      q <- xy(c(47,40,47)[i-2],mid[i])
      label(q[1],q[2]-4.6,d$predictor[i],8)
      label(q[1],q[2]+4.6,val[i],8)
    }
    guide(5,tip[5]+.4,35)
    for(i in 6:19) {
      y <- cy-64.52+(19-i)*9
      guide(i,tip[i]+.6,74.7)
      link(i,74.2,y)
      s <- paste(d$predictor[i],val[i])
      w <- sum(ifelse(strsplit(s,"")[[1]] %in% c("i","l","t"," ",".", "I","r","-","j"),.285,.564))*8
      label(71.6,y,s,8,align="end",stretch=min(.985,66.5/w))
    }
    for(i in 20:21) {
      q <- xy(56.5,mid[i])
      label(q[1],q[2],d$predictor[i],7.8,angle=mid[i]-270,stretch=.78)
      q <- xy(29.3,mid[i])
      label(q[1],q[2],val[i],7.3,angle=mid[i]-270,stretch=.83)
    }
    label(cx,cy-4.175,"Tier I",8,bold=TRUE)
    label(cx,cy+4.175,"ARG",8,bold=TRUE)
    label(44,cy-81,"Four settings",8,align="start",bold=TRUE)
    invisible(NULL)
  }


  draw_rf <- function(panel,cx,cy) {
    d <- rf[rf$panel==panel,]
    d <- d[order(d$order),]
    if(panel=="b") return(draw_b(d,cx,cy))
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

  short_drug <- function(s) {
    replacements <- c("Amoxicillin/clavulanic acid"="Amox/clav",
      "Benzathine benzylpenicillin"="Benz. penicillin")
    ifelse(s %in% names(replacements),unname(replacements[s]),s)
  }
  draw_hospital <- function(panel,section,x,y,w,h,show_y=TRUE) {
    d <- hospital_model[hospital_model$panel==panel & hospital_model$section==section,]
    groups <- d[!duplicated(d$order),c("order","ARG","antibiotic")]
    groups <- groups[order(groups$order),]
    ng <- nrow(groups)
    stopifnot(identical(as.integer(groups$order),seq_len(ng)),all(d$ci_low<=d$estimate),
              all(d$estimate<=d$ci_high),!anyDuplicated(d[c("order","route")]))
    lower <- if (panel=="g") -.60 else -.15
    upper <- if (panel=="g") 1.04 else .85
    lower <- min(lower,d$ci_low)
    upper <- max(upper,d$ci_high)
    X <- function(i) x+w*(i-.5)/ng
    Y <- function(v) y+h*(upper-v)/(upper-lower)
    rect(x,y,w,h,"white","black",.65)
    line(x,Y(0),x+w,Y(0),"\u0023595959",.75,"3 3")
    if (ng>1) for (j in seq_len(ng-1))
      line(X(j+.5),y,X(j+.5),y+h,"\u0023666666",.7,"3 5")
    ticks <- if (panel=="g") c(-.5,0,.5,1) else seq(0,.8,.2)
    if (show_y) for (tick in ticks) {
      line(x-2,Y(tick),x,Y(tick),width=.6)
      label(x-3,Y(tick),sprintf("%.1f",tick),7,align="end")
    }
    colours <- c("positive"="\u0023BD493D","negative"="\u00234E79A7","ns"="\u0023787878")
    for (i in seq_len(nrow(d))) {
      multi <- any(d$route[d$order==d$order[i]]!="Injection") && section %in% c("Combined","h")
      shift <- if (multi) c(Oral=-.22,Injection=0,Combined=.22)[d$route[i]] else 0
      xc <- X(d$order[i]+shift)
      colour <- if (d$stars[i]=="") colours["ns"] else
                  if (d$estimate[i]>=0) colours["positive"] else colours["negative"]
      top <- Y(d$ci_high[i])
      bottom <- Y(d$ci_low[i])
      line(xc,top,xc,bottom,colour,1.05)
      line(xc-1.4,top,xc+1.4,top,colour,1)
      line(xc-1.4,bottom,xc+1.4,bottom,colour,1)
      symbol_at(xc,Y(d$estimate[i]),d$route[i],colour,2.9,1.15)
      if (nzchar(d$stars[i])) {
        yc <- if (d$estimate[i]>=0) max(y+3,top-4) else min(y+h-3,bottom+4)
        label(xc,yc,d$stars[i],13,bold=TRUE)
      }
    }
    for (j in seq_len(ng)) {
      size <- if (panel=="h") 8 else 6.7

      label(X(j)+3,y+h+2,groups$ARG[j],size,angle=-43,align="end")
      label(X(j)+7,y+h+6,short_drug(groups$antibiotic[j]),size,angle=-43,align="end",colour="\u0023A43BA1")
    }
    if (panel=="g") label(x+w/2,y-7,if (section=="Combined") "Oral + Injection" else section,8.7,bold=TRUE)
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
a,1,value,,170.164,38.17,-85.23,8,97.91
a,2,value,,178.69,41.624,-75.69,8,97.59
a,3,name,,202.818,59.59,0,8,96.39
a,3,value,,202.818,68.99,0,8,97.9
a,4,name,,206.705,111.052,0,8,96.57
a,4,value,,206.705,120.452,0,8,96.05
a,5,name,,161.02,135.057,0,8,94.91
a,5,value,,161.02,144.457,0,8,97.52
a,6,value,,124.563,136.761,-46.86,8,98.48
a,7,value,,119.314,129.579,-38.34,8,97.14
a,8,value,,113.534,122.817,-29.82,8,97.9
a,9,value,,110.62,114.412,-21.3,8,97.59
a,10,value,,108.052,106.031,-12.78,8,97.59
a,11,value,,105.756,97.437,-4.26,8,97.91
a,12,value,,106.753,88.597,4.26,8,97.59
a,13,value,,110.002,80.371,12.78,8,96.0
a,14,value,,110.62,71.548,21.3,8,94.64
a,15,value,,116.137,64.635,29.82,8,92.55
a,16,value,,120.882,57.621,38.34,8,92.54
a,17,value,,126.614,51.388,46.86,8,92.55
a,20,value,,150.857,54.719,68.94,8,98.48
a,21,name,,158.176,32.77,82.98,8,69.46
a,21,value,,160.992,55.641,82.98,8,68.78
a,20,name,,50.15,30,0,8,97.37
a,19,pair,,39.25,39,0,8,98.34
a,18,pair,,37.6,48,0,8,86.24
a,17,name,,64.375,57,0,8,93.85
a,16,name,,49.92,66,0,8,97.95
a,15,name,,51.04,75,0,8,96.76
a,14,name,,50.36,84,0,8,98.43
a,13,name,,57.19,93,0,8,96.58
a,12,name,,44.57,102,0,8,99.41
a,11,name,,43.7,111,0,8,98.81
a,10,name,,48.575,120,0,8,99.32
a,9,name,,58.37,129,0,8,96.74
a,8,name,,54.36,138,0,8,98.12
a,7,name,,59.03,149,0,8,96.48
a,6,name,,60.14,158,0,8,95.22
a,1,name,,245.43,5,0,8,78.03
a,2,name,,244.52,14,0,8,78.65
c,1,value,,171.436,391.227,-86.451,8,84.02
c,2,value,,179.545,392.236,-79.352,8,84.05
c,3,name,,200.799,419.382,0,8,95.81
c,3,value,,200.799,428.782,0,8,97.9
c,4,name,,212.12,466.707,0,8,97.89
c,4,value,,212.12,476.107,0,8,95.33
c,5,name,,197.671,500.57,55.104,8,75.52
c,6,name,,187.617,506.072,67.518,8,80.54
c,7,value,,175.216,501.407,79.933,8,98.48
c,8,value,,165.507,502.062,-87.653,8,98.48
c,9,value,,155.884,500.615,-75.238,8,98.48
c,10,name,,138.672,512.957,-62.824,8,73.78
c,10,value,,148.34,494.127,-62.824,8,68.78
c,11,value,,140.583,489.466,-50.409,8,92.55
c,12,value,,134.251,482.955,-37.995,8,92.54
c,13,value,,129.467,475.235,-25.58,8,95.5
c,14,value,,126.454,466.666,-13.166,8,95.51
c,15,value,,122.354,457.69,-0.751,8,97.54
c,16,value,,126.217,448.609,11.663,8,95.5
c,17,value,,129.004,439.965,24.078,8,95.5
c,18,value,,133.585,432.122,36.492,8,95.5
c,19,value,,139.744,425.447,48.907,8,95.5
c,20,name,,138.054,403.544,61.321,8,81.17
c,20,value,,147.926,421.59,61.321,8,78.26
c,21,name,,150.071,397.875,73.736,8,74.73
c,21,value,,156.014,418.245,73.736,8,78.26
c,24,pair,,39.03,393,0,8,98.36
c,23,pair,,42.145,402,0,8,98.24
c,22,pair,,41.255,411,0,8,98.24
c,19,name,,47.26,420,0,8,97.67
c,18,name,,49.92,429,0,8,97.85
c,17,name,,53.69,438,0,8,98.53
c,16,name,,51.48,447,0,8,98.27
c,15,name,,51.03,458,0,8,98.3
c,14,name,,49.48,478,0,8,98.55
c,13,name,,50.815,496,0,8,97.3
c,12,name,,49.265,506,0,8,97.48
c,11,name,,53.25,515,0,8,96.94
c,9,name,,52.15,524,0,8,98.22
c,8,name,,51.255,533,0,8,97.75
c,1,name,,248.355,371,0,8,79.29
c,2,name,,242.835,380,0,8,81.28
c,5,value,,244.7,530,0,8,79.28
c,6,value,,242.155,539,0,8,77.12
c,7,name,,233.395,548,0,8,80.81
d,1,name,,176.264,595.083,-79.208,8,79.29
d,1,value,,172.173,616.542,-79.208,8,96.05
d,2,name,,196.092,601.797,-57.624,8,81.28
d,2,value,,182.63,623.029,-57.624,8,95.33
d,3,name,,209.516,627.163,0,8,95.81
d,3,value,,209.516,636.563,0,8,98.22
d,4,name,,207.433,666.719,0,8,97.89
d,4,value,,207.433,676.119,0,8,97.54
d,5,name,,193.287,694.782,58.9,8,75.52
d,6,name,,183.183,699.506,70.98,8,80.77
d,7,name,,172.677,704.99,83.06,8,79.47
d,8,value,,161.789,695.215,-84.86,8,97.52
d,9,value,,152.292,693.338,-72.78,8,97.52
d,10,value,,143.398,689.515,-60.7,8,97.52
d,11,value,,137.484,681.664,-48.619,8,92.55
d,12,value,,128.951,676.787,-36.539,8,95.33
d,13,value,,124.038,668.446,-24.459,8,95.33
d,14,value,,120.979,659.261,-12.379,8,97.54
d,15,value,,119.911,649.64,-0.299,8,97.54
d,16,value,,120.879,640.008,11.781,8,97.54
d,17,name,,108.316,623.924,23.862,8,71.43
d,17,value,,126.932,632.158,23.862,8,68.78
d,18,value,,128.668,622.4,35.942,8,97.54
d,19,name,,124.318,603.172,48.022,8,78.49
d,19,value,,138.17,618.567,48.022,8,78.26
d,20,value,,144.476,612.123,60.102,8,95.5
d,21,value,,151.835,605.606,72.182,8,97.54
d,24,pair,,37.6,585,0,8,94.27
d,23,pair,,38.145,594,0,8,98.71
d,22,pair,,39.035,603,0,8,98.72
d,21,name,,49.92,612,0,8,97.85
d,20,name,,51.03,621,0,8,98.3
d,18,name,,47.26,630,0,8,97.67
d,16,name,,49.265,639,0,8,97.48
d,15,name,,49.48,650,0,8,98.55
d,14,name,,50.815,669,0,8,97.3
d,13,name,,51.255,680,0,8,97.75
d,12,name,,52.145,689,0,8,98.22
d,11,name,,52.15,698,0,8,98.22
d,10,name,,51.48,707,0,8,98.27
d,9,name,,47.47,716,0,8,98.54
d,8,name,,57.035,725,0,8,96.94
d,5,value,,244.7,724,0,8,79.28
d,6,value,,243.975,733,0,8,79.98
d,7,value,,243.975,742,0,8,80.74', stringsAsFactors = FALSE, check.names = FALSE, na.strings = character())

  leader_layout <- read.delim(file.path(folder, "radial_leaders.tsv"),
                              stringsAsFactors=FALSE, check.names=FALSE)

  axis_layout <- read.csv(text = 'panel,predictor,x,top,width,height,ymin,ymax,step,tick_min,tick_max,tick_labels
e,Immigration,289.094,21.751,64.066,65.586,-0.240769,0.2112583,0.1,-0.2,0.2,-0.20|-0.10|0.00|0.10|0.20
e,Phenolic biocides,384.664,21.751,64.066,65.586,-0.0312104,0.0684723,0.025,-0.025,0.05,-0.02|0.00|0.02|0.05
e,Aminoglycoside,480.239,21.751,64.066,65.586,-0.0454741,0.0865056,0.05,0.0,0.05,0.00|0.05
e,MLS,575.809,21.751,64.066,65.586,-0.0399482,0.0569365,0.02,-0.02,0.04,-0.02|0.00|0.02|0.04
e,Emigration,286.971,101.177,64.066,65.586,-0.2257505,0.1055505,0.1,-0.2,0.1,-0.20|-0.10|0.00|0.10
e,NSAIDs,382.541,101.177,64.066,65.586,-0.0300421,0.1411787,0.05,0.0,0.1,0.00|0.05|0.10
e,beta-lactam,478.116,101.177,64.066,65.586,-0.0998143,0.0734782,0.05,-0.05,0.05,-0.05|0.00|0.05
e,Tetracycline,573.686,101.177,64.066,65.586,-0.0140983,0.0875371,0.02,0.0,0.08,0.00|0.02|0.04|0.06|0.08
f,Immigration,285.735,181.401,64.066,65.586,-0.1282762,0.2989529,0.1,-0.1,0.2,-0.10|0.00|0.10|0.20
f,Phenolic biocides,381.305,181.401,64.066,65.586,-0.046685,0.0536506,0.025,-0.025,0.05,-0.02|0.00|0.03|0.05
f,Aminoglycoside,476.88,181.401,64.066,65.586,-0.0586836,0.0906674,0.05,-0.05,0.05,-0.05|0.00|0.05
f,MLS,572.45,181.401,64.066,65.586,-0.0053478,0.1122959,0.03,0.0,0.09,0.00|0.03|0.06|0.09
f,Emigration,285.735,270.233,64.066,65.586,-0.4262812,0.0334241,0.1,-0.4,0.0,-0.40|-0.30|-0.20|-0.10|0.00
f,NSAIDs,381.305,270.233,64.066,65.586,-0.0751788,0.1210015,0.04,-0.04,0.12,-0.04|0.00|0.04|0.08|0.12
f,beta-lactam,476.88,270.233,64.066,65.586,-0.1346158,0.0701677,0.05,-0.1,0.05,-0.10|-0.05|0.00|0.05
f,Tetracycline,572.45,270.233,64.066,65.586,-0.0281724,0.0828322,0.025,-0.025,0.075,-0.02|0.00|0.02|0.05|0.08', stringsAsFactors = FALSE, check.names = FALSE, na.strings = character())

  draw_figure <- function() {
    ink <<- character()

    art <- c(x=-3.0, y=-7.5, w=774.5, h=759.5)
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
    add('<g id="panel-g">')
    panel_tag("g")
    draw_hospital("g","Oral",300,383,71.5,56)
    draw_hospital("g","Combined",374.5,383,373,56,FALSE)
    draw_hospital("g","Injection",300,489,447.5,58)
    add('</g><g id="panel-h">')
    panel_tag("h")
    draw_hospital("h","h",295,611,452.5,85)
    add('</g>')
    draw_legend()
    add("</svg>")
    svg <- file.path(folder,"Figure6_replot.svg")
    writeLines(enc2utf8(ink),svg,useBytes=TRUE)
    pdf <- sub("[.]svg$", ".pdf", svg)
    content <- charToRaw(enc2utf8(paste(ink, collapse = "\n")))
    rsvg::rsvg_pdf(content, file = pdf)
    rsvg::rsvg_png(content, file = sub("[.]svg$", ".png", svg), width = 3600L)
    invisible(svg)
  }

  draw_figure()
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
