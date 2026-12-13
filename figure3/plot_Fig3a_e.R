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

  sites <- c("Hospital", "WWTP", "Community", "Wet market")
  site_cols <- c(Hospital="\u0023E06C75", WWTP="\u00234E79A7", Community="\u00236EC5C1", "Wet market"="\u0023E9C95B")
  city_cols <- c(BJ="\u00234E79A7", CQ="\u0023E06C75", GY="\u00236CBF84", GZ="\u00236EC5C1",
                 HF="\u0023F3A64A", HK="\u0023E9C95B", HR="\u0023B38BCB", NJ="\u0023C08F5A",
                 SZ="\u00238FD0C7", XA="\u0023F6A6B2", XM="\u00239AD97C", ZB="\u0023D8B4D8")
  arg_cols <- c(multidrug="\u00237E6BB5", beta_lactam="\u00237DA34D", polymyxin="\u002375C0C1",
                mupirocin="\u00235F9EA0", bacitracin="\u0023D6B97A", MLS="\u002374C2B3",
                aminoglycoside="\u00234E79A7", tetracycline="\u0023E8D98F",
                other_peptide_antibiotics="\u00239FD58A", quinolone="\u00239A84D6",
                streptothricin="\u00236DBDE3", trimethoprim="\u0023E39A9A", chloramphenicol="\u0023B5658D",
                fosfomycin="\u0023B7E0E5", vancomycin="\u0023AFC9A0", sulfonamide="\u0023C8A24B",
                rifamycin="\u0023A9C98A", florfenicol="\u0023AFC7E8", bleomycin="\u0023E39B76",
                bicyclomycin="\u00238BCB88", pleuromutilin_tiamulin="\u0023E4CF62",
                novobiocin="\u002372B77E", defensin="\u0023B7D989", antibacterial_fatty_acid="\u00237FB8B5",
                fusidic_acid="\u0023E6BAC4", tunicamycin="\u00239AA3A8", tetracenomycin_C="\u0023D8BB92",
                edeine="\u00238FB6E8", Others="\u0023D0D0D0")
  arg_key <- function(x) {
    k <- tolower(x)
    k[k %in% c("mls","macrolide-lincosamide-streptogramin")] <- "MLS"
    k[k == "beta-lactam"] <- "beta_lactam"
    k[k == "others"] <- "Others"
    k[k == "tetracenomycin_c"] <- "tetracenomycin_C"
    k
  }
  arg_label <- function(x) {
    v <- tools::toTitleCase(gsub("_", " ", x, fixed=TRUE))
    v[x == "MLS"] <- "MLS"
    v[x == "other_peptide_antibiotics"] <- "OPA"
    v[x == "beta_lactam"] <- "Beta-lactam"
    v
  }

  pen <- function(bounds) {
    x <- function(v) unit((v-bounds[1])/diff(bounds[c(1,3)]), "npc")
    y <- function(v) unit((bounds[4]-v)/diff(bounds[c(2,4)]), "npc")
    dx <- function(v) unit(v/diff(bounds[c(1,3)]), "npc")
    dy <- function(v) unit(v/diff(bounds[c(2,4)]), "npc")
    scale <- convertWidth(unit(1,"npc"), "in", valueOnly=TRUE)*72/diff(bounds[c(1,3)])
    text <- function(a,b,labels,sz=8,col="\u0023141414",face="plain",align="centre",rot=0) {
      grid.text(labels,x(a),y(b),just=c(align,"centre"),rot=rot,
                gp=gpar(fontfamily="sans",fontsize=sz*scale,col=col,fontface=face,lineheight=.98))
    }
    fit <- function(a,b,labels,sz,span,col,face) {
      width <- vapply(labels,function(value) {
        grob <- textGrob(value,gp=gpar(fontsize=sz*scale,fontfamily="sans",fontface=face))
        convertWidth(grobWidth(grob),"points",valueOnly=TRUE)/scale
      },numeric(1))
      text(a,b,labels,sz*pmin(1,span/pmax(width,.001)),col,face,"right")
    }
    line <- function(a,b,c,d,col="\u0023292929",lw=.55,lty=1) {
      grid.segments(x(a),y(b),x(c),y(d),gp=gpar(col=col,lwd=lw*scale,lty=lty,lineend="butt"))
    }
    rect <- function(a,b,c,d,fill=NA,col=NA,lw=.5) {
      grid.rect(x((a+c)/2),y((b+d)/2),dx(c-a),dy(d-b),gp=gpar(fill=fill,col=col,lwd=lw*scale))
    }
    dot <- function(a,b,r,fill,col=NA,lw=.5) {
      grid.circle(x(a),y(b),r=dx(r),gp=gpar(fill=fill,col=col,lwd=lw*scale))
    }
    poly <- function(a,b,fill,col=NA,lw=.5,id=NULL) {
      grid.polygon(x(a),y(b),id=id,gp=gpar(fill=fill,col=col,lwd=lw*scale,linejoin="round"))
    }
    list(text=text,fit=fit,line=line,rect=rect,dot=dot,poly=poly)
  }
  gradient <- function(x, breaks, cols, space="Lab") {
    t <- approx(breaks,seq(0,1,length.out=length(breaks)),xout=x,rule=2)$y
    rgb <- grDevices::colorRamp(cols,space=space)(t)
    grDevices::rgb(pmax(0,pmin(rgb[,1],255)),pmax(0,pmin(rgb[,2],255)),
                   pmax(0,pmin(rgb[,3],255)),maxColorValue=255)
  }
  squares <- function(g,x,y,labels,cols,step=9,font=7,sw=7) {
    yy <- y+(seq_along(labels)-1)*step
    g$rect(x,yy-sw/2,x+sw,yy+sw/2,cols)
    g$text(x+sw+2,yy,labels,font,align="left")
  }

  draw_a <- function(g, dots, bars) {
    bars <- bars[order(-bars$total_count),]
    yy <- setNames(seq(35.23,261.38,length.out=nrow(bars)),bars$species)
    g$text(3,12,"a",24,align="left")
    g$text(20,12,"Number of ARG-carrying contigs",7.6,align="left")
    right <- 127
    xx <- function(n) right - 119.06*n/90321
    g$rect(xx(bars$total_count),yy-4.8,right,yy+4.8,"\u0023B7D7E8","\u00239EC5DA",.3)
    g$line(xx(max(bars$total_count)*1.05),29.28,right,29.28,"\u0023667780",.35)
    ticks <- c(0,30000,60000)
    g$line(xx(ticks),27.8,xx(ticks),29.3,"\u002356717A",.4)
    g$text(xx(ticks),23.2,ticks,7.3)
    g$text(2,yy,bars$species,8.5,ifelse(bars$highlight>0,"\u0023CB292C","\u0023161616"),"italic","left")

    dx <- 6.8
    start <- 132.89
    bubble_col <- function(v) gradient(v,c(0,.01,.02,.05),c("\u0023F7F7F7","\u0023F6D6B8","\u0023E98B4A","\u0023B30000"))
    for (s in sites) {
      q <- dots[dots$setting==s,]; cities <- names(city_cols)[names(city_cols) %in% q$city]
      centers <- start+(seq_along(cities)-1)*dx
      g$rect(centers[1]-dx/2,3.4,tail(centers,1)+dx/2,13.9,site_cols[s])
      g$rect(centers-dx/2,16.4,centers+dx/2,27.2,city_cols[cities])
      g$rect(centers[1]-dx/2-.25,29.25,tail(centers,1)+dx/2+.25,267.4,NA,"\u0023303030",.65)
      q <- q[q$fraction>0,]
      rad <- sqrt(if(length(cities)==12) 665.73 else 559.47)*sqrt(q$fraction)/2
      g$dot(centers[match(q$city,cities)],yy[q$species],rad,bubble_col(q$fraction))
      start <- tail(centers,1)+10.05
    }
    g$text(454.3,8.5,"Setting",9,align="left")
    g$text(454.3,22.2,"City",9,align="left")
    nm <- setdiff(names(bars),c("species","total_count","highlight"))
    comp <- as.matrix(bars[,nm,drop=FALSE])
    ord <- order(colSums(comp), decreasing=TRUE); comp <- comp[,ord,drop=FALSE]
    cum <- rep(457.02,nrow(bars))
    for (tp in colnames(comp)) {
      end <- cum + 62.52*comp[,tp]
      g$rect(cum,yy-5.95,end,yy+5.95,arg_cols[arg_key(tp)])
      cum <- end
    }
    g$text(525,43,"Sample type",7.1,align="left")
    squares(g,525,54,sites,site_cols[sites],8.4,7,7.3)
    g$text(525,92,"City",7.1,align="left")
    squares(g,525,102,names(city_cols),city_cols,8.45,7,7.3)
    g$text(525,234,"Fraction of\nARG-carrying contigs",6.9,align="left")
    f <- c(.01,.02,.05)
    g$dot(528,247+0:2*9,sqrt(f/.05)*4.3,bubble_col(f),"\u0023444444",.25)
    g$text(535,247+0:2*9,c("1%","2%","5%"),6.8,align="left")
    legend_types <- c("multidrug","beta_lactam","MLS","aminoglycoside","tetracycline",
                      "bacitracin","polymyxin","streptothricin","trimethoprim","chloramphenicol",
                      "quinolone","fosfomycin","other_peptide_antibiotics","vancomycin","sulfonamide",
                      "rifamycin","florfenicol","bleomycin","bicyclomycin")
    g$text(577,57,"ARG types",7.1,align="left")
    squares(g,577,69,arg_label(legend_types),arg_cols[legend_types],8.45,6.8,7.3)
  }

  b_types <- c("Multidrug","MLS","beta_lactam","Bacitracin","Aminoglycoside","Tetracycline",
              "Polymyxin","Others","Mupirocin","Chloramphenicol","Trimethoprim")
  b_compartments <- c("Chromosome","Plasmid","Phage")

  read_b <- function(root) {
    # The repository table is the source. The identical copy in input/
    # lets the figure3 folder run on its own.
    path <- file.path(root, "..", "Fig3b.txt")
    if (!file.exists(path)) path <- file.path(root, "input", "Fig3b.txt")
    if (!file.exists(path)) stop("Missing Fig3b.txt in the repository root or figure3/input.")
    lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
    lines <- lines[nzchar(trimws(lines))]
    if (length(lines) < 2L) stop("Empty Fig3b.txt: ", path)
    lines[1L] <- sub("^\ufeff", "", lines[1L])
    # Columns are padded with spaces or separated by tabs. Keep the single
    # space in 'Wet market' intact.
    lines <- gsub("[[:blank:]]{2,}|\t", "\t", trimws(lines))
    d <- read.delim(text = paste(lines, collapse = "\n"), colClasses = "character",
                    check.names = FALSE, quote = "", comment.char = "",
                    fill = FALSE, row.names = NULL, strip.white = TRUE)
    required <- c("ARG_type", "Display_ARG_type", "Genetic_compartment",
                  "Setting", "Fraction_of_all_classified_ORFs")
    if (anyDuplicated(names(d)) || !setequal(required, names(d)))
      stop("Fig3b.txt must use the five fraction-table columns: ",
           paste(required, collapse = ", "))
    d <- d[required]
    if (anyNA(d) || any(!nzchar(unlist(d[1:4], use.names = FALSE))))
      stop("Missing labels or fractions in Fig3b.txt.")
    if (anyDuplicated(d[c("ARG_type", "Genetic_compartment", "Setting")]))
      stop("Duplicate ARG type, compartment and setting in Fig3b.txt.")
    if (anyDuplicated(unique(d[c("ARG_type", "Display_ARG_type")])$ARG_type))
      stop("One ARG_type is mapped to more than one display category in Fig3b.txt.")

    share <- suppressWarnings(as.numeric(d$Fraction_of_all_classified_ORFs))
    if (any(!is.finite(share) | share < 0 | share > 1))
      stop("Fig3b.txt fractions must be finite numbers between zero and one.")
    # Each published fraction is rounded to six decimal places. draw_b scales
    # the plot by the sum of the supplied fractions to absorb rounding error.
    if (abs(sum(share) - 1) > nrow(d) * 0.5e-6 + 1e-12)
      stop("Fig3b.txt fractions must sum to one within rounding precision.")

    # Combine detailed types using their supplied labels, including 'Others'.
    flows <- stats::aggregate(list(share = share),
                             by = list(arg_type = d$Display_ARG_type,
                                       compartment = d$Genetic_compartment,
                                       setting = d$Setting), FUN = sum)
    if (!setequal(flows$arg_type, b_types) ||
        !setequal(flows$compartment, b_compartments) ||
        !setequal(flows$setting, sites) ||
        nrow(flows) != length(b_types) * length(b_compartments) * length(sites))
      stop("Incomplete or unexpected Fig3b.txt display groups.")
    if (any(tapply(flows$share, flows$setting, sum) <= 0))
      stop("Fig3b.txt requires a positive total for each setting.")
    flows
  }

  prepare_c <- function(d) {
    required <- c("setting", "mobile_orfs", "classified_orfs")
    if (!all(required %in% names(d)))
      stop("Fig3c_samples.txt requires: ", paste(required, collapse = ", "))
    d$setting <- trimws(as.character(d$setting))
    for (nm in required[2:3]) {
      x <- suppressWarnings(as.numeric(as.character(d[[nm]])))
      if (any(!is.finite(x) | x < 0 | x != floor(x)))
        stop("Expected non-negative whole counts in ", nm, ".")
      d[[nm]] <- x
    }
    if (any(d$classified_orfs == 0 | d$mobile_orfs > d$classified_orfs))
      stop("Invalid numerator or denominator in Fig3c_samples.txt.")
    d$fraction <- d$mobile_orfs / d$classified_orfs
    if (!setequal(d$setting, sites) ||
        any(!is.finite(d$fraction) | d$fraction < 0 | d$fraction > 1))
      stop("Invalid Fig3c_samples.txt: expected four settings and fractions in [0, 1].")
    if (!"jitter_x" %in% names(d)) {
      d$jitter_x <- numeric(nrow(d))
      for (s in sites) {
        idx <- which(d$setting == s)
        d$jitter_x[idx] <- 8 * ((seq_along(idx) * 0.61803398875) %% 1) - 6
      }
    } else {
      d$jitter_x <- suppressWarnings(as.numeric(as.character(d$jitter_x)))
      if (any(!is.finite(d$jitter_x))) stop("Invalid jitter_x.")
    }
    d
  }

  draw_b <- function(g,d) {
    type <- b_types
    ctx <- b_compartments
    cc <- c(Chromosome="\u00237DA34D",Plasmid="\u00239A84D6",Phage="\u0023E39B76")
    m1 <- xtabs(share~arg_type+compartment,d)[type,ctx]
    m2 <- xtabs(share~compartment+setting,d)[ctx,sites]
    # Fit the ribbons to a common height. Only the geometry needs rescaling.
    ky <- 152.65 / sum(m1)
    starts <- function(v, top, gap)
      top + head(c(0, cumsum(v * ky + gap)), -1)
    y1 <- starts(rowSums(m1), 4.10, 7.32)
    y2 <- starts(rowSums(m2), 14.38, 16.12)
    y3 <- starts(colSums(m2), 14.38, 14.66)
    ribbon <- function(x1,x2,left,right,h,color) {
      tt <- seq(0,1,length.out=48)

      xx <- x1+(x2-x1)*(1.5*tt-1.5*tt^2+tt^3)
      yy <- left+(right-left)*(3*tt^2-2*tt^3)
      g$poly(c(xx,rev(xx)),c(yy,rev(yy+h)),adjustcolor(color,alpha.f=.44))
    }
    links <- function(m,x1,x2,s,t,color) {
      for(i in seq_len(nrow(m))) for(j in seq_len(ncol(m))) {
        h <- m[i,j]*ky
        if(h>0) ribbon(x1,x2,s[i],t[j],h,color[i])
        s[i] <- s[i]+h; t[j] <- t[j]+h
      }
    }
    links(m1,666.2,812.2,y1,y2,arg_cols[arg_key(type)])
    links(m2,825.4,965.2,y2,y3,cc[ctx])
    block <- function(x,y,v,color) g$rect(x,y,x+13.2,y+v*ky,color,"\u0023555555",.32)
    block(653,y1,rowSums(m1),arg_cols[arg_key(type)])
    block(812.2,y2,rowSums(m2),cc)
    block(965.2,y3,colSums(m2),site_cols[sites])
    # The file already reports fractions of the overall total. Sum them
    # directly. At the published six-decimal precision, a tenth of a
    # percentage point has three remaining decimals. Use half-up rounding.
    label <- function(v, n) {
      tenths <- round(v * 1000, digits = 3)
      sprintf("%s (%.1f%%)", n, floor(tenths + 0.5) / 10)
    }
    g$text(669.1,y1+rowSums(m1)*ky/2,label(rowSums(m1),type),7.15,align="left")
    g$text(818.8,y2+rowSums(m2)*ky+8.4,label(rowSums(m2),ctx),7.6)
    g$text(968.5,y3+colSums(m2)*ky+8.4,label(colSums(m2),c(sites[1:3],"Wet Market")),7.6)
    for(j in 1:4) {
      v <- m2[,j]
      mid <- y3[j]+(cumsum(v)-v/2)*ky

      for (i in 2:3) mid[i] <- max(mid[i],mid[i-1]+7.0)
      g$text(959.7,mid,sprintf("%.1f%%",100*v/sum(v)),6.25,"\u00232864B4",align="right")
    }
    g$text(626,12,"b",24,align="left")
  }

  draw_c <- function(g,d,letters=NULL) {
    col <- c("\u0023E15759","\u00234E79A7","\u002376B7B2","\u0023E3BA22")
    center <- 50+(0:3)*53.333
    ypos <- function(v) 435.52-127.35*v
    g$text(3,282,"c",24,align="left")
    g$line(29.8,289,29.8,435.52);g$line(29.8,435.52,252,435.52)
    tick <- seq(0,1,.25)
    g$line(27.2,ypos(tick),29.8,ypos(tick))
    g$text(25.5,ypos(tick),sprintf("%.2f",tick),6.4,align="right")
    g$text(7,369,"Mobile ARG fraction",7.7,rot=90)
    for(i in 1:4) {
      q <- d[d$setting==sites[i],]
      v <- q$fraction
      g$dot(center[i]+q$jitter_x,ypos(v),.86,adjustcolor(col[i],alpha.f=.72))
      if (length(v) > 1L && diff(range(v)) > 0) {
        density <- stats::density(v,from=min(v),to=max(v),n=410)
        lo <- center[i]+11.5
        g$poly(c(lo,lo+21*density$y/max(density$y),lo),
               ypos(c(density$x[1],density$x,tail(density$x,1))),adjustcolor(col[i],alpha.f=.83))
      }
      stats <- boxplot.stats(v)$stats; m <- center[i]+5.7
      g$line(m,ypos(stats[1]),m,ypos(stats[5]),"white",.70)
      g$rect(m-1.55,ypos(stats[4]),m+1.55,ypos(stats[2]),"white")
      g$line(m-2,ypos(stats[3]),m+2,ypos(stats[3]),col[i],.9)
      if (!is.null(letters))
        g$text(center[i]+8,294.4,letters$letters[match(sites[i],letters$setting)],9.4,col[i])
      g$text(center[i]+8,304.2,sprintf("%.2f",mean(v)),9.5,col[i])
      g$text(center[i]+8,441.4,sites[i],6.5)
    }
  }

  draw_d <- function(g,d) {
    order <- c("Hospital","WWTP","Community","Wet market")
    sp <- unique(d[order(d$row),"species"])
    xs <- c(145.6,176.7,207.8,238.9)
    ys <- 461.2+16*(seq_along(sp)-1)
    colors <- c("\u0023F4FBF9","\u0023E2F3EE","\u0023C8E8E0","\u0023AEE0D6","\u00238FD0C7","\u002374BEB4")
    limits <- range(d$mean_burden)
    fill <- function(v) gradient(v,seq(limits[1],limits[2],length.out=6),colors)
    g$text(3,454,"d",24,align="left")
    g$rect(126,451.5,256.7,694,NA,"\u0023313131",.6)
    g$line(xs,452,xs,693,"\u0023F2F2F2",.4)
    g$line(126,ys,256.7,ys,"\u0023F2F2F2",.4)
    g$text(121.5,ys,sp,8.7,"\u0023C1272D","italic","right")
    cols <- ifelse(d$hospital_comparison=="Different","\u0023D73027","\u00233D3D3D")
    x <- xs[match(d$setting,order)]; y <- ys[d$row]
    g$dot(x,y,4.8,fill(d$mean_burden),cols,.58)
    g$text(x,y,d$letters,7.4,cols)
    for(i in 1:4) g$text(xs[i]+2,702.9,order[i],8,rot=25)
    g$text(3,709,"Mean ARG burden\nper MAG",7.2,align="left")
    v <- seq(limits[1],limits[2],length.out=90)
    g$rect(72+seq(0,50,length.out=90),697.5,72+seq(0,50,length.out=90)+.64,707.3,fill(v))
    br <- c(15,20,25,30,35)
    g$text(72+50*(br-limits[1])/diff(limits),714.7,br,6.1)
  }

  draw_e <- function(g,d) {
    types <- c("Multidrug","MLS","Polymyxin","Bacitracin","beta-lactam","Others")
    xdot <- 366.4+(0:5)*14.34
    yellow <- c("\u0023FFFDF2","\u0023FBF4D2","\u0023F5E7A8","\u0023EFD87D","\u0023E9C95B","\u0023D6AF3E","\u0023B9902A")
    gold <- function(v) gradient(v,seq(0,100,length.out=length(yellow)),yellow)
    size <- function(v) .19+2.15*sqrt(pmax(v-.5,0)/28.5)
    top <- 288
    for(s in sites) {
      q <- d[d$setting==s,]
      groups <- unique(q[,c("row","species","n_mags")])
      groups <- groups[order(groups$row),]
      y <- top+(groups$row-1)*5.87
      g$rect(281.8,top-3.5,551.2,tail(y,1)+3.5,NA,"\u0023303030",.58)
      g$line(452.4,top-3.5,452.4,tail(y,1)+3.5,"\u0023353535",.82)
      g$text(272,mean(range(y)),s,10,rot=90)
      g$fit(360,y,sprintf("%s (%d)",groups$species,groups$n_mags),5.55,77,"\u0023B71921","italic")
      cum <- rep(466.85,nrow(groups))
      for(j in seq_along(types)) {
        sub <- q[q$arg_type==types[j],]; sub <- sub[match(groups$row,sub$row),]
        end <- cum+2.3275*sub$mean_type_burden
        g$rect(cum,y-1.82,end,y+1.82,arg_cols[arg_key(types[j])])
        cum <- end
        keep <- sub$positive_mags>0
        g$dot(xdot[j],y[keep],size(sub$mean_type_burden[keep]),
              gold(100*sub$positive_mags[keep]/sub$n_mags[keep]))
      }
      top <- tail(y,1)+9.71
    }
    g$text(261,282,"e",24,align="left")
    for(j in seq_along(types)) {
      s <- if(types[j]=="beta-lactam") "Beta-lactam" else types[j]
      g$text(xdot[j]-1,693,s,7.2,align="right",rot=60)
    }
    for(i in c(0,10,20,30)) g$text(466.85+2.3275*i,693,i,7.2,rot=60)
    g$text(561,308,"% MAGs",8.8,align="left")
    v <- seq(0,100,length.out=64)
    g$rect(565,373-v*.54,578,373-v*.54+1,gold(v))
    g$text(580,373-c(0,25,50,75,100)*.54,c(0,25,50,75,100),6.9,align="left")
    g$text(560,406,"mean ARG\nburden\n(copies per\ngenome)",8.3,align="left")
    g$dot(571,c(444,459),size(c(10,20)),"\u0023333333")
    g$text(578,c(444,459),c("10","20"),7.1,align="left")
    g$text(559,500,"Burden type",9,align="left")
    squares(g,561,516,c("Multidrug","MLS","Polymyxin","Bacitracin","Beta-lactam","Others"),
            arg_cols[arg_key(types)],11.7,7.6,6.3)
  }

  plot_fig3a_e <- function(root = ".", out_dir = file.path(root, "figures"),
                          panel_names = c("a", "b", "c", "d", "e"),
                          png_preview = FALSE) {
    panel_names <- unique(trimws(panel_names))
    if (!length(panel_names) || any(!panel_names %in% c("a", "b", "c", "d", "e")))
      stop("panel_names must contain one or more of: a, b, c, d, e")
    read_table <- function(suffix, optional = FALSE) {
      path <- file.path(root, "input", paste0("Fig3", suffix, ".txt"))
      if (!file.exists(path)) {
        if (optional) return(NULL)
        stop("Input file not found: ", path)
      }
      lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
      lines <- lines[nzchar(trimws(lines))]
      if (!length(lines)) stop("Empty input file: ", path)
      lines[1L] <- sub("^\ufeff", "", lines[1L])
      if (!grepl("\t", lines[1L], fixed = TRUE))
        lines[1L] <- gsub("[[:space:]]+", "\t", trimws(lines[1L]))
      read.delim(text = paste(lines, collapse = "\n"),
                 stringsAsFactors = FALSE, check.names = FALSE,
                 quote = "", comment.char = "", na.strings = character(),
                 strip.white = TRUE)
    }
    panels <- list()
    if ("a" %in% panel_names) {
      dots <- read_table("a_dots")
      bars <- read_table("a_bars")
      stopifnot(!anyDuplicated(dots[c("species", "setting", "city")]),
                setequal(dots$species, bars$species),
                all(dots$fraction >= 0 & dots$fraction <= 1))
      panels$a <- function(g) draw_a(g, dots, bars)
    }
    if ("b" %in% panel_names) {
      flows <- read_b(root)
      panels$b <- function(g) draw_b(g, flows)
    }
    if ("c" %in% panel_names) {
      samples <- prepare_c(read_table("c_samples"))
      letters <- read_table("c_letters", optional = TRUE)
      if (!is.null(letters)) {
        if (!all(c("setting", "letters") %in% names(letters)))
          stop("Fig3c_letters.txt requires: setting, letters")
        letters$setting <- trimws(as.character(letters$setting))
        stopifnot(!anyDuplicated(letters$setting),
                  setequal(samples$setting, letters$setting))
      }
      panels$c <- function(g) draw_c(g, samples, letters)
    }
    if ("d" %in% panel_names) {
      burden <- read_table("d")
      panels$d <- function(g) draw_d(g, burden)
    }
    if ("e" %in% panel_names) {
      composition <- read_table("e")
      stopifnot(!anyDuplicated(composition[c("setting", "species", "arg_type")]),
                all(composition$positive_mags <= composition$n_mags))
      panels$e <- function(g) draw_e(g, composition)
    }
    bounds <- list(a = c(0, 0, 622, 272), b = c(624, 0, 1009, 234),
                   c = c(0, 271, 258, 450), d = c(0, 443, 260, 724),
                   e = c(258, 273, 618, 717))

    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    render_one <- function(name, format = "pdf") {
      box <- bounds[[name]]
      path <- file.path(out_dir, paste0("Fig3", name, ".", format))
      if (format == "pdf") {
        pdf(path, width = (box[3] - box[1]) / 70,
            height = (box[4] - box[2]) / 70,
            useDingbats = FALSE, bg = "white")
      } else {
        png(path, width = (box[3] - box[1]) / 70,
            height = (box[4] - box[2]) / 70,
            units = "in", res = 220, bg = "white")
      }
      on.exit(dev.off(), add = TRUE)
      grid.newpage()
      panels[[name]](pen(box))
    }
    for (name in panel_names) {
      render_one(name)
      if (isTRUE(png_preview)) render_one(name, "png")
    }
    invisible(normalizePath(out_dir))
  }

  args <- figure_args
  root <- if (length(args)) args[1L] else figure_dir
  out <- if (length(args) >= 2L) args[2L] else file.path(root, "figures")
  panel_names <- if (length(args) >= 3L) strsplit(args[3L], ",", fixed = TRUE)[[1L]] else getOption("fig3.panels", c("a", "b", "c", "d", "e"))
  png_preview <- length(args) >= 4L && tolower(args[4L]) %in% c("png", "true", "--png")
  if (!is.null(caller) && is.environment(caller$envir))
    assign("plot_fig3a_e", plot_fig3a_e, envir = caller$envir)
  plot_fig3a_e(root, out, panel_names, png_preview)
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("grid")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
