# d | Prevalence-abundance scatter plots. The eight annotations per setting
# are selected in the CSV, with label positions independent of the data points.
panel_d <- function(dat) {
  tag(11,816,"d")
  for(k in seq_along(settings)) {
    z <- dat$d[dat$d$Setting==settings[k],]
    x <- leftx[1+(k-1)%%2]; y <- if(k<3) 803.5 else 1005.5
    top <- y+24.5; bot <- top+165
    xx <- function(p) x+3+p*(pw-9)/100
    lower <- log10(1.801e-9)
    yy <- function(v) bot-1.5-(bot-top-1.5)*(log10(pmax(v,1.801e-9))-lower)/(log10(1.3)-lower)
    strip(x,y,pw,24.5,k)
    core <- is_core(z)
    for(on in c(FALSE,TRUE)) {
      q <- z[core==on,]
      dot(xx(q$Prevalence_pct),yy(q$Mean_copies_per_cell),2.65,fade(arg_colours[q$ARG_class],if(on) .75 else .17))
    }
    ln(xx(70),top,xx(70),bot,"grey65",.8,"44")
    ln(x,yy(1e-5),x+pw,yy(1e-5),"grey65",.8,"44")
    lab <- z[!is.na(z$Label_order),]; lab <- lab[order(lab$Label_order),]
    lx <- x+.636*pw
    offsets <- c(8,19,30,41,111,124,136,149)
    if(k==3) offsets[5:8] <- c(108,123,139,151)
    for (i in seq_len(nrow(lab))) {
      ly <- top+offsets[i]
      labtext <- sub("ileS conferring","ileS\nconferring",lab$Label[i],fixed=TRUE)
      ln(lx+2,ly,xx(lab$Prevalence_pct[i])-2,yy(lab$Mean_copies_per_cell[i]),"grey48",.57)
      texts <- strsplit(labtext,"\n",fixed=TRUE)[[1]]
      txt(lx,ly+(seq_along(texts)-(1+length(texts))/2)*9.7,texts,9.4,1,face=3)
    }
    boxxy(x,top,x+pw,bot,edge=ink)
    if(k%%2==1) {
      ticks <- yy(10^c(0,-3,-6))
      ln(x-4,ticks,x,ticks)
      txt(x-7,ticks,expression(10^0,10^-3,10^-6),13.4,1)
    }
    if(k>2) {
      ticks <- seq(0,100,20)
      ln(xx(ticks),bot,xx(ticks),bot+4)
      txt(xx(ticks)+c(3,0,0,0,0,-5),bot+12,ticks,15)
    }
  }
  txt(32,997,"Mean abundance (copies/cell)",18.5,angle=90)
  txt(370,1227,"Prevalence (%)",19)
}

# e | Type arcs, setting membership, supplied tree geometry and UpSet counts.
panel_e <- function(dat) {
  tag(684,28,"e")
  d <- dat$e; tree <- dat$tree
  span <- ceiling(max(d$Plot_index)*4/3)
  xy <- function(index,r) {
    a <- pi/2 - 2*pi*(index-.5)/span
    cbind(1146+465*r*cos(a),415-465*r*sin(a))
  }
  sector <- function(lo,hi,r1,r2,fill) {
    idx <- seq(lo,hi,length.out=max(4,ceiling(hi-lo)+1))
    graphics::polygon(rbind(xy(idx,r2),xy(rev(idx),r1)),col=fill,border=NA)
  }
  for(i in seq_len(nrow(tree))) {
    graphics::lines(xy(seq(tree$Index_from[i],tree$Index_to[i],length.out=80),
                       seq(tree$Radius_from[i],tree$Radius_to[i],length.out=80)),
                    col="grey60",lwd=lw(.9))
  }
  type_log <- tapply(log10(d$Core_setting_mean_copies_per_cell),d$ARG_class,mean)
  height <- .015+.105*(type_log-min(type_log))/diff(range(type_log))
  for(cl in unique(d$ARG_class)) {
    block <- d[d$ARG_class==cl,]
    lim <- range(block$Plot_index)+c(-.5,.5)
    sector(lim[1],lim[2],.54,.615,arg_colours[cl])
    sector(lim[1],lim[2],.775,.775+height[cl],arg_colours[cl])
    p <- xy(mean(lim),.37)
    dot(p[1],p[2],7.6,arg_colours[cl])
    for(k in seq_along(settings)) {
      runs <- rle(block[[settings[k]]])
      ends <- cumsum(runs$lengths); starts <- c(1,head(ends,-1)+1)
      r1 <- .646+(4-k)*.031
      for(j in seq_along(ends)) {
        sector(block$Plot_index[starts[j]]-.5,block$Plot_index[ends[j]]+.5,
               r1,r1+.024,if(runs$values[j]==1) site_col[k] else "#ECECEC")
      }
    }
  }
  # Ordered by the number of shared settings, then the number of subtypes.
  mask <- apply(d[settings],1,paste0,collapse="")
  counts <- table(mask)
  tie_order <- c("1111","1110","0111","1011","1010","1100","0110","0011","1001","1000","0010","0001","0100")
  stopifnot(setequal(names(counts),tie_order))
  xpos <- seq(827,1191,length.out=length(counts))
  ypos <- seq(301,391,length.out=4)
  for(k in seq_along(settings)) {
    x <- c(711,718,713,726)[k]; y <- ypos[k]
    boxxy(x,y-11.5,814,y+11.5,site_col[k])
    txt(808,y,strip_names[k],14.75,1,if(k<3) "white" else ink,if(k<3) 2 else 1)
    txt(704,y,sum(d[[settings[k]]]),16.5,1)
  }
  for(i in seq_along(tie_order)) {
    key <- tie_order[i]; val <- as.numeric(counts[key])
    inc <- which(strsplit(key,"",fixed=TRUE)[[1]]=="1")
    x <- xpos[i]
    dot(rep(x,4),ypos,7.4,"#C6C6C6")
    if(length(inc)>1) ln(x,min(ypos[inc]),x,max(ypos[inc]),"black",2.0)
    dot(rep(x,length(inc)),ypos[inc],7.4,"black")
    fill <- if(length(inc)==1) site_col[inc] else grDevices::rgb(matrix(rowMeans(grDevices::col2rgb(site_col[inc])),nrow=1),maxColorValue=255)
    top <- 281-264*val/max(counts)
    boxxy(x-11.65,top,x+11.65,281,fill)
    if(i==1) txt(x,top+22,val,17.5,.5,"white",angle=90) else txt(x,top-11,val,17.5)
  }
}

# Display only the 23 classes present in e. Four lines keep the key close to its rings.
legend_e <- function(dat) {
  x0 <- 751; x1 <- 1549
  types <- sort(unique(dat$e$ARG_class),method="radix")
  stopifnot(length(types)==23L)
  labels <- ifelse(types=="Other peptide antibiotics","OPA",types)
  col <- (seq_along(types)-1)%/%4+1
  row <- (seq_along(types)-1)%%4+1
  size <- 14.9
  col_w <- as.numeric(tapply(wid(labels,size),col,max))+16
  space <- (x1-x0-sum(col_w))/5
  if(space<7) {
    size <- size*(x1-x0-35-96)/(sum(col_w)-96)
    col_w <- as.numeric(tapply(wid(labels,size),col,max))+16
    space <- (x1-x0-sum(col_w))/5
  }
  starts <- x0+c(0,cumsum(col_w+space)[1:5])
  txt(x0,798,"ARG types",18,0,face=2)
  for(i in seq_along(labels)) {
    x <- starts[col[i]]; y <- 830+(row[i]-1)*22.1
    dot(x+5.2,y,10.4,arg_colours[types[i]])
    txt(x+16,y,labels[i],size,0)
  }
}
