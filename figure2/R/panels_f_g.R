# f | The marker groups follow the nine panels in g, read across each row.
panel_f <- function(dat,vertical=FALSE) {
  tag(11,1260,"f")
  ramp <- grDevices::colorRamp(c("#F7FBFF","#D6E6F2","#4E79A7","#F3C6CC","#E06C75"))
  colour <- function(v) grDevices::rgb(ramp(v),maxColorValue=255)
  labels <- c("vim","kpc","NDM","imp","OXA-48","mcr","tetX","van","linezolid")
  x <- if(vertical) 105 else 94
  y <- 1280
  w <- if(vertical) 426 else 646-x
  h <- if(vertical) 257 else 180
  nr <- if(vertical) 9 else 4
  nc <- if(vertical) 4 else 9
  boxxy(x,y,x+w,y+h,edge=ink)
  theta <- seq(0,2*pi,length.out=121)
  for(j in seq_along(markers)) {
    z <- dat$f[dat$f$Marker_group==markers[j],]
    for(k in seq_along(settings)) {
      xx <- x+((if(vertical) k else j)-.5)*w/nc
      yy <- y+((if(vertical) j else k)-.5)*h/nr
      if(k==1) {
        tx <- if(vertical) x-40 else xx
        ty <- if(vertical) yy else y-19
        if(j<=5L) bla(tx,ty,labels[j],if(j==5 && !vertical) 14.5 else 16.5)
        else txt(tx,ty,labels[j],16,face=3)
      }
      if(j==1) {
        if(vertical) txt(xx,y-18,strip_names[k],15.7)
        else txt(x-8,yy,strip_names[k],15.2,1)
      }
      q <- z$Detection_fraction[z$Setting==settings[k]]
      r <- (10+14.8*sqrt(q))*if(vertical) .506 else .79
      graphics::polygon(xx+r*cos(theta),yy+r*sin(theta),col=colour(q),border="grey86",lwd=lw(.65))
      num <- if(q>0 && q<.05) "<0.1" else sprintf("%.1f",q)
      txt(xx,yy,num,if(vertical) 14.0 else if(q<.05) 18.3 else 19.5,colour="black")
    }
  }
  ticks <- c(0,.25,.5,.75,1); tick_text <- c("0","0.25","0.50","0.75","1")
  v <- seq(0,1,length.out=257)
  if(vertical) {
    scale_y <- function(p) y+h-h*p
    boxxy(553,scale_y(v[-257]),570,scale_y(v[-1])-.15,colour(v[-257]))
    boxxy(553,y,570,y+h,edge=ink,weight=.8)
    ln(570,scale_y(ticks),575,scale_y(ticks))
    txt(578,scale_y(ticks),tick_text,14.5,0)
    txt(633,y+h/2,"Detection fraction",16.8,angle=90)
  } else {
    txt(x,1505,"Detection fraction",17,0)
    scale_x <- function(p) 260+(646-260)*p
    boxxy(scale_x(v[-257]),1498,scale_x(v[-1])+.15,1512,colour(v[-257]))
    boxxy(scale_x(0),1498,scale_x(1),1512,edge=ink,weight=.8)
    ln(scale_x(ticks),1512,scale_x(ticks),1517)
    txt(scale_x(ticks),1535,tick_text,15.6)
  }
}

# g | Graphic interpolation only. The CSV contains observations at integer months.
# For OXA-48 keep each segment within its endpoints using monotone Hermite slopes.
monthly_curve <- function(y,shape_preserving=FALSE) {
  n <- length(y); x <- seq_len(n)
  grid <- sort(unique(c(seq(1,n,length.out=200),x)))
  if (!shape_preserving) {
    z <- stats::spline(x,y,xout=grid,method="fmm")
    z$y <- pmax(z$y,0)
    return(z)
  }
  delta <- diff(y)
  slope <- numeric(n)
  for(j in 2:(n-1)) if(delta[j-1]*delta[j]>0)
    slope[j] <- 2*delta[j-1]*delta[j]/(delta[j-1]+delta[j])
  end_slope <- function(a,b) {
    z <- (3*a-b)/2
    if(sign(z)!=sign(a)) return(0)
    if(sign(a)!=sign(b) && abs(z)>3*abs(a)) return(3*a)
    z
  }
  slope[1] <- end_slope(delta[1],delta[2])
  slope[n] <- end_slope(delta[n-1],delta[n-2])
  value <- stats::splinefunH(x,y,slope)(grid)
  stopifnot(min(value)> -1e-14)
  list(x=grid,y=pmax(0,value))
}

# A single factor of 1,000 is applied for display only. All three facets
# in a row have identical tick locations and a common zero baseline.
panel_g <- function(dat) {
  tag(684,930,"g")
  ticks <- list(seq(0,8,2),seq(0,4,1),seq(0,50,10))
  labels <- c("vim-1","kpc-2","NDM-1","imp-1","OXA-48","mcr-3.1","tet(X3)","vanYM","optrA")
  left <- 751; right <- 1549; gap <- 18
  w <- (right-left-2*gap)/3
  h <- 142
  for(i in seq_along(genes)) {
    row <- (i-1)%/%3+1; column <- (i-1)%%3+1
    x <- left+(column-1)*(w+gap)
    top <- 942+(row-1)*188; bot <- top+h
    z <- dat$g[dat$g$Gene==genes[i],]
    curves <- lapply(settings,function(s) {
      obs <- z[z$Setting==s,]
      stopifnot(identical(obs$YearMonth,months))
      a <- monthly_curve(obs$Mean_copies_per_cell,genes[i]=="OXA-48")
      stopifnot(max(abs(a$y[match(1:14,a$x)]-obs$Mean_copies_per_cell)) < 1e-12)
      a$y <- 1000*a$y
      a
    })
    axis <- ticks[[row]]
    ymax <- max(axis)
    stopifnot(all(vapply(curves,function(a) all(a$y>=0 & a$y<=ymax),logical(1))))
    yy <- function(v) bot-1.9-(h-4)*v/ymax
    xx <- function(t) x+2.4+(w-4.8)*(t-1)/13
    for(k in seq_along(settings)) {
      a <- curves[[k]]
      graphics::polygon(xx(c(1,a$x,14)),yy(c(0,a$y,0)),border=NA,col=fade(site_col[k],.105))
    }
    for(k in seq_along(settings)) {
      a <- curves[[k]]
      graphics::lines(xx(a$x),yy(a$y),lwd=lw(2.35),col=fade(site_col[k],.92),lend="round")
    }
    boxxy(x,top,x+w,bot,edge=ink,weight=1)
    if(i<=5) bla(x+w/2,top-20,labels[i],19.5)
    else txt(x+w/2,top-18,labels[i],19.5,face=3)
    p <- yy(axis)
    ln(x-3.7,p,x,p)
    if(column==1L) txt(x-7.4,p,axis,15.7,1)
    ln(xx(1:14),bot,xx(1:14),bot+3.8)
    if(row==3L) {
      txt(xx(1:14),bot+21,c("Nov","Dec",month.abb),13.7,angle=90)
      txt(x,bot+45,"2024",15,0)
      txt(x+w,bot+45,"2025",15,1)
    }
  }
  txt(688,1201,expression(paste("Mean abundance (",10^{-3}," copies/cell)")),18.6,angle=90)
  txt(left,1535,"Setting",18,0,face=2)
  for(k in seq_along(settings)) {
    x <- c(892,1067,1229,1428)[k]
    boxxy(x,1526,x+21,1544,fade(site_col[k],.105))
    ln(x,1535,x+21,1535,site_col[k],2.6)
    dot(x+10.5,1535,5,site_col[k])
    txt(x+29,1535,strip_names[k],16.6,0)
  }
}
