# a | Mean abundance by city and setting
panel_a <- function(dat) {
  tag(11,28,"a")
  for (k in seq_along(settings)) {
    x <- leftx[1+(k-1)%%2]; y <- if(k<3) 17 else 220
    w <- pw; top <- y+26.5; bottom <- top+164
    strip(x,y,w,26.5,k)
    z <- subset(dat$a,site==settings[k])
    z <- z[order(match(z$city,cities)),]
    step <- w/(nrow(z)+.2); xx <- x+step*(seq_len(nrow(z))-.4)
    yy <- function(v) bottom-7-v*28.65
    prev <- rep(0,nrow(z))
    for (cl in rev(a_types)) {
      nextval <- prev+z[[cl]]
      boxxy(xx-.392*step,yy(prev),xx+.392*step,yy(nextval),arg_colours[cl])
      prev <- nextval
    }
    boxxy(x,top,x+w,bottom,edge=ink)
    if (k%%2==1) {
      ln(x-4,yy(0:5),x,yy(0:5))
      txt(x-7,yy(0:5),0:5,15,1)
    }
    if(k>=3) {
      ln(xx,bottom,xx,bottom+3)
      txt(xx+2,bottom+6,z$city,15,1,angle=55)
    }
  }
  txt(32,214,"Mean abundance (copies/cell)",19,angle=90)
  txt(94,453,"ARG types",17,0,face=2)
  for(i in seq_along(a_types)) {
    xx <- c(99,204,331,439,564)[1+(i-1)%%5]
    yy <- 472+19*((i-1)%/%5)
    dot(xx,yy,9.5,arg_colours[a_types[i]])
    txt(xx+10,yy,a_types[i],12.5,0)
  }
}

# b, c | Sample points, box plot and half-density. Letters come from labels.csv.
panel_cloud <- function(dat,id,full_range=FALSE) {
  d <- dat[[id]]; lab <- dat[[paste0(id,"_labels")]]
  right <- id=="c"
  x <- leftx[1+right]; top <- 528; bot <- 740; w <- pw
  values <- d[[3]]
  ymax <- if(!right) 1400 else if(full_range) 16 else 10
  breaks <- if(!right) c(0,500,1000) else if(full_range) seq(0,16,4) else seq(0,10,2)
  yy <- function(v) bot-(bot-top)*v/ymax
  tag(if(right) x-1 else 11,512,id)
  df <- lapply(settings,function(s) values[d$Setting==s])
  curves <- lapply(df,stats::density,from=0,to=ymax,n=512)
  peak <- max(vapply(curves,function(z) max(z$y),numeric(1)))
  for(k in seq_along(settings)) {
    v <- df[[k]]; cc <- site_col[k]; xx <- x+20+(k-1)*(w-48)/3
    dens <- curves[[k]]
    graphics::polygon(c(xx,xx+15*dens$y/peak,xx),yy(c(0,dens$x,ymax)),border=NA,col=fade(cc,.84))
    # Fixed, deterministic jitter. The viewing window never filters the summaries.
    jitter <- (seq_along(v)*.61803398875)%%1
    show <- v<=ymax
    dot(xx-8+4*jitter[show],yy(v[show]),1.33,fade(cc,.19))
    qs <- stats::quantile(v,c(.25,.50,.75),names=FALSE)
    whiskers <- range(v[v>=qs[1]-1.5*diff(qs[c(1,3)]) & v<=qs[3]+1.5*diff(qs[c(1,3)])])
    ln(xx,yy(whiskers[1]),xx,yy(whiskers[2]),cc,1.3)
    boxxy(xx-2.7,yy(qs[1]),xx+2.7,yy(qs[3]),"white",cc,1.2)
    ln(xx-2.7,yy(qs[2]),xx+2.7,yy(qs[2]),cc,1.45)
    txt(xx+3,top+10,lab$Letter[match(settings[k],lab$Group)],14.5,.5,cc)
    txt(xx+3,top+28,sprintf(if(right) "%.2f" else "%.1f",mean(v)),14,.5,cc)
    ln(xx,bot,xx,bot+4)
    txt(xx+6,bot+11,strip_names[k],14.8,1,angle=22)
  }
  boxxy(x,top,x+w,bot,edge=ink)
  side <- if(right) x+w else x; mult <- if(right) 1 else -1
  ln(side,yy(breaks),side+4*mult,yy(breaks))
  txt(side+7*mult,yy(breaks),breaks,15,as.numeric(!right))
  txt(if(right) 688 else 32,634,if(right) "Copies per cell" else "Richness",19,angle=if(right) 270 else 90)
}
