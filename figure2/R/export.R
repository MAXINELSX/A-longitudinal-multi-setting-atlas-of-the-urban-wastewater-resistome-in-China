# Full plate and standalone panel entry points all call the same drawing functions.
render_fig2 <- function(root,panels="all",full_range=FALSE,make_png=FALSE,vertical_f=FALSE) {
  dat <- read_fig2(root)
  bounds <- list(all=c(0,0,1567,1557),a=c(0,2,660,506),b=c(0,492,386,800),
                 c=c(320,492,715,800),d=c(0,785,661,1245),e=c(666,0,1567,915),
                 f=c(0,1238,663,1557),g=c(665,898,1567,1557))
  if (any(!panels %in% names(bounds))) stop("Panel must be all or a letter a-g.")
  draw_one <- function(id,format) {
    single <- id!="all"
    region <- bounds[[id]]
    w <- (region[3]-region[1])*u/72
    h <- (region[4]-region[2])*u/72
    dest <- if(single) file.path(root,id) else root
    base <- paste0("Fig2",if(single) id else "a-g",if(vertical_f && id %in% c("all","f")) "_vertical_f" else "",if(full_range && id %in% c("c","all")) "_full_range" else "")
    destfile <- file.path(dest,paste0(base,".",format))
    if(format=="pdf") {
      if(capabilities("cairo")) {
        grDevices::cairo_pdf(destfile,width=w,height=h,pointsize=10,family="sans",bg="white",fallback_resolution=600)
      } else {
        grDevices::pdf(destfile,width=w,height=h,paper="special",pointsize=10,family="Helvetica",
                       useDingbats=FALSE,bg="white",title="Figure 2")
      }
    } else {
      grDevices::png(destfile,width=w,height=h,units="in",res=420,bg="white",pointsize=10,
                     type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
    }
    on.exit(grDevices::dev.off(),add=TRUE)
    graphics::par(mar=c(0,0,0,0),xaxs="i",yaxs="i",xpd=NA,ps=10,cex=1)
    graphics::plot.new()
    # Cairo truncates the page width to whole device units. Preserve the
    # previous x scale so extending the right edge leaves the left panels fixed.
    if(!single && capabilities("cairo")) {
      resolution <- if(format=="pdf") 72 else 420
      old_width <- floor(1440*u*resolution/72)
      new_width <- round(grDevices::dev.size("in")[1]*resolution)
      region[3] <- 1440*new_width/old_width
    }
    graphics::plot.window(region[c(1,3)],region[c(4,2)])
    if(!single || id=="a") panel_a(dat)
    for(cl in c("b","c")) if(!single || id==cl) panel_cloud(dat,cl,full_range)
    if(!single || id=="d") panel_d(dat)
    if(!single || id=="e") panel_e(dat)
    if(!single || id=="f") panel_f(dat,vertical_f)
    if(!single || id=="g") panel_g(dat)
    if(!single || id=="e") legend_e(dat)
    message("Wrote ",basename(destfile))
    invisible(destfile)
  }
  for(id in panels) {
    draw_one(id,"pdf")
    if(make_png) draw_one(id,"png")
  }
  invisible(TRUE)
}
