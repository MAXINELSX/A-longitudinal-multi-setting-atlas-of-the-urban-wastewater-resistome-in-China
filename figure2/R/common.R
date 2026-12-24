# Figure 2, revised a-g. See ../README.md for inputs, units and provenance.
# All data are loaded from CSV. No pre-rendered artwork is used.
settings <- c("Hospital", "WWTP", "Community", "Wet market")
strip_names <- c("Hospital", "WWTP", "Community", "Wet Market")
site_col <- setNames(c("#E06C75","#4E79A7","#6EC5C1","#E9C95B"), settings)
arg_colours <- c(
      Aminoglycoside="#4E79A7", "Antibacterial fatty acid"="#7FB8B5", Bacitracin="#D6B97A",
      Bicyclomycin="#8BCB88", Bleomycin="#E39B76", Chloramphenicol="#B5658D",
      Defensin="#B7D989", Edeine="#8FB6E8", Factumycin="#D17C98", Florfenicol="#AFC7E8",
      Fosfomycin="#B7E0E5", "Fusidic acid"="#E6BAC4", MLS="#74C2B3", Multidrug="#7E6BB5",
      Mupirocin="#5F9EA0", Novobiocin="#72B77E", "Other peptide antibiotics"="#9FD58A",
      "Pleuromutilin/Tiamulin"="#E4CF62", Polymyxin="#75C0C1", Puromycin="#9DBDE0",
      Quinolone="#9A84D6", Rifamycin="#A9C98A", Streptothricin="#6DBDE3",
      Sulfonamide="#C8A24B", "Tetracenomycin C"="#D8BB92", Tetracycline="#E8D98F",
      Trimethoprim="#E39A9A", Tunicamycin="#9AA3A8", Vancomycin="#AFC9A0",
      "Beta-lactam"="#7DA34D", Unclassified="#BDBDBD")
arg_colours["Others"] <- "#D0D0D0"
# Each of f's groups is paired with one representative g series, in reading order.
series <- c("VIM"="VIM-1", "KPC"="KPC-2", "NDM"="NDM-1",
            "IMP"="IMP-1", "OXA-48"="OXA-48", "mcr"="mcr-3.1",
            "tet(X)"="tet(X3)", "van"="vanYM", "Linezolid"="optrA")
markers <- names(series)
genes <- unname(series)
months <- format(seq(as.Date("2024-11-01"), by="month", length.out=14), "%Y-%m")
cities <- c("SZ","GZ","XM","GY","HF","XA","CQ","ZB","HR","NJ","BJ","HK")
a_types <- c("MLS","Aminoglycoside","Tetracycline","Multidrug","Beta-lactam",
             "Sulfonamide","Polymyxin","Bacitracin","Chloramphenicol","Others")
is_core <- function(d) d$Prevalence_pct >= 70 & d$Mean_copies_per_cell >= 1e-5

read_fig2 <- function(root) {
  get_data <- function(panel, file="input.csv") {
    utils::read.csv(file.path(root,"input",panel,file), stringsAsFactors=FALSE, check.names=FALSE,
                    na.strings="NA", comment.char="", fileEncoding="UTF-8")
  }
  dat <- list(a=get_data("a"), b=get_data("b"), c=get_data("c"),
              b_labels=get_data("b","labels.csv"), c_labels=get_data("c","labels.csv"),
              d=get_data("d","Fig2d.csv"), e=get_data("e","Fig2e.csv"),
              tree=get_data("e","Fig2e_tree.csv"), f=get_data("f","Fig2f.csv"), g=get_data("g","Fig2g.csv"))
  dat$a$site[dat$a$site=="Wet Market"] <- "Wet market"
  names(dat$a)[names(dat$a)=="beta_lactam"] <- "Beta-lactam"
  dat$e <- dat$e[order(dat$e$Plot_index), ]
  dat$g <- dat$g[order(match(dat$g$Gene,genes),match(dat$g$Setting,settings),dat$g$YearMonth), ]
  validate_fig2(dat)
  dat
}

validate_fig2 <- function(dat) {
  # Cross-panel checks catch swapped input folders and incorrect denominators.
  with(dat, {
    stopifnot(nrow(a)==46L, !anyDuplicated(a[c("site","city")]), all(a$city %in% cities),
              all(a$site %in% settings), all(as.matrix(a[a_types])>=0),
              nrow(b)==2614L, nrow(c)==2614L, !anyDuplicated(b$Sample), !anyDuplicated(c$Sample),
              setequal(b$Sample,c$Sample), all(b$Setting==c$Setting[match(b$Sample,c$Sample)]),
              all(b$Richness>=0), all(c$Copies_per_cell>=0), all(b$Setting %in% settings))
    n <- setNames(as.integer(table(factor(b$Setting,settings))),settings)
    for (s in settings) {
      for (id in c("b","c")) {
        y <- dat[[id]][[3]][dat[[id]]$Setting==s]
        tab <- dat[[paste0(id,"_labels")]]
        lab <- tab[tab$Group==s,]
        stopifnot(nrow(lab)==1, lab$N==length(y), abs(mean(y)-lab$Mean)<1e-8)
      }
      ds <- d[d$Setting==s,]
      lab <- ds[!is.na(ds$Label_order),]
      stopifnot(nrow(lab)==8L, identical(sort(as.integer(lab$Label_order)),1:8), all(nzchar(lab$Label)))
      make_key <- function(z) paste(z$Subtype,z$ARG_class,sep="|")
      stopifnot(setequal(make_key(ds[is_core(ds),]), make_key(e[e[[s]]==1,])))
    }
    stopifnot(nrow(d)==10584L, all(d$ARG_class %in% names(arg_colours)), all(d$Mean_copies_per_cell>=0),
              all(d$Prevalence_pct>=0 & d$Prevalence_pct<=100), nrow(e)==639L, nrow(tree)==92L,
              !anyDuplicated(e$Plot_index), all(as.matrix(e[settings]) %in% 0:1),
              all(e$Core_setting_mean_copies_per_cell>0), length(unique(e$ARG_class))==23,
              sum(rowSums(e[settings])==4)==397L, all(colSums(e[settings])==c(565,517,544,434)),
              nrow(f)==36L, all(table(f$Setting,f$Marker_group)==1), setequal(f$Marker_group,markers),
              all(f$Total_samples==n[f$Setting]),all(abs(f$Detection_fraction-f$Detected_samples/f$Total_samples)<1e-12),
              nrow(g)==504L, all(g$N_samples>0), all(is.finite(g$Mean_copies_per_cell)), all(g$Mean_copies_per_cell>=0),
              setequal(g$Setting,settings),setequal(g$YearMonth,months),setequal(g$Gene,genes),
              all(table(g$Setting,g$Gene,g$YearMonth)==1L))
    for (gene in genes) {
      counts <- tapply(g$N_samples[g$Gene==gene], g$Setting[g$Gene==gene], sum)
      stopifnot(all(counts[settings]==n))
    }
  })
  invisible(TRUE)
}

# Keep the previous 8 units per mm. Extend the canvas on the right only.
u <- (180/25.4)*72/1440
font_scale <- function(size) size*u/10
lw <- function(weight) weight*u*96/72
ink <- "#101316"
txt <- function(x,y,label,size=15,align=.5,colour=ink,face=1,angle=0) {
  graphics::text(x,y,label,adj=c(align,.5),srt=angle,col=colour,cex=font_scale(size),font=face,xpd=NA)
}
wid <- function(label,size,face=1) graphics::strwidth(label,cex=font_scale(size),font=face,units="user")
ln <- function(x,y,X,Y,colour=ink,weight=.9,style=1) {
  graphics::segments(x,y,X,Y,col=colour,lwd=lw(weight),lty=style,lend="butt")
}
boxxy <- function(x,y,X,Y,fill=NA,edge=NA,weight=1)
  graphics::rect(x,y,X,Y,col=fill,border=edge,lwd=lw(weight),ljoin="mitre")
dot <- function(x,y,diam,colour)
  graphics::points(x,y,pch=16,cex=font_scale(diam/.48),col=colour)
fade <- function(col,alpha) grDevices::adjustcolor(col,alpha.f=alpha)
tag <- function(x,y,t) txt(x,y,t,34,0,"#0A0A0A",2)
strip <- function(x,y,w,h,k) {
  boxxy(x,y,x+w,y+h,site_col[k])
  txt(x+w/2,y+h/2,strip_names[k],17,.5,if(k<3) "white" else "#132935",2)
}
# A two-part italic label keeps the subscript editable and correctly aligned.
bla <- function(x,y,s,size=18) {
  a <- wid("bla",size,3); b <- wid(s,.71*size,3)
  x <- x-(a+b)/2
  txt(x,y,"bla",size,0,ink,3)
  txt(x+a+.3,y+.27*size,s,.71*size,0,ink,3)
}
leftx <- c(94,375.5)
pw <- 270.5
