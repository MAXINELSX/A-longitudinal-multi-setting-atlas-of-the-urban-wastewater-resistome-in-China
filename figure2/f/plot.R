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

  d <- as.data.frame(readr::read_csv(file.path(figure_dir, "..", "input", "f/Fig2f.csv"), show_col_types = FALSE))
  tree <- readr::read_csv(file.path(figure_dir, "..", "input", "f/Fig2f_tree.csv"), show_col_types = FALSE)
  settings <- c("Hospital", "WWTP", "Community", "Wet market")
  site_col <- setNames(c("\u0023E06C75", "\u00234E79A7", "\u00236EC5C1", "\u0023E9C95B"), settings)
  colours <- c("Beta-lactam"="\u00237DA34D", Aminoglycoside="\u00234E79A7", Multidrug="\u00237E6BB5",
    MLS="\u002374C2B3", Tetracycline="\u0023E8D98F", Chloramphenicol="\u0023B5658D", Quinolone="\u00239A84D6",
    Trimethoprim="\u0023E39A9A", Polymyxin="\u002375C0C1", Vancomycin="\u0023AFC9A0", Rifamycin="\u0023A9C98A",
    Fosfomycin="\u0023B7E0E5", Sulfonamide="\u0023C8A24B", Mupirocin="\u00235F9EA0",
    "Pleuromutilin/Tiamulin"="\u0023E4CF62", "Antibacterial fatty acid"="\u00237FB8B5",
    Bacitracin="\u0023D6B97A", Bleomycin="\u0023E39B76", Defensin="\u0023B7D989", Florfenicol="\u0023AFC7E8",
    "Other peptide antibiotics"="\u00239FD58A", Streptothricin="\u00236DBDE3", Novobiocin="\u002372B77E")
  d <- d[order(d$Plot_index), ]
  types <- unique(d$ARG_class)
  stopifnot(all(types %in% names(colours)))

  span <- ceiling((max(d$Plot_index) * 4) / 3)
  xy <- function(index, r) {
    angle <- pi/2 - 2*pi*(index - .5)/span
    cbind(r*cos(angle), r*sin(angle))
  }
  sector <- function(start, end, inner, outer, fill) {
    i <- seq(start, end, length.out = max(4, ceiling(end-start)+1))
    graphics::polygon(rbind(xy(i, outer), xy(rev(i), inner)), col = fill, border = NA)
  }

  type_log <- tapply(log10(d$Core_setting_mean_copies_per_cell), d$ARG_class, mean)
  height <- .015 + .105 * (type_log - min(type_log))/diff(range(type_log))

  grDevices::cairo_pdf(file.path(figure_dir, "Fig2f.pdf"), width = 10, height = 7.6)
  graphics::layout(matrix(1:2, 2, 1), heights = c(6.1, 1.25))
  graphics::par(mar = c(0,0,0,0), xaxs = "i", yaxs = "i")
  graphics::plot.new()
  graphics::plot.window(c(-1.43, 1.01), c(-.98,.98), asp = 1)

  for (i in seq_len(nrow(tree))) {
    points_i <- seq(tree$Index_from[i], tree$Index_to[i], length.out = 80)
    radius_i <- seq(tree$Radius_from[i], tree$Radius_to[i], length.out = 80)
    graphics::lines(xy(points_i, radius_i), col = "grey62", lwd = 1)
  }
  for (type in types) {
    block <- d[d$ARG_class == type, ]
    lim <- range(block$Plot_index) + c(-.5,.5)
    sector(lim[1], lim[2], .525, .595, colours[type])
    sector(lim[1], lim[2], .775, .775+height[type], colours[type])
    graphics::points(xy(mean(lim), .37), pch = 16, col = colours[type], cex = .8)
    for (s in seq_along(settings)) {
      member <- block[[settings[s]]]
      runs <- rle(member)
      ends <- cumsum(runs$lengths)
      starts <- c(1, head(ends,-1)+1)
      inner <- .623 + (4-s)*.032
      for (k in seq_along(ends)) {
        fill <- if (runs$values[k] == 1) site_col[s] else "\u0023ECECEC"
        sector(block$Plot_index[starts[k]]-.5, block$Plot_index[ends[k]]+.5,
               inner, inner+.024, fill)
      }
    }
  }

  comb <- aggregate(list(n=rep(1, nrow(d))), d[settings], sum)
  comb <- comb[order(-rowSums(comb[settings]), -comb$n), ]
  x <- seq(-1.00, -.055, length.out = nrow(comb))
  y <- seq(.085, .33, length.out = 4)
  for (s in seq_along(settings)) {
    graphics::text(-1.07, y[s], paste(sum(d[[settings[s]]]), settings[s]), adj = 1, cex = .73)
    graphics::points(-1.038, y[s], pch = 15, col = site_col[s], cex = .9)
  }
  for (i in seq_len(nrow(comb))) {
    included <- which(as.integer(comb[i,settings]) == 1)
    graphics::points(rep(x[i],4), y, pch = 16, col = "grey87", cex = .55)
    graphics::segments(x[i], min(y[included]), x[i], max(y[included]), lwd = 1.4)
    graphics::points(rep(x[i],length(included)), y[included], pch = 16, cex = .57)
    colour <- if (length(included) == 1) site_col[included] else "grey55"
    top <- .39 + .47 * comb$n[i]/max(comb$n)
    graphics::rect(x[i]-.029, .39, x[i]+.029, top, border = NA, col = colour)
    graphics::text(x[i], top+.025, comb$n[i], cex = .72)
  }

  graphics::plot.new()
  graphics::plot.window(c(0,1), c(0,1))
  graphics::text(.025,.95,"ARG class", adj = 0, font = 2, cex = .82)
  labels <- sort(types)
  for (i in seq_along(labels)) {
    column <- (i-1) %% 5
    row <- (i-1) %/% 5
    left <- .03 + column * .194
    y <- .79 - row * .168
    graphics::points(left,y, pch = 16, col = colours[labels[i]], cex = .85)
    graphics::text(left+.013,y, labels[i], adj = 0, cex = .72)
  }
  invisible(dev.off())
})(), envir = base::new.env(parent = base::as.environment("package:stats")))
