# Extended Data Fig. 5. The archived figure_counts.tsv already contains
# the 32 paired records and the matrices for panels b, c and d.
# The former fifth panel belongs to main Fig. 4e, not this figure.
local({
arg <- grep("^--file=", commandArgs(), value = TRUE)
folder <- if (length(arg)) dirname(sub("^--file=", "", arg[1])) else getwd()
for (frame in sys.frames()) {
  if (!is.null(frame$ofile) && file.exists(frame$ofile)) folder <- dirname(frame$ofile)
}
if (!file.exists(file.path(folder, "figure_counts.tsv"))) folder <- getwd()
dat <- read.delim(file.path(folder, "figure_counts.tsv"), check.names = FALSE,
                  stringsAsFactors = FALSE, na.strings = "")

city_cex <- 1.65
site_col <- c("Community" = "#6EC5C1", "Hospital" = "#E06C75",
              "Wet market" = "#E9C95B", "WWTP" = "#4E79A7")
sites <- names(site_col)
pink <- "#FAD2DA"
ink <- "#23363C"
muted <- "#3D5760"
grid_col <- "#D5E0E2"
j_col <- colorRampPalette(c("#E7F0E8", "#B4DDD1", "#73B7B7", "#387F93", "#194B64"))(101)

paired <- subset(dat, panel == "a")
cohort <- subset(dat, panel == "b")
water <- subset(dat, panel == "c")
clinical <- subset(dat, panel == "d")
diag_water <- water[water$row_city == water$column_city, ]
ww <- diag_water$row_city
cl <- clinical$row_city[clinical$row_city == clinical$column_city]
settings <- as.matrix(diag_water[, sites])
rownames(settings) <- ww
paired_ww <- ww[ww %in% paired$column_city]

count_matrix <- function(rows, row_codes, column_codes, symmetric = FALSE) {
  m <- matrix(NA_integer_, length(row_codes), length(column_codes), dimnames = list(row_codes, column_codes))
  ij <- cbind(match(rows$row_city, row_codes), match(rows$column_city, column_codes))
  stopifnot(!anyNA(ij), !anyDuplicated(rows[c("row_city", "column_city")]))
  m[ij] <- rows$count
  if (symmetric) m[upper.tri(m)] <- t(m)[upper.tri(m)]
  stopifnot(!anyNA(m))
  m
}
b_counts <- count_matrix(cohort, cl, ww)
c_counts <- count_matrix(water, ww, ww, symmetric = TRUE)
d_counts <- count_matrix(clinical, cl, cl, symmetric = TRUE)

ring <- function(x, y, counts, side = 0, outer = 21.125, inner = 11.75, horizontal = FALSE) {
  share <- counts / sum(counts)
  direction <- if (side == 0) 1 else side
  span_total <- if (side == 0) 2*pi else pi
  edges <- span_total * c(0, cumsum(share))
  active <- which(counts > 0)
  radius <- (outer + inner) / 2
  for (k in active) {
    span <- edges[k+1] - edges[k]
    arc <- seq(edges[k], edges[k+1], length.out = max(7, ceiling(35*span)))
    polygon(x + direction*c(outer*sin(arc), inner*sin(rev(arc))),
            y + c(outer*cos(arc), inner*cos(rev(arc))), col = site_col[k], border = NA)
  }
  for (k in active) {
    span <- edges[k+1] - edges[k]
    mid <- if (side == 0 && length(active) == 1) 0 else edges[k] + span/2
    label <- as.character(counts[k])
    if (horizontal) {
      size <- .86
      angle <- 0
    } else {
      chord <- 2*radius*sin(min(span, pi)/2)
      w <- strwidth(label)
      h <- strheight(label)
      cap <- if (side == 0) .86 else .66
      along <- min(cap, .91*chord/w, .88*(outer-inner)/h)
      across <- min(cap, .88*(outer-inner)/w, .84*chord/h)
      radial <- along < .86*across
      size <- if (radial) across else along
      angle <- -direction*mid*180/pi + if (radial) 90 else 0
    }
    text(x + direction*radius*sin(mid), y + radius*cos(mid), label,
         cex = size, srt = (angle+90) %% 180 - 90,
         col = if (sites[k] == "WWTP") "white" else "#182E35")
  }
}

ellipse <- function(x, y, j, radius = 10.4) {
  if (j == 1) {
    segments(x-radius, y-radius, x+radius, y+radius, col = j_col[101], lwd = 1.5)
  } else {
    a <- seq(0, 2*pi, length.out = 81)
    polygon(x + radius*cos(a), y + radius*(j*cos(a) + sqrt(1-j^2)*sin(a)),
            col = j_col[1L+round(100*j)], border = "#477783", lwd = .6)
  }
}

city_grid <- function(left, top, dx, dy, rows, cols) {
  xs <- setNames(left + (seq_along(cols)-.5)*dx, cols)
  ys <- setNames(top - (seq_along(rows)-.5)*dy, rows)
  bottom <- top - length(rows)*dy
  right <- left + length(cols)*dx
  both <- intersect(rows, cols)
  rect(xs[both]-dx/2, ys[both]-dy/2, xs[both]+dx/2, ys[both]+dy/2, col = pink, border = NA)
  segments(left+(0:length(cols))*dx, bottom, left+(0:length(cols))*dx, top, col = grid_col, lwd = .66)
  segments(left, top-(0:length(rows))*dy, right, top-(0:length(rows))*dy, col = grid_col, lwd = .66)
  text(xs, top+16.5, cols, cex = city_cex, font = 2, col = ink)
  text(left-7, ys, rows, adj = 1, cex = city_cex, font = 2, col = ink)
  list(x = xs, y = ys)
}


cross_source_panel <- function(letter, left, dx, cols) {
  text(left - 46, 1074, letter, adj = 0, font = 2, cex = 2.4, col = ink)
  text(left + dx * length(cols)/2, 1098, "Wastewater city", font = 2, cex = 1.55, col = ink)
  g <- city_grid(left, 1055, dx, 47, cl, cols)
  for (a in cl) for (b in cols) {
    x <- g$x[[b]]
    y <- g$y[[a]]
    if (letter == "a") {
      p <- paired[paired$row_city == a & paired$column_city == b, , drop = FALSE]
      if (!nrow(p)) {
        text(x, y, "\u2013", cex = 1.1, col = muted)
        next
      }
      counts <- as.numeric(unlist(p[sites], use.names = FALSE))
      value <- paste0(p$count, "/", sum(counts))
      ring(x, y, counts, inner = 13.30, horizontal = TRUE)
    } else {
      value <- as.character(b_counts[a,b])
      ring(x, y, settings[b, ])
    }
    text(x, y, value, font = 2, col = ink,
         cex = min(1.26, (if (letter == "a") 24 else 21) / strwidth(value, font = 2)))
  }
}

within_source_panel <- function(letter, left, m) {
  codes <- rownames(m)
  text(left - 46, 501, letter, adj = 0, font = 2, cex = 2.4, col = ink)
  spacing <- 462 / length(codes)
  g <- city_grid(left, 482, spacing, spacing, codes, codes)
  text(g$x, g$y, diag(m), font = 2, cex = 1.2, col = ink)
  for (i in seq_along(codes)) for (j in seq_len(i-1L)) {
    shared <- m[i,j]
    similarity <- shared / (m[i,i] + m[j,j] - shared)
    ellipse(g$x[i], g$y[j] + .12*spacing, similarity, radius = .27*spacing)
    text(g$x[i], g$y[j] - .285*spacing, sprintf("%.2f", similarity), cex = .91, col = muted)
    if (letter == "c") {
      ring(g$x[j] - .34, g$y[i], settings[codes[i], ], -1, 17.71, 9.51)
      ring(g$x[j] + .34, g$y[i], settings[codes[j], ],  1, 17.71, 9.51)
    }
    text(g$x[j], g$y[i], shared, font = 2, col = ink, cex = if (letter == "c") 1.02 else 1.2)
  }
}

draw_key <- function() {
  title <- function(y, label) text(1066, y, label, adj = 0, font = 2, cex = 1.25, col = ink)
  title(475, "Wastewater settings")
  y <- c(447,424,401,378,348)
  rect(1066, y-5.6, 1077.2, y+5.6, col = c(unname(site_col),pink), border = NA)
  text(1085, y, c(sites, "Same city"), adj = 0, col = ink, cex = 1.14)
  segments(1066, c(327,232), 1208, c(327,232), col = grid_col)
  title(305, "Ring counts")
  text(1066, c(280,256), c("a","b, c"), adj = 0, font = 2, cex = 1.12, col = ink)
  text(1092, c(280,256), c("Candidate pairs","Wastewater samples"),
       adj = 0, cex = 1.09, col = muted)
  title(210, "Panels c, d")
  text(1066, c(184,80), c("Upper triangle","Lower triangle"),
       adj = 0, font = 2, cex = 1.14, col = ink)
  text(1066, c(167,62), c("Jaccard similarity","Shared subtypes"),
       adj = 0, cex = 1.14, col = muted)
  for (k in 0:2) {
    x <- 1080 + 56*k
    ellipse(x, 135, k/2, 8)
    text(x, 116, c("0","0.5","1")[k+1], col = ink, cex = 1.1)
  }
}

draw_figure <- function() {
  par(mar = rep(0,4), xaxs = "i", yaxs = "i", family = "sans")
  plot.new()
  plot.window(c(0,1228), c(0,1122), asp = 1)
  cross_source_panel("a", 66, 77, paired_ww)
  cross_source_panel("b", 584, 52, ww)
  text(21, 796.5, "Clinical city", srt = 90, font = 2, cex = 1.55, col = ink)
  within_source_panel("c", 66, c_counts)
  within_source_panel("d", 584, d_counts)
  draw_key()
}

pdf(file.path(folder, "city_figure_abcd.pdf"), width = 1228/72, height = 1122/72,
    pointsize = 10, bg = "white", useDingbats = FALSE)
tryCatch(draw_figure(), finally = invisible(dev.off()))
png_options <- list(filename = file.path(folder, "city_figure_abcd.png"),
                    width = 3684, height = 3366, units = "px", res = 216,
                    bg = "white", pointsize = 10)
if (capabilities("cairo")) png_options$type <- "cairo"
do.call(png, png_options)
tryCatch(draw_figure(), finally = invisible(dev.off()))
})
