arg <- grep("^--file=", commandArgs(), value = TRUE)
folder <- if (length(arg)) dirname(sub("^--file=", "", arg[1])) else getwd()
for (frame in sys.frames()) {
  if (!is.null(frame$ofile) && file.exists(frame$ofile)) folder <- dirname(frame$ofile)
}
if (!file.exists(file.path(folder, "figure_counts.tsv"))) folder <- getwd()
dat <- read.delim(file.path(folder, "figure_counts.tsv"), check.names = FALSE,
                  stringsAsFactors = FALSE, na.strings = "")

city_cex <- 1.55
site_col <- c("Community" = "#6EC5C1", "Hospital" = "#E06C75",
              "Wet market" = "#E9C95B", "WWTP" = "#4E79A7")
sites <- names(site_col)
pink <- "#F6A6B2"
ink <- "#23363C"
muted <- "#425C64"
grid_col <- "#D9E2E3"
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

comparison <- expand.grid(comparator = cl, target = cl, stringsAsFactors = FALSE)
comparison <- comparison[comparison$target != comparison$comparator, ]
ij <- cbind(comparison$target, comparison$comparator)
denom <- diag(d_counts)[comparison$target]
comparison$water <- 100 * b_counts[ij] / denom
comparison$clinical <- 100 * d_counts[ij] / denom

ring <- function(x, y, counts, side = 0, outer = .54, inner = .30, horizontal = FALSE) {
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
      size <- .74
      angle <- 0
    } else {
      chord <- 2*radius*sin(min(span, pi)/2)
      w <- strwidth(label)
      h <- strheight(label)
      cap <- if (side == 0) .72 else .58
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

ellipse <- function(x, y, j, radius = .27) {
  if (j == 1) {
    segments(x-radius, y-radius, x+radius, y+radius, col = j_col[101], lwd = 1.5)
  } else {
    a <- seq(0, 2*pi, length.out = 81)
    polygon(x + radius*cos(a), y + radius*(j*cos(a) + sqrt(1-j^2)*sin(a)),
            col = j_col[1L+round(100*j)], border = "#477783", lwd = .6)
  }
}

heading <- function(x, y, letter) {
  text(x, y, letter, adj = 0, cex = 1.95, font = 2, col = ink)
}

city_grid <- function(left, top, dx, dy, rows, cols) {
  xs <- setNames(left + (seq_along(cols)-.5)*dx, cols)
  ys <- setNames(top - (seq_along(rows)-.5)*dy, rows)
  bottom <- top - length(rows)*dy
  right <- left + length(cols)*dx
  both <- intersect(rows, cols)
  rect(xs[both]-dx/2, ys[both]-dy/2, xs[both]+dx/2, ys[both]+dy/2, col = pink, border = NA)
  segments(left+(0:length(cols))*dx, bottom, left+(0:length(cols))*dx, top, col = grid_col, lwd = .5)
  segments(left, top-(0:length(rows))*dy, right, top-(0:length(rows))*dy, col = grid_col, lwd = .5)
  text(xs, top+.43, cols, cex = city_cex, font = 2, col = ink)
  text(left-.16, ys, rows, adj = 1, cex = city_cex, font = 2, col = ink)
  list(x = xs, y = ys)
}

cross_source_panel <- function(letter, left, dx, cols) {
  top <- 29.63
  heading(left-.04, 30.76, letter)
  text(left + dx*length(cols)/2, top+1.13, "Wastewater city", font = 2, cex = 1.25, col = ink)
  g <- city_grid(left, top, dx, 1.18, cl, cols)
  for (a in cl) for (b in cols) {
    x <- g$x[[b]]
    y <- g$y[[a]]
    if (letter == "a") {
      p <- paired[paired$row_city == a & paired$column_city == b, , drop = FALSE]
      if (!nrow(p)) {
        text(x, y, "\u2013", cex = .95, col = muted)
        next
      }
      counts <- as.numeric(unlist(p[sites], use.names = FALSE))
      value <- paste0(p$count, "/", sum(counts))
      ring(x, y, counts, inner = .34, horizontal = TRUE)
    } else {
      value <- as.character(b_counts[a, b])
      ring(x, y, settings[b, ])
    }
    centre_width <- if (letter == "a") .62 else .54
    text(x, y, value, font = 2, col = ink, cex = min(1.05, centre_width/strwidth(value, font = 2)))
  }
}

within_source_panel <- function(letter, left, m) {
  codes <- rownames(m)
  heading(left-.04, 15.65, letter)
  g <- city_grid(left, 14.35, 1, 1, codes, codes)
  text(g$x, g$y, diag(m), font = 2, cex = 1.03, col = ink)
  for (i in seq_along(codes)) for (j in seq_len(i-1L)) {
    shared <- m[i, j]
    similarity <- shared / (m[i, i] + m[j, j] - shared)
    ellipse(g$x[i], g$y[j]+.12, similarity)
    text(g$x[i], g$y[j]-.27, sprintf("%.2f", similarity), cex = .77, col = muted)
    if (letter == "c") {
      ring(g$x[j]-.009, g$y[i], settings[codes[i], ], -1, .46, .247)
      ring(g$x[j]+.009, g$y[i], settings[codes[j], ],  1, .46, .247)
    }
    text(g$x[j], g$y[i], shared, font = 2, col = ink, cex = if (letter == "c") .91 else 1.01)
  }
}

coverage_panel <- function() {
  heading(26.48, 15.65, "e")
  left <- 27.79
  right <- 32.42
  bottom <- 4.42
  top <- 14.35
  X <- function(x) left + (x-.58) * (right-left)/1.84
  Y <- function(y) bottom + (y-30) * (top-bottom)/84.7
  values <- list(comparison$water, comparison$clinical)
  fills <- c("#6EC5C1", "#E06C75")
  outlines <- c("#307F7D", "#AE4D58")
  set.seed(2614)
  jitter <- runif(nrow(comparison), -.046, .046)
  segments(X(.85+jitter), Y(values[[1]]), X(1.85+jitter), Y(values[[2]]),
           col = adjustcolor("#78858B", .24), lwd = .48)
  for (k in 1:2) {
    v <- values[[k]]
    bw <- bw.nrd0(v)
    cloud <- density(v, bw = bw, from = max(30, min(v)-2.5*bw), to = min(100, max(v)+2.5*bw), n = 360)
    xx <- X(c(k, k+.285*cloud$y/max(cloud$y), k))
    yy <- Y(c(cloud$x[1], cloud$x, tail(cloud$x, 1)))
    polygon(xx, yy, col = "white", border = NA)
    polygon(xx, yy, col = adjustcolor(fills[k], .82), border = NA)
    points(X(k-.15+jitter), Y(v), pch = 21, cex = .42, bg = adjustcolor(fills[k], .78),
           col = "white", lwd = .32)
    q <- as.numeric(quantile(v, c(.25,.5,.75)))
    iqr <- q[3]-q[1]
    w <- range(v[v >= q[1]-1.5*iqr & v <= q[3]+1.5*iqr])
    segments(X(k), Y(w[1]), X(k), Y(w[2]), col = outlines[k], lwd = .95)
    rect(X(k-.041), Y(q[1]), X(k+.041), Y(q[3]), col = "white", border = outlines[k], lwd = .95)
    segments(X(k-.041), Y(q[2]), X(k+.041), Y(q[2]), col = outlines[k], lwd = 1.25)
    text(X(k), Y(103), sprintf("%.1f%%", q[2]), col = outlines[k], cex = 1.03)

    text(X(k), Y(110), c("a","b")[k], col = outlines[k], cex = 1.28)
  }
  rect(left, bottom, right, top, border = ink, lwd = 1)
  ticks <- seq(30,100,10)
  segments(left-.1, Y(ticks), left, Y(ticks), col = ink)
  text(left-.17, Y(ticks), ticks, adj = 1, cex = .86, col = ink)
  text(left-1.07, (bottom+top)/2, "Clinical ARG subtype coverage (%)", srt = 90, cex = 1.00, col = ink)
  for (k in 1:2) {
    segments(X(k), bottom, X(k), bottom-.1, col = ink)
    text(X(k), bottom-.2, c("Wastewater","Clinical isolates")[k], adj = c(1,1),
         srt = 25, cex = .96, col = ink)
  }
}

draw_figure <- function() {
  par(mar = rep(0,4), xaxs = "i", yaxs = "i", family = "sans")
  plot.new()
  plot.window(c(0,33), c(0,32.35), asp = 1)
  cross_source_panel("a", 1.52, 1.69, paired_ww)
  cross_source_panel("b", 13.40, 1.56, ww)
  text(.30, 23.14, "Clinical city", srt = 90, font = 2, cex = 1.25, col = ink)
  within_source_panel("c", 1.27, c_counts)
  within_source_panel("d", 14.53, d_counts)
  coverage_panel()

  y <- 1.37
  text(.66,y,"Wastewater settings", adj=0, font=2, col=ink)
  x <- c(4.08,7.06,9.55,12.57,15.08)
  rect(x,y-.13,x+.26,y+.13,col=c(unname(site_col),pink),border=NA)
  text(x+.39,y,c(sites,"Same city"),adj=0,col=ink,cex=.94)
  text(18.10,y,"Ring counts",adj=0,font=2,col=ink)
  text(20.20,y,"a  Candidate pairs",adj=0,col=muted,cex=.94)
  text(24.12,y,"b, c  Wastewater samples",adj=0,col=muted,cex=.94)
  y <- .51
  text(.66,y,"c, d",adj=0,font=2,col=ink)
  text(1.73,y,"Upper triangle   Jaccard similarity",adj=0,col=muted,cex=.94)
  for (k in 0:2) {
    x <- 7.55 + 1.22*k
    ellipse(x,y,k/2,.16)
    text(x+.23,y,c("0","0.5","1")[k+1],adj=0,col=ink,cex=.88)
  }
  text(11.37,y,"Lower triangle   Shared subtypes",adj=0,col=muted,cex=.94)
  text(17.34,y,"Diagonal   City total",adj=0,col=muted,cex=.94)
  text(22.14,y,"c  Left half = row city     Right half = column city",adj=0,col=muted,cex=.94)
}

width <- 16.5
height <- width * 32.35/33
pdf(file.path(folder, "city_figure_abcde.pdf"), width, height, pointsize = 11,
    bg = "transparent", useDingbats = FALSE)
tryCatch(draw_figure(), finally = invisible(dev.off()))
png_options <- list(filename = file.path(folder, "city_figure_abcde.png"), width = width,
                    height = height, units = "in", res = 300, bg = "white", pointsize = 11)
if (capabilities("cairo")) png_options$type <- "cairo"
do.call(png, png_options)
tryCatch(draw_figure(), finally = invisible(dev.off()))
