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

  read_panel <- function(input_dir, letter) {
    read.delim(file.path(input_dir, paste0("Fig4", letter, ".txt")),
               check.names = FALSE, stringsAsFactors = FALSE,
               quote = "", comment.char = "", na.strings = character(),
               fileEncoding = "UTF-8")
  }

  canvas <- function(width, height) {
    xu <- function(x) unit(x / width, "npc")
    yu <- function(y) unit(1 - y / height, "npc")
    scale <- min(convertWidth(unit(1, "npc"), "in", valueOnly = TRUE) * 72 / width,
                 convertHeight(unit(1, "npc"), "in", valueOnly = TRUE) * 72 / height)
    ink <- "\u0023191919"
    label <- function(x, y, value, size = 10, face = "plain", col = ink,
                      align = "centre", lineheight = 0.97) {
      grid.text(value, xu(x), yu(y), just = c(align, "centre"),
                gp = gpar(fontfamily = "sans", fontsize = size * scale,
                          fontface = face, col = col, lineheight = lineheight))
    }
    segment <- function(x1, y1, x2, y2, col = ink, lw = 0.65, lty = "solid") {
      grid.segments(xu(x1), yu(y1), xu(x2), yu(y2),
                    gp = gpar(col = col, lwd = lw * scale, lty = lty, lineend = "butt"))
    }
    box <- function(left, top, right, bottom, fill, border = NA, lw = 0.65) {
      grid.rect(xu((left + right) / 2), yu((top + bottom) / 2),
                width = unit((right - left) / width, "npc"),
                height = unit((bottom - top) / height, "npc"),
                gp = gpar(fill = fill, col = border, lwd = lw * scale))
    }
    mark <- function(x, y, radius, fill, edge = fill, shape = "circle", lw = 0.6) {
      gp <- gpar(fill = fill, col = edge, lwd = lw * scale)
      if (shape == "circle") {
        grid.circle(xu(x), yu(y), unit(radius * scale, "points"), gp = gp)
      } else if (shape == "square") {
        box(x - radius, y - radius, x + radius, y + radius, fill, edge, lw)
      } else if (shape == "triangle") {
        grid.polygon(xu(x + radius * c(0, 1.10, -1.10)),
                     yu(y + radius * c(-1.15, 0.88, 0.88)), gp = gp)
      } else {
        stop("Unknown symbol: ", shape)
      }
    }
    list(label = label, segment = segment, box = box, mark = mark)
  }

  draw_a <- function(a) {
    g <- canvas(250, 405)
    water <- "\u00235A7CA6"
    clinical <- "\u0023BE7982"
    slate <- "\u0023607087"
    blue <- "\u0023506B9A"
    card <- function(top, bottom, fill = "white", edge = "\u00239BA8BA") {
      grid.roundrect(unit(139 / 250, "npc"), unit(1 - (top + bottom) / 810, "npc"),
                     width = unit(220 / 250, "npc"), height = unit((bottom - top) / 405, "npc"),
                     r = unit(0.015, "snpc"), gp = gpar(fill = fill, col = edge, lwd = 0.9))
    }
    transition <- function(top, bottom, text) {
      g$segment(74, top, 74, bottom - 5, "\u002326313C", 1.6)
      grid.polygon(unit(c(70.5, 74, 77.5) / 250, "npc"),
                   unit(1 - c(bottom - 5.8, bottom, bottom - 5.8) / 405, "npc"),
                   gp = gpar(fill = "\u002326313C", col = NA))
      g$label(87, (top + bottom) / 2, text, 9.4, "italic", slate, align = "left")
    }
    count_label <- function(x, y, number, label, size) {
      s <- convertWidth(unit(1, "npc"), "in", TRUE) * 72 / 250
      measure <- function(txt, face) {
        gt <- textGrob(txt, gp = gpar(fontfamily = "sans", fontface = face, fontsize = size * s))
        convertWidth(grobWidth(gt), "in", TRUE) * 72 / s
      }
      n_width <- measure(number, "bold")
      label_width <- measure(label, "plain")
      left <- x - (n_width + label_width + 3) / 2
      g$label(left, y, number, size, "bold", blue, align = "left")
      g$label(left + n_width + 3, y, label, size, align = "left")
    }
    total <- a[["clinical_genomes"]] + a[["wastewater_MAGs"]]
    members <- a[["clinical_cluster_members"]] + a[["wastewater_cluster_members"]]

    g$label(2, 15, "a", 34, "bold", align = "left")
    g$label(139, 19.7, "Identification and prioritization of wastewater\u2013clinical", 8.9, "bold")
    g$label(139, 30.5, expression(bolditalic("K. pneumoniae")~bold("genomic matches")), 9.8)
    g$segment(29, 39, 249, 39, "\u0023A8B3C0", 0.82)

    card(46, 93)
    g$label(139, 55, "Comparative dataset", 9.5, col = slate)
    g$label(139, 68, bquote(bold(.(total))~bolditalic("K. pneumoniae")~bold("genomes and MAGs")), 9.9)
    g$label(86, 85, sprintf("%d wastewater MAGs", a[["wastewater_MAGs"]]), 9.8, "bold", water)
    g$segment(139, 78, 139, 89, slate)
    g$label(191, 85, sprintf("%d clinical genomes", a[["clinical_genomes"]]), 9.8, col = clinical)

    transition(97, 112, "ANI-based screening")
    card(115, 153, "\u0023EFF3F6")
    g$label(139, 124, a[["mixed_ANI_clusters"]], 14, "bold")
    g$label(139, 135, "mixed-source ANI candidate clusters", 9.6)
    g$label(139, 146, sprintf("(ANI \u2265%.1f%%)", a[["ANI_min_percent"]]), 9.8, "bold", blue)

    transition(158, 180, "cluster member extraction")
    card(182, 228)
    g$label(139, 195, sprintf("%d candidate members", members), 13, "bold")
    g$label(79, 215, sprintf("%d wastewater MAGs", a[["wastewater_cluster_members"]]), 9.6, col = water)
    g$label(195, 215, sprintf("%d clinical genomes", a[["clinical_cluster_members"]]), 9.6, col = clinical)

    transition(234, 250, "cross-source pair prioritization")
    card(253, 299, "\u0023EEF3F6", "\u00237C91B2")
    g$label(139, 267, a[["candidate_pairs"]], 14, "bold", blue)
    g$label(139, 284, "candidate wastewater-clinical pairs", 10.1, "bold", blue)

    transition(302, 325, "high-resolution genomic assessment")
    card(328, 400)
    g$label(139, 347, sprintf("%d candidate pairs assessed", a[["assessed_pairs"]]), 12.8, "bold", slate)
    count_label(98, 369.8, as.character(a[["direct_remap_pairs"]]), "Direct remap", 9.8)
    g$segment(139.5, 361, 139.5, 375, "\u0023CBD2DA")
    count_label(190, 369.8, as.character(a[["partial_inStrain_pairs"]]), "inStrain (partial)", 9.6)
    g$segment(53, 377.5, 232, 377.5, "\u0023DAE0E6")
    count_label(139, 388, sprintf("~%.1f", a[["mean_shared_ARGs_per_pair"]]), "Shared ARGs per pair", 10.1)
  }

  prepare_b <- function(newick_file, tips) {
    if (!requireNamespace("ape", quietly = TRUE)) {
      stop("Fig. 4b requires the R package ape. Install it with install.packages('ape').")
    }
    tree <- ape::read.tree(newick_file)
    n <- length(tree$tip.label)
    stopifnot(n == nrow(tips), !anyDuplicated(tree$tip.label), !anyDuplicated(tips$tip_id),
              setequal(tips$display_order, seq_len(n)),
              setequal(tree$tip.label, tips$tip_id),
              length(tree$edge.length) == nrow(tree$edge),
              all(is.finite(tree$edge.length)), all(tree$edge.length >= 0))

    tips <- tips[order(tips$display_order), ]
    tip_index <- match(tree$tip.label, tips$tip_id)
    tip_angle <- seq(15, 345, length.out = n)
    angle <- rep(NA_real_, n + tree$Nnode)
    angle[seq_len(n)] <- tip_angle[tip_index]
    post <- ape::reorder.phylo(tree, order = "postorder")$edge
    child <- split(post[, 2], post[, 1])
    for (parent in unique(post[, 1])) {
      a <- angle[child[[as.character(parent)]]]
      angle[parent] <- (min(a) + max(a)) / 2
    }
    stopifnot(all(is.finite(angle)))
    depth <- ape::node.depth.edgelength(tree)
    if (max(depth) <= 0) stop("The tree must have at least one positive branch length.")
    scale <- 163.45 / max(depth)
    list(tips = tips, tip_angle = tip_angle, angle = angle, edge = post,
         tip_cluster = tips$ani_cluster[tip_index], child = child, radius = depth * scale,
         units_per_substitution = scale)
  }

  draw_b <- function(b) {
    w <- 455
    h <- 407
    g <- canvas(w, h)
    cx <- 250.25
    cy <- 211.4
    xp <- function(r, a) cx + r * sin(a * pi / 180)
    yp <- function(r, a) cy - r * cos(a * pi / 180)
    xu <- function(x) unit(x / w, "npc")
    yu <- function(y) unit(1 - y / h, "npc")
    s <- min(convertWidth(unit(1, "npc"), "in", TRUE) * 72 / w,
             convertHeight(unit(1, "npc"), "in", TRUE) * 72 / h)

    group_names <- paste("Cluster", 1:17)
    cluster <- setNames(c("\u00235378A0", "\u0023D55B61", "\u00235F9D58", "\u0023E98741", "\u0023A4779C",
                          "\u002370AFAB", "\u0023E0BC58", "\u0023957467", "\u0023F5949F", "\u00237D7F82",
                          "\u00232B77AA", "\u0023CA3135", "\u0023469D46", "\u00238669AE", "\u002326B8C2",
                          "\u0023AFB143", "\u0023845851"), group_names)
    shade <- setNames(c("\u0023A1B8CC", "\u0023EBA8AB", "\u0023A6CAAC", "\u0023F3C09B", "\u0023CFB8CC",
                        "\u0023B1D5D3", "\u0023EEDBA7", "\u0023C9B8B1", "\u0023F9C8CC", "\u0023BBBCBE",
                        "\u00238CB8D1", "\u0023E49599", "\u002392CC9F", "\u0023C0AFD4", "\u002388D3D9",
                        "\u0023D4D499", "\u0023C1A9A8"), group_names)
    source <- c(Clinical = "\u0023BE7982", Wastewater = "\u00235A7CA6")
    setting <- c(Hospital = "\u0023D46C77", WWTP = "\u00235378A0", Community = "\u002368BDB8",
                 "Wet market" = "\u0023DCBC67")

    track <- function(categories, palette, inner, outer) {
      stopifnot(all(categories == "" | categories %in% names(palette)))
      runs <- rle(categories)
      end <- cumsum(runs$lengths)
      start <- end - runs$lengths + 1L
      half <- (b$tip_angle[2] - b$tip_angle[1]) / 2
      for (i in which(nzchar(runs$values))) {
        from <- b$tip_angle[start[i]] - half
        to <- b$tip_angle[end[i]] + half
        a <- seq(from, to, length.out = max(2, ceiling((to - from) / 0.6) + 1))
        x <- xp(outer, a)
        y <- yp(outer, a)
        if (inner == 0) {
          x <- c(cx, x)
          y <- c(cy, y)
        } else {
          x <- c(x, xp(inner, rev(a)))
          y <- c(y, yp(inner, rev(a)))
        }
        grid.polygon(xu(x), yu(y), gp = gpar(col = NA, fill = palette[[runs$values[i]]]))
      }
    }

    track(b$tips$ani_cluster, shade, 0, 164.45)

    arc <- lapply(names(b$child), function(parent) {
      r <- b$radius[as.integer(parent)]
      a <- range(b$angle[b$child[[parent]]])
      if (r < 0.001 || diff(a) <= 0) return(NULL)
      theta <- seq(a[1], a[2], length.out = max(2, ceiling(diff(a) / 1.5) + 1))
      cbind(xp(r, theta), yp(r, theta))
    })
    arc <- Filter(Negate(is.null), arc)
    arc_points <- do.call(rbind, arc)
    grid.polyline(xu(arc_points[, 1]), yu(arc_points[, 2]), id.lengths = vapply(arc, nrow, integer(1)),
                  gp = gpar(col = "\u0023202020", lwd = 0.58 * s, lineend = "butt"))
    parent <- b$edge[, 1]
    child <- b$edge[, 2]
    angle <- b$angle[child]
    tip <- child <= nrow(b$tips)
    labels <- rep("", length(child))
    labels[tip] <- b$tip_cluster[child[tip]]
    ink <- rep("\u0023202020", length(child))
    ink[nzchar(labels)] <- shade[labels[nzchar(labels)]]
    grid.segments(xu(xp(b$radius[parent], angle)), yu(yp(b$radius[parent], angle)),
                  xu(xp(b$radius[child], angle)), yu(yp(b$radius[child], angle)),
                  gp = gpar(col = ink, lwd = ifelse(nzchar(labels), 1.15, 0.58) * s,
                            lineend = "butt"))
    track(b$tips$ani_cluster, cluster, 165.35, 173.60)
    track(b$tips$source, source, 178.6, 186.85)
    track(b$tips$wastewater_setting, setting, 191.65, 199.90)

    g$label(3, 15, "b", 34, "bold", align = "left")

    arc_label <- function(txt, radius, font_size) {
      chars <- strsplit(txt, "", fixed = TRUE)[[1]]
      widths <- vapply(chars, function(ch) {
        gt <- textGrob(ch, gp = gpar(fontfamily = "sans", fontsize = font_size * s))
        convertWidth(grobWidth(gt), "in", valueOnly = TRUE) * 72 / s
      }, numeric(1))
      angles <- (cumsum(widths) - widths / 2 - sum(widths) / 2) / radius * 180 / pi
      for (j in seq_along(chars)) {
        grid.text(chars[j], xu(xp(radius, angles[j])), yu(yp(radius, angles[j])),
                  rot = -angles[j], gp = gpar(fontfamily = "sans", fontsize = font_size * s))
      }
    }
    arc_label("Wastewater setting", 195.5, 11.8)
    arc_label("Source", 182.7, 12)
    arc_label("Cluster", 169.4, 12)
    legend <- function(title, palette, title_y, row_y, gap) {
      g$label(5.3, title_y, title, 6.8, "bold", align = "left")
      g$segment(5.3, title_y + 5.0, if (title == "Wastewater setting") 62 else 55,
                title_y + 5.0, "\u002392999C", 0.65)
      for (j in seq_along(palette)) {
        y <- row_y + (j - 1) * gap
        g$box(6, y - 4, 14, y + 4, unname(palette[j]), "\u0023485258", 0.4)
        g$label(18, y, names(palette)[j], 6.0, align = "left")
      }
    }
    legend("Source", source, 42, 55.5, 12.3)
    legend("Wastewater setting", setting, 82, 95, 12.3)
    legend("ANI Cluster", cluster, 148.5, 162, 12.27)
    bar_start <- 67
    bar_end <- bar_start + 0.01 * b$units_per_substitution
    g$label(1.3, 393.6, "Tree scale: 0.01", 8.0, "bold", align = "left")
    g$segment(bar_start, 393.6, bar_end, 393.6, "\u00234E5154", 0.7)
    g$segment(c(bar_start, bar_end), 392.3, c(bar_start, bar_end), 394.9, "\u00234E5154", 0.7)
  }

  draw_c <- function(d) {
    g <- canvas(413, 395)
    rose <- "\u0023AD7E88"
    blue <- "\u00236B7FA4"
    total <- d$Clinical + d$Wastewater
    pct <- 100 * d$Wastewater / total
    x <- function(v) 252 + 2.23 * v
    y <- seq(40, 342, length.out = nrow(d))

    g$label(3, 15, "c", 36, "bold", align = "left")
    g$box(113, 10.5, 124, 21.5, rose)
    g$box(239, 10.5, 250, 21.5, blue)
    g$label(133, 16, sprintf("Clinical (%d)", sum(d$Clinical)), 10, align = "left")
    g$label(259, 16, sprintf("Wastewater (%d)", sum(d$Wastewater)), 10, align = "left")

    ticks <- c(-80, -60, -40, -20, 0, 25, 50)
    g$segment(x(ticks), 32, x(ticks), 352, "\u0023D1D3D5", 0.7, "dashed")
    g$box(x(-total), y - 5.9, x(-d$Clinical), y + 5.9, blue)
    g$box(x(-d$Clinical), y - 5.9, x(0), y + 5.9, rose)
    g$segment(x(0), 31, x(0), 352, "\u0023202020", 1)
    g$segment(x(0), y, x(pct), y, blue, 1.2)
    g$mark(x(pct), y, 2.55, blue)
    g$label(69, y, d$Cluster, 9.8, "bold", align = "right")
    inside <- total >= 6
    g$label(x(-total[inside]) + 3, y[inside], total[inside], 9.6, "bold", align = "left")
    g$label(x(-total[!inside]) - 2, y[!inside], total[!inside], 9.6, "bold", align = "right")
    g$label(x(pct) + 11, y, sprintf("%.1f%%", pct), 9.6, "bold", align = "left")
    g$segment(70, 352, 398, 352)
    g$label(x(ticks), 363, ifelse(ticks > 0, paste0(ticks, "%"), abs(ticks)), 9.5, "bold")
    g$label(103, 378, "Number of genomes or MAGs", 9.4, "bold")
    g$label(286, 378, "Wastewater members within each ANI cluster", 9.4, "bold")
  }

  draw_d <- function(d) {
    g <- canvas(730, 664)
    settings <- c("Community", "Hospital", "Wet market")
    fill <- c(Community = "\u00237DB6B9", Hospital = "\u0023BA6F7C", "Wet market" = "\u0023DAB252")
    band <- c(Community = "\u0023E6F2F2", Hospital = "\u0023F7EBEB", "Wet market" = "\u0023FCF4E1")
    symbol <- c(Community = "circle", Hospital = "square", "Wet market" = "triangle")
    outline <- "\u0023657070"
    shared_col <- "\u0023508888"
    clinical_col <- "\u0023B05E60"
    top <- 100
    bottom <- 569
    row_h <- (bottom - top) / nrow(d)
    ys <- top + (seq_len(nrow(d)) - 0.5) * row_h
    snp_x <- function(v) 274 + (log10(v) - log10(7.5)) / (log10(1000) - log10(7.5)) * 97

    callable_r <- function(v) (2.6 + (v - 0.5) / 0.4 * 3.5) * 0.77

    g$label(2, 15, "d", 34, "bold", align = "left")
    for (s in settings) {
      idx <- which(d$setting == s)
      if (!length(idx)) next
      a <- min(ys[idx]) - row_h / 2
      b <- max(ys[idx]) + row_h / 2
      g$box(29, a, 718, b, band[[s]])
      g$label(56, (a + b) / 2, sprintf("%s\n%d pairs", s, length(idx)), 10.2, "bold")
    }
    for (x in c(204, 378, 462)) g$segment(x, 50, x, bottom, "\u0023737373", 0.7, "dotted")

    blocks <- list(c(30, 202), c(207, 376), c(382, 460), c(465, 719))
    titles <- c("Source context", "Genomic\nrelatedness", "Read-level\nsupport", "ARG\nconcordance")
    for (k in seq_along(blocks)) {
      lr <- blocks[[k]]
      g$box(lr[1], 11, lr[2], 49, "white", "\u0023888888", 0.7)
      g$label(mean(lr), 30, titles[k], 12.4, "bold")
    }
    headers <- c("Setting", "Clinical\nID", "Specimen", "Site", "Same\ncity", "ANI\n(min)",
                 "Fixed SNPs per Mbp\n(log10 scale)", "Direct\nremap", "inStrain\n(partial)",
                 "Clinical\nARG count", "Wastewater\nARG count", "Shared\nARG count", "High-priority\nARG")
    hx <- c(61, 101, 149, 190, 224, 255, 329, 398, 440, 488, 545, 602, 676)
    for (k in seq_along(hx)) {
      header_y <- if (k %in% c(1, 3, 4)) 83 else 73
      g$label(hx[k], header_y, headers[k], 9.6, "bold", lineheight = 1.10)
    }
    g$mark(630, 95, 1.25, shared_col)
    g$label(636, 95, "Shared", 8.1, col = shared_col, align = "left")
    g$mark(673, 95, 1.25, clinical_col)
    g$label(679, 95, "Clinical only", 8.1, col = clinical_col, align = "left")

    for (i in seq_len(nrow(d))) {
      r <- d[i, ]
      y <- ys[i]
      s <- r$setting
      g$label(108, y, r$clinical_id, 9.4)
      g$label(189, y, r$site, 9.4)
      if (r$specimen != "") {
        g$mark(153, y, 2.3, if (r$specimen == "Sputum") "\u0023181818" else "white", outline)
      }
      g$label(223, y, r$same_city, 9.2, "bold",
              if (r$same_city == "Yes") "\u0023C55058" else "\u0023859095")
      g$label(254, y, sprintf("%.1f", r$ANI_min), 9.3)
      x <- snp_x(r$fixed_SNP_Mbp)
      g$segment(274, y, x, y, "\u0023CED7D7", 0.63)
      g$mark(x, y, callable_r(r$callable_fraction), fill[[s]], outline, symbol[[s]])
      if (r$direct_remap == 1) g$mark(397.5, y, 2.1, fill[[s]], outline, symbol[[s]])
      if (r$inStrain_partial == 1) g$mark(431, y, 2.1, fill[[s]], outline, symbol[[s]])
      count_x <- c(486.5, 543.5, 600)
      g$mark(count_x, y, 4.95, c("\u0023FFFFFF", "\u0023EFF5F5", fill[[s]]), outline)
      g$label(count_x, y, c(r$clinical_ARG_count, r$wastewater_ARG_count, r$shared_ARG_count), 7.75)
      note <- function(txt, y, colour) {
        if (!nzchar(txt)) return()
        g$mark(627, y, 1.15, colour)
        if (nchar(txt) > 20) txt <- sub(", ", ",\n", txt, fixed = TRUE)
        g$label(636, y, txt, 8.45,
                "italic", colour, align = "left", lineheight = 0.98)
      }
      offset <- if (nzchar(r$shared_ARG_label) && nzchar(r$clinical_only_ARG_label)) row_h * 0.24 else 0
      note(r$shared_ARG_label, y - offset, shared_col)
      note(r$clinical_only_ARG_label, y + offset, clinical_col)
    }

    sx <- snp_x(c(10, 100, 1000))
    g$segment(274, bottom, 371, bottom, "\u00236C6C6C")
    g$segment(sx, bottom, sx, bottom + 4, "\u00236C6C6C")
    g$label(sx, 582, c("10", "100", "1,000"), 9.7)
    g$label(331, 596, "Fixed SNPs/Mbp", 10.6, "bold")
    g$label(26, 613, "Wastewater setting", 9.8, "bold", align = "left")
    for (k in seq_along(settings)) {
      s <- settings[k]
      lx <- c(128, 205, 269)[k]
      g$mark(lx, 614, 2.65, fill[[s]], outline, symbol[[s]])
      g$label(lx + 12, 614, s, 9.4, align = "left")
    }
    g$label(26, 639, "Callable fraction", 9.8, "bold", align = "left")
    for (k in 1:3) {
      v <- c(0.5, 0.7, 0.9)[k]
      lx <- c(128, 205, 269)[k]
      g$mark(lx, 639, callable_r(v) * 0.83, "\u0023151515")
      g$label(lx + 12, 639, sprintf("%.1f", v), 9.4, align = "left")
    }
    g$label(374, 639, "Clinical specimen", 9.8, "bold", align = "left")
    g$mark(477, 639, 2.4, "white", outline)
    g$label(489, 639, "Oropharyngeal swab", 9.4, align = "left")
    g$mark(591, 639, 2.4, "\u0023151515")
    g$label(603, 639, "Sputum", 9.4, align = "left")
  }

  draw_e <- function(d) {
    g <- canvas(365, 665)
    blue <- "\u0023668597"
    pale_grid <- "\u0023E8ECEF"
    matrix <- d[d$section == "evidence", ]
    groups <- c("Clinical", "Wastewater", "Shared", "MAG host")
    alleles <- c("KPC-2", "OXA-48")
    x <- c(149, 199, 249, 299)
    y <- c(109, 182)
    g$label(2, 15, "e", 34, "bold", align = "left")
    g$label(213, 27, "Cross-source carbapenemase evidence", 13.1, "bold")
    g$mark(c(174, 217), 45, 5, c("white", blue), blue)
    g$label(c(189, 237), 45, c("No", "Yes"), 10, align = "left")
    for (i in seq_along(alleles)) {
      g$segment(x, y[i] - 31, x, y[i] + 34, pale_grid, 0.72)
      g$segment(min(x), y[i], max(x), y[i], pale_grid, 0.72)
      g$label(132, y[i], bquote(bolditalic(bla)[plain(.(alleles[i]))]), 10.4, align = "right")
      a <- matrix[matrix$item == alleles[i], ]
      v <- a$value[match(groups, a$group)]
      g$mark(x, y[i], 8.5, ifelse(v == 1, blue, "white"), blue, lw = 0.94)
    }
    g$label(x, 239, groups, 9.8, "bold")

    bars <- function(data, labels, titles, ticks, max_count, top, bottom, title_y,
                     axis_y, axis_title_y, colours, inside, taxa = FALSE) {
      left <- 162
      xpos <- function(n) left + 163 * n / max_count
      k <- nrow(data)
      step <- (bottom - top) / k
      centres <- top + (seq_len(k) - 0.5) * step
      half <- step * if (taxa) 0.255 else 0.265
      comma <- function(n) format(n, big.mark = ",", trim = TRUE, scientific = FALSE)
      bar_label <- paste0(comma(data$value), " (", sprintf("%.1f", 100 * data$value / sum(data$value)), "%)")
      g$label(left, title_y, titles, 13.4, "bold", align = "left")
      g$segment(xpos(ticks), top, xpos(ticks), bottom, pale_grid, 0.74)
      for (i in seq_len(k)) {
        named_taxon <- taxa && data$item[i] != "Other identified taxa"
        g$label(left - 12, centres[i], labels[i], 10.6,
                if (named_taxon) "bold.italic" else "bold",
                if (named_taxon) "\u0023CB3033" else "\u00232B2B2B", align = "right")
        end <- xpos(data$value[i])
        g$box(left, centres[i] - half, end, centres[i] + half, colours[i])
        g$label(end + if (inside[i]) -4 else 4, centres[i], bar_label[i],
                if (taxa) 10.25 else 8.6, "bold", if (inside[i]) "white" else "\u00232B2B2B",
                align = if (inside[i]) "right" else "left")
      }
      g$label(xpos(ticks), axis_y, comma(ticks), 10.2)
      g$label(245, axis_title_y, "Carbapenemase target contigs", 11.1, "bold")
    }

    context <- d[d$section == "context", ]
    bars(context, context$item, "Predicted genetic context", c(0, 2000, 4000, 6000),
         6000, 290, 386, 277, 397, 412, ifelse(context$item == "Phage", "\u0023E8EDF0", blue),
         context$value >= 5000)
    taxa <- d[d$section == "taxonomy", ]
    short_name <- function(s) sub("^([A-Z])[a-z]+ ([a-z]+)$", "\\1. \\2", s)
    colours <- ifelse(taxa$item == "Klebsiella pneumoniae", "\u0023476B80",
                      ifelse(taxa$item == "Other identified taxa", "\u00238399A7", "\u0023ABBDC7"))
    bars(taxa, short_name(taxa$item), "Taxonomic assignments", c(0, 1000, 2000, 3000),
         3070, 453, 627, 439, 641, 656, colours, taxa$value >= 2500, taxa = TRUE)
  }

  plot_fig4 <- function(base_dir = ".", output_dir = file.path(base_dir, "figures")) {
    input_dir <- file.path(base_dir, "input")
    a_tab <- read_panel(input_dir, "a")
    a <- setNames(a_tab$value, a_tab$metric)
    tips <- read_panel(input_dir, "b")
    b <- prepare_b(file.path(input_dir, "Fig4b.nwk"), tips)
    cc <- read_panel(input_dir, "c")
    d <- read_panel(input_dir, "d")
    e <- read_panel(input_dir, "e")

    stopifnot(!anyDuplicated(a_tab$metric), all(is.finite(a)),
              sum(tips$source == "Clinical") == a[["clinical_genomes"]],
              sum(tips$source == "Wastewater") == a[["wastewater_MAGs"]],
              all((tips$source == "Wastewater") == nzchar(tips$wastewater_setting)),
              nrow(cc) == a[["mixed_ANI_clusters"]], !anyDuplicated(cc$Cluster),
              sum(cc$Clinical) == a[["clinical_cluster_members"]],
              sum(cc$Wastewater) == a[["wastewater_cluster_members"]])
    members <- tips[nzchar(tips$ani_cluster), ]
    tags <- paste("Cluster", as.integer(sub("^Cluster ", "", cc$Cluster)))
    tab <- table(factor(members$ani_cluster, tags),
                 factor(members$source, c("Clinical", "Wastewater")))
    stopifnot(all(members$ani_cluster %in% tags), all(tab[, 1] == cc$Clinical),
              all(tab[, 2] == cc$Wastewater), all(cc$Clinical + cc$Wastewater > 0))
    settings <- c("Community", "Hospital", "Wet market")
    stopifnot(all(d$setting %in% settings), all(d$fixed_SNP_Mbp > 0),
              all(d$specimen %in% c("", "Sputum", "Oropharyngeal swab")),
              all(d$direct_remap %in% 0:1), all(d$inStrain_partial %in% 0:1),
              all(d$shared_ARG_count <= pmin(d$clinical_ARG_count, d$wastewater_ARG_count)))
    d <- d[order(match(d$setting, settings), d$fixed_SNP_Mbp), ]
    m <- e[e$section == "evidence", ]
    stopifnot(all(e$value >= 0), nrow(m) == 8, all(table(m$item, m$group) == 1),
              all(m$value %in% 0:1), all(e$section %in% c("evidence", "context", "taxonomy")),
              all(c("context", "taxonomy") %in% e$section))

    layout <- rbind(a = c(0, 0, 250, 405), b = c(250, 0, 455, 407),
                    c = c(680, 0, 413, 395), d = c(0, 403, 730, 664),
                    e = c(730, 402, 365, 665))
    colnames(layout) <- c("left", "top", "width", "height")
    width <- max(layout[, "left"] + layout[, "width"])
    height <- max(layout[, "top"] + layout[, "height"])
    draw <- list(a = function() draw_a(a), b = function() draw_b(b),
                 c = function() draw_c(cc), d = function() draw_d(d), e = function() draw_e(e))
    full_page <- function() {
      for (letter in names(draw)) {
        p <- layout[letter, ]
        pushViewport(viewport(x = p["left"] / width, y = 1 - p["top"] / height,
                              width = p["width"] / width, height = p["height"] / height,
                              just = c("left", "top")))
        tryCatch(draw[[letter]](), finally = popViewport())
      }
    }
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    save_panel <- function(name, w, h, draw_page, png = FALSE) {
      f <- file.path(output_dir, paste0(name, if (png) ".png" else ".pdf"))
      if (png) {
        opts <- list(filename = f, width = round(w / 72 * 300), height = round(h / 72 * 300),
                     res = 300, bg = "white")
        if (capabilities("cairo")) opts$type <- "cairo"
        do.call(grDevices::png, opts)
      } else if (capabilities("cairo")) {
        grDevices::cairo_pdf(f, w / 72, h / 72, bg = "white")
      } else {
        grDevices::pdf(f, w / 72, h / 72, useDingbats = FALSE, bg = "white")
      }
      on.exit(grDevices::dev.off())
      grid.newpage()
      draw_page()
    }
    for (letter in names(draw)) {
      save_panel(paste0("Fig4", letter), layout[letter, "width"], layout[letter, "height"], draw[[letter]])
    }
    save_panel("Fig4_abcde", width, height, full_page)
    save_panel("Fig4_abcde", width, height, full_page, png = TRUE)

    invisible(output_dir)
  }

  args <- figure_args
  root <- if (length(args)) args[1L] else figure_dir
  out <- if (length(args) >= 2L) args[2L] else file.path(root, "figures")
  if (!is.null(caller) && is.environment(caller$envir))
    assign("plot_fig4", plot_fig4, envir = caller$envir)
  plot_fig4(root, out)
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("grid")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
