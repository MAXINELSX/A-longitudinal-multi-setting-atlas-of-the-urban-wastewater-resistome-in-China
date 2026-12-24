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

  if (!requireNamespace("scales", quietly = TRUE)) stop("Install the R package 'scales'.")
  plot_dir <- figure_dir

  city_colours <- c(BJ = "\u00234E79A7", CQ = "\u0023E06C75", GY = "\u00236CBF84", GZ = "\u00236EC5C1",
                    HF = "\u0023F3A64A", HK = "\u0023E9C95B", HR = "\u0023B38BCB", NJ = "\u0023C08F5A",
                    SZ = "\u00238FD0C7", XA = "\u0023F6A6B2", XM = "\u00239AD97C", ZB = "\u0023D8B4D8")
  setting_colours <- c(Community = "\u00236EC5C1", Hospital = "\u0023E06C75",
                       "Wet Market" = "\u0023E9C95B", WWTP = "\u00234E79A7")
  setting_from_code <- c(C = "Community", H = "Hospital", M = "Wet Market", W = "WWTP")
  z_colour <- scales::gradient_n_pal(c("\u00234E79A7", "\u0023F7FAFC", "\u0023E06C75"))
  families <- c("OXA", "KPC", "VIM", "NDM", "IMP")

  setting_transition_count <- function(labels, setting_by_label) {
    settings <- unname(setting_by_label[labels])
    if (anyNA(settings)) stop("Setting map is incomplete for dendrogram leaves.")
    if (length(settings) < 2L) return(0L)
    sum(settings[-1L] != settings[-length(settings)])
  }

  rotate_hclust_by_setting <- function(hc, setting_by_label) {
    if (is.null(hc$labels) || anyDuplicated(hc$labels)) {
      stop("Dendrogram labels must be present and unique.")
    }
    if (!all(hc$labels %in% names(setting_by_label))) {
      stop("Setting map does not cover every dendrogram label.")
    }
    original_order <- hc$labels[hc$order]
    original_position <- stats::setNames(seq_along(original_order), original_order)

    make_leaf_state <- function(label) {
      setting <- unname(setting_by_label[label])
      list(
        first = setting,
        last = setting,
        order = label,
        n = 1L,
        hospital_count = as.integer(setting == "Hospital"),
        transitions = 0L,
        hospital_position_sum = as.integer(setting == "Hospital"),
        original_code = sprintf("%03d", original_position[label])
      )
    }

    combine_states <- function(first, second) {
      combined_order <- c(first$order, second$order)
      list(
        first = first$first,
        last = second$last,
        order = combined_order,
        n = first$n + second$n,
        hospital_count = first$hospital_count + second$hospital_count,
        transitions = first$transitions + second$transitions +
          as.integer(first$last != second$first),
        hospital_position_sum = first$hospital_position_sum +
          second$hospital_position_sum + first$n * second$hospital_count,
        original_code = paste(
          sprintf("%03d", original_position[combined_order]),
          collapse = ","
        )
      )
    }

    is_better <- function(candidate, incumbent) {
      if (is.null(incumbent)) return(TRUE)
      if (candidate$transitions != incumbent$transitions) {
        return(candidate$transitions < incumbent$transitions)
      }
      if (candidate$hospital_position_sum != incumbent$hospital_position_sum) {
        return(candidate$hospital_position_sum < incumbent$hospital_position_sum)
      }
      candidate$original_code < incumbent$original_code
    }

    node_states <- vector("list", nrow(hc$merge))
    child_states <- function(value) {
      if (value < 0L) {
        list(make_leaf_state(hc$labels[-value]))
      } else {
        node_states[[value]]
      }
    }

    for (i in seq_len(nrow(hc$merge))) {
      left_states <- child_states(hc$merge[i, 1L])
      right_states <- child_states(hc$merge[i, 2L])
      best_by_endpoints <- list()
      for (left in left_states) {
        for (right in right_states) {
          candidates <- list(
            combine_states(left, right),
            combine_states(right, left)
          )
          for (candidate in candidates) {
            key <- paste(candidate$first, candidate$last, sep = "\034")
            incumbent <- best_by_endpoints[[key]]
            if (is_better(candidate, incumbent)) {
              best_by_endpoints[[key]] <- candidate
            }
          }
        }
      }
      node_states[[i]] <- unname(best_by_endpoints)
    }

    root_states <- node_states[[nrow(hc$merge)]]
    best <- root_states[[1L]]
    if (length(root_states) > 1L) {
      for (candidate in root_states[-1L]) {
        if (is_better(candidate, best)) best <- candidate
      }
    }
    rotated_hc <- hc
    rotated_hc$order <- match(best$order, hc$labels)
    if (!identical(rotated_hc$merge, hc$merge) ||
        !identical(rotated_hc$height, hc$height)) {
      stop("Setting-aware rotation altered Ward.D2 topology or heights.")
    }
    list(
      hclust = rotated_hc,
      original_order = original_order,
      rotated_order = best$order,
      original_transitions = setting_transition_count(
        original_order,
        setting_by_label
      ),
      rotated_transitions = setting_transition_count(
        best$order,
        setting_by_label
      )
    )
  }

  colored_hclust_segments <- function(
      hc,
      setting_by_label,
      palette,
      min_n = 4L,
      min_purity = 0.70,
      neutral_color = "\u00238A8A8A") {
    n <- length(hc$order)
    leaf_x <- numeric(n)
    leaf_x[hc$order] <- seq_len(n)
    node_x <- numeric(n - 1L)
    node_y <- numeric(n - 1L)
    descendants <- vector("list", n - 1L)
    output <- vector("list", 4L * (n - 1L))
    output_i <- 0L

    child_details <- function(value) {
      if (value < 0L) {
        index <- -value
        list(x = leaf_x[index], y = 0, labels = hc$labels[index])
      } else {
        list(x = node_x[value], y = node_y[value], labels = descendants[[value]])
      }
    }
    branch_style <- function(labels) {
      settings <- unname(setting_by_label[labels])
      if (anyNA(settings)) stop("Missing Setting while coloring dendrogram.")
      counts <- table(factor(settings, levels = names(palette)))
      dominant_index <- which.max(counts)
      dominant <- names(counts)[dominant_index]
      purity <- as.numeric(counts[dominant_index]) / length(labels)
      qualifies <- length(labels) >= as.integer(min_n) && purity >= min_purity
      list(
        color = if (qualifies) unname(palette[dominant]) else neutral_color,
        dominant = dominant,
        purity = purity,
        n = length(labels)
      )
    }
    add_segment <- function(x, xend, y, yend, style) {
      output_i <<- output_i + 1L
      output[[output_i]] <<- data.frame(
        x = x,
        xend = xend,
        y = y,
        yend = yend,
        Branch_color = style$color,
        Dominant_setting = style$dominant,
        Setting_purity = style$purity,
        Descendant_n = style$n,
        stringsAsFactors = FALSE
      )
    }

    for (i in seq_len(n - 1L)) {
      left <- child_details(hc$merge[i, 1L])
      right <- child_details(hc$merge[i, 2L])
      parent_y <- hc$height[i]
      parent_x <- mean(c(left$x, right$x))
      node_x[i] <- parent_x
      node_y[i] <- parent_y
      descendants[[i]] <- c(left$labels, right$labels)
      left_style <- branch_style(left$labels)
      right_style <- branch_style(right$labels)
      add_segment(left$x, left$x, left$y, parent_y, left_style)
      add_segment(left$x, parent_x, parent_y, parent_y, left_style)
      add_segment(right$x, right$x, right$y, parent_y, right_style)
      add_segment(right$x, parent_x, parent_y, parent_y, right_style)
    }
    do.call(rbind, output[seq_len(output_i)])
  }

  read_family <- function(table, family, site_columns) {
    d <- table[table$family == family, , drop = FALSE]
    abund <- t(as.matrix(d[, site_columns, drop = FALSE]))
    colnames(abund) <- d$subtype
    stopifnot(!anyDuplicated(d$subtype), all(is.finite(abund)), all(abund >= 0),
              any(abund > 0), all(is.finite(d$setting_delta_marginal_R2)),
              all(is.finite(d$city_delta_marginal_R2)))
    city <- setNames(sub("_.*", "", site_columns), site_columns)
    setting <- setNames(unname(setting_from_code[substr(sub(".*_", "", site_columns), 1, 1)]),
                        site_columns)
    stopifnot(all(city %in% names(city_colours)), !anyNA(setting))
    pseudocount <- min(abund[abund > 0]) / 2
    z <- scale(log10(abund + pseudocount))
    z[!is.finite(z)] <- 0
    tree <- hclust(dist(z, method = "euclidean"), method = "ward.D2")
    tree <- rotate_hclust_by_setting(tree, setting)$hclust
    sites <- tree$labels[tree$order]
    branches <- colored_hclust_segments(tree, setting, setting_colours,
                                       min_n = 4L, min_purity = 0.70)
    list(bar = d, sites = sites, city = unname(city[sites]), setting = unname(setting[sites]),
         abundance = abund[sites, , drop = FALSE], z = z[sites, , drop = FALSE],
         pseudocount = pseudocount, branches = branches)
  }

  page_w <- 1090
  page_h <- 1671
  width_in <- 8
  height_in <- width_in * page_h / page_w
  pt <- 72 * width_in / page_w
  line_unit <- 96 * width_in / page_w
  native <- function(x) unit(x, "native")
  seg <- function(x, y, xend, yend, colour, width = 1) {
    grid.segments(native(x), native(page_h - y), native(xend), native(page_h - yend),
                  gp = gpar(col = colour, lwd = width * line_unit, lineend = "butt"))
  }
  rect <- function(x, y, w, h, fill, border = NA, linewidth = 0.6) {
    grid.rect(native(x), native(page_h - y), native(w), native(h),
              gp = gpar(fill = fill, col = border, lwd = linewidth * line_unit))
  }
  label <- function(x, y, text, size, face = "plain", just = "centre",
                    colour = "black", rotation = 0) {
    grid.text(text, native(x), native(page_h-y), hjust = switch(just, left=0, right=1, 0.5),
              vjust = 0.5, rot = rotation, gp = gpar(fontfamily = "sans", fontface = face,
                                                     fontsize = size * pt, col = colour))
  }
  bubbles <- function(x, y, radius, fill, border = "\u0023B8B8B8", linewidth = 0.30) {
    grid.circle(native(x), native(page_h-y), r = native(radius),
                gp = gpar(fill = fill, col = border, lwd = linewidth * line_unit))
  }

  layout <- data.frame(family = families, letter = letters[1:5],
                       left = c(201.5,197,194.8,198.8,194.8),
                       top = c(59.6,379.4,682.8,1004.8,1321.1),
                       bottom = c(302.5,600.8,925.5,1237,1561.5),
                       tree_top = c(30,352,653,975,1287),
                       title_y = c(15,339,639,962,1274),
                       letter_y = c(21,341,646,964,1286),
                       header_y = c(50,368,671,990,1311))

  draw_family <- function(a, box) {
    n <- nrow(a$bar)
    ns <- length(a$sites)
    x0 <- box$left
    x1 <- page_w - 0.5
    top <- box$top
    bottom <- box$bottom
    cw <- (x1 - x0) / ns
    xx <- function(i) x0 + (i - 0.5) * cw
    dy <- (bottom - top) / (n - 1 + 0.28)
    yy <- function(i) top + (i - 1 + 0.14) * dy
    bar_dy <- (bottom - top) / (n - 1 + 0.67)
    bar_y <- top + (seq_len(n) - 1 + 0.335) * bar_dy
    bar_left <- 4
    bar_right <- 162
    setting_max <- max(a$bar$setting_delta_marginal_R2)
    city_max <- max(a$bar$city_delta_marginal_R2)
    pixels_per_r2 <- (bar_right - bar_left) / (1.05 * (setting_max + city_max))
    zero <- bar_left + 1.05 * setting_max * pixels_per_r2
    red_width <- pixels_per_r2 * a$bar$setting_delta_marginal_R2
    blue_width <- pixels_per_r2 * a$bar$city_delta_marginal_R2

    label(8, box$letter_y, box$letter, 27, "bold", "left")
    label(32, box$letter_y + 7, "common scale", 17.5, "bold", "left")
    label(5, box$header_y, "Setting R\u00b2", 17.5, "bold", "left")
    label(113, box$header_y, "City R\u00b2", 17.5, "bold", "left")
    label(604, box$title_y, bquote(italic(bla)[italic(.(box$family))]), 25)

    rect(zero - red_width/2, bar_y, red_width, 0.67 * bar_dy, "\u0023E06C75")
    rect(zero + blue_width/2, bar_y, blue_width, 0.67 * bar_dy, "\u00234E79A7")
    seg(zero, top, zero, bottom, "\u0023424242", 0.6)
    rect((bar_left+bar_right)/2, (top+bottom)/2, bar_right-bar_left, bottom-top,
         NA, "\u0023777777", 0.8)
    tick_x <- c(zero - setting_max*pixels_per_r2, zero, zero + city_max*pixels_per_r2)
    tick_x[1] <- max(tick_x[1], 15)

    gap <- max(0, 32 - (tick_x[3] - tick_x[2])) / 2
    tick_x[2:3] <- tick_x[2:3] + c(-gap, gap)
    label(tick_x, bottom+13, sprintf("%.2f", c(setting_max,0,city_max)), 14.0)

    edges <- a$branches
    tree_floor <- top-10.5
    tree_y <- function(h) tree_floor - h/max(c(edges$y,edges$yend))*(tree_floor-box$tree_top)
    seg(xx(edges$x), tree_y(edges$y), xx(edges$xend), tree_y(edges$yend),
        edges$Branch_color, 1.35)
    site_x <- xx(seq_len(ns))
    rect(site_x, top-7.9, cw+0.02, 5.2, city_colours[a$city])
    rect(site_x, top-2.7, cw+0.02, 5.2, setting_colours[a$setting])
    label(x0-2, top-10.7, "City", 6.2, "bold", "right")
    label(x0-2, top-4.6, "Setting", 6.2, "bold", "right")

    rect((x0+x1)/2, (top+bottom)/2, x1-x0, bottom-top, "white")

    pushViewport(viewport(x=native((x0+x1)/2), y=native(page_h - (top+bottom)/2),
                          width=native(x1-x0), height=native(bottom-top), clip="on",
                          xscale=c(x0,x1), yscale=c(page_h-bottom,page_h-top)))
    seg(site_x, top, site_x, bottom, "\u0023F4F4F4", 0.33)
    seg(x0, yy(seq_len(n)), x1, yy(seq_len(n)), "\u0023F4F4F4", 0.33)
    ix <- which(a$abundance > 0, arr.ind = TRUE)
    abundance <- a$abundance[ix]
    size_transform <- asinh(abundance/(2*a$pseudocount))
    radius_scale <- if (diff(range(size_transform)) > 0) {
      sqrt((size_transform-min(size_transform))/diff(range(size_transform)))
    } else rep(0.5, length(size_transform))

    radius <- 0.37 + 4.46 * radius_scale
    fill <- z_colour((pmax(-3, pmin(3, a$z[ix])) + 3)/6)
    bubbles(xx(ix[,1]), yy(ix[,2]), radius, fill)
    popViewport()
    rect((x0+x1)/2, (top+bottom)/2, x1-x0, bottom-top, NA, "\u0023888888", 0.55)
    label(x0-2, yy(seq_len(n)), a$bar$subtype, 8, "italic", "right", "\u0023333333")
    if (box$family == "IMP") {
      seg(site_x, bottom, site_x, bottom+2, "\u0023555555", 0.3)
      label(site_x, bottom+4, a$sites, 4.8, just="right", rotation=60)
    }
  }

  draw_legend <- function() {
    label(c(24,412,673,849), 1603, c("City","Setting","Z-score","Mean abundance"),
          18.5, "bold", "left")
    cx <- rep(c(33,90,147,204,261,318), times=2)
    cy <- rep(c(1631,1660), each=6)
    rect(cx, cy, 17, 14, city_colours)
    label(cx+16, cy, names(city_colours), 18, just="left")
    sx <- c(419,419,515,515)
    sy <- c(1631,1660,1631,1660)
    settings <- c("Hospital","WWTP","Community","Wet Market")
    rect(sx, sy, 17, 14, setting_colours[settings])
    label(sx+12, sy, settings, 16, just="left")
    gx <- seq(670,809,length.out=257)
    rect((gx[-1]+gx[-length(gx)])/2, 1626, diff(gx)+0.07, 13,
         z_colour(seq(0,1,length.out=256)))
    ticks <- seq(670,809,length.out=7)
    seg(ticks[2:6],1619.5,ticks[2:6],1632.5,"white",0.75)
    label(ticks, 1644, as.character(-3:3), 16.5)
    bubbles(c(858,858), c(1631,1660), c(2.5,4.2), "\u0023CCCCCC")
    label(c(871,871), c(1631,1660), c("1e-05","1e-03"), 17, just="left")
  }

  draw_page <- function(panels) {
    grid.newpage()
    pushViewport(viewport(xscale=c(0,page_w), yscale=c(0,page_h)))
    for (i in seq_len(nrow(layout))) draw_family(panels[[i]], layout[i, ])
    draw_legend()
    popViewport()
  }

  tab <- read.delim(file.path(plot_dir, "input", "subtypes.tsv"), stringsAsFactors = FALSE)
  sites <- readLines(file.path(plot_dir, "input", "site_order.txt"), encoding = "UTF-8")
  d <- read.delim(gzfile(file.path(plot_dir, "input", "sample_abundance.tsv.gz")), check.names = FALSE)
  pc <- read.delim(file.path(plot_dir, "input", "family_pseudocount.tsv"))
  stopifnot(nrow(tab) == 94L, nrow(d) == 2614L, length(sites) == 130L,
            !anyDuplicated(sites), !anyDuplicated(d$Sample), !anyDuplicated(tab$subtype),
            all(tab$subtype %in% names(d)), all(tab$family %in% pc$family))
  d$Setting <- factor(d$Setting, levels = c("Community", "Hospital", "Wet Market", "WWTP"))
  d$City <- factor(d$City)
  d$Month <- factor(d$Month)
  d$PhysicalSite <- factor(d$PhysicalSite)
  stopifnot(!anyNA(d[,c("City","Setting","Month","PhysicalSite")]),
            nlevels(d$PhysicalSite) == 130L,
            setequal(levels(d$PhysicalSite), sites))
  ctrl <- lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000),
                            check.conv.singular = "ignore")
  marginal_r2 <- function(model) {
    fixed <- var(as.numeric(predict(model, re.form = NA)))
    random <- as.data.frame(lme4::VarCorr(model))$vcov
    fixed / (fixed + sum(random) + sigma(model)^2)
  }
  site_means <- matrix(NA_real_, nrow(tab), length(sites), dimnames = list(NULL, sites))
  estimates <- vector("list", nrow(tab))
  for (i in seq_len(nrow(tab))) {
    subtype <- tab$subtype[i]
    values <- d[[subtype]]
    means <- tapply(values, d$PhysicalSite, mean)[sites]
    site_means[i, ] <- means
    d$response <- log10(values + pc$pseudocount[match(tab$family[i], pc$family)])
    full <- lme4::lmer(response ~ Setting + City + Month + (1 | PhysicalSite),
                       data = d, REML = FALSE, control = ctrl)
    without_setting <- update(full, . ~ . - Setting)
    without_city <- update(full, . ~ . - City)
    r2 <- c(full = marginal_r2(full), without_setting = marginal_r2(without_setting),
            without_city = marginal_r2(without_city))
    stopifnot(all(is.finite(r2)))
    estimates[[i]] <- data.frame(family = tab$family[i], subtype = subtype,
      full_marginal_R2 = unname(r2[1]), without_setting_R2 = unname(r2[2]),
      without_city_R2 = unname(r2[3]), setting_delta_marginal_R2 = max(0, r2[1] - r2[2]),
      city_delta_marginal_R2 = max(0, r2[1] - r2[3]))
  }
  result <- do.call(rbind, estimates)
  stopifnot(identical(result$subtype, tab$subtype))
  dat <- data.frame(family = tab$family, subtype = tab$subtype,
                    setting_delta_marginal_R2 = result$setting_delta_marginal_R2,
                    city_delta_marginal_R2 = result$city_delta_marginal_R2,
                    site_means, check.names = FALSE)
  meta_columns <- c("family","subtype","setting_delta_marginal_R2","city_delta_marginal_R2")
  stopifnot(all(meta_columns %in% names(dat)), setequal(dat$family, families))
  site_columns <- setdiff(names(dat), meta_columns)
  stopifnot(all(grepl("^[A-Z]{2}_[CHMW][0-9]+$", site_columns)))
  panels <- setNames(lapply(families, function(f) read_family(dat, f, site_columns)), families)

  grDevices::cairo_pdf(file.path(plot_dir,"ED3_caption_mixed_R2.pdf"), width=width_in,
                       height=height_in, bg="white", family="sans")
  tryCatch(draw_page(panels), finally=grDevices::dev.off())
  png_file <- file.path(plot_dir,"ED3_caption_mixed_R2.png")
  if (requireNamespace("ragg", quietly=TRUE)) {
    ragg::agg_png(png_file, width=width_in, height=height_in, units="in",
                  res=450, background="transparent")
  } else {
    grDevices::png(png_file, width=width_in, height=height_in, units="in",
                   res=450, bg="transparent")
  }
  tryCatch(draw_page(panels), finally=grDevices::dev.off())
  if (interactive()) draw_page(panels)
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("grid")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
