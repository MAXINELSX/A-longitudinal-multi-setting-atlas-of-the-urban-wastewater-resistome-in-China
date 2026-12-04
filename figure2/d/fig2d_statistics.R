fig2d_statistics <- function(data, letters_by_group) {
  group_names <- names(letters_by_group)
  group <- factor(data$Group, levels = group_names)
  value <- data$Copies_per_cell
  point <- data$Show_point
  stopifnot(is.logical(point), !anyNA(point), !anyNA(group), all(is.finite(value)),
            !anyDuplicated(data$Sample[point]), setequal(data$Sample[point], data$Sample))
  n <- length(value)
  counts <- table(group)
  stopifnot(all(counts > 0))
  ranks <- rank(value, ties.method = "average")
  average_rank <- tapply(ranks, group, mean)
  tie_count <- as.numeric(rle(sort(value))$lengths)

  rank_variance <- n * (n + 1) / 12 - sum(tie_count^3 - tie_count) / (12 * (n - 1))
  contrast <- t(combn(group_names, 2))
  left <- contrast[, 1]
  right <- contrast[, 2]
  se <- sqrt(rank_variance * (1 / as.numeric(counts[left]) + 1 / as.numeric(counts[right])))
  z <- unname(average_rank[left] - average_rank[right]) / se
  p <- 2 * pnorm(-abs(z))
  adjusted <- p.adjust(p, method = "BH")
  shares_letter <- mapply(function(a, b) {
    any(strsplit(a, "", fixed = TRUE)[[1]] %in% strsplit(b, "", fixed = TRUE)[[1]])
  }, letters_by_group[left], letters_by_group[right], USE.NAMES = FALSE)
  if (!all(shares_letter == (adjusted >= 0.05))) {
    stop("The displayed group letters disagree with the two-sided Dunn tests at BH-adjusted P < 0.05.")
  }
  global <- kruskal.test(value, group)
  list(
    groups = data.frame(Group = group_names, N_analysis = as.integer(counts),
      N_point_IDs = as.integer(table(group[point])), Mean = as.numeric(tapply(value, group, mean)),
      Letter = unname(letters_by_group), check.names = FALSE),
    kruskal = data.frame(N = n, statistic = unname(global$statistic),
                         df = unname(global$parameter), p = global$p.value),
    dunn = data.frame(group1 = left, group2 = right, n1 = as.integer(counts[left]),
                      n2 = as.integer(counts[right]), z = z, p = p, p_BH = adjusted)
  )
}
