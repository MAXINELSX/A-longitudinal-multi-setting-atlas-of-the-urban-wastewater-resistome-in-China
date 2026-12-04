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

  d <- readr::read_csv(file.path(figure_dir, "..", "input", "e/Fig2e.csv"), show_col_types = FALSE)
  d$Setting <- factor(d$Setting, c("Hospital", "WWTP", "Community", "Wet market"))
  d <- subset(d, Mean_copies_per_cell > 0)
  d$core <- with(d, Prevalence_pct >= 70 & Mean_copies_per_cell >= 1e-5)
  colours <- c(
    Aminoglycoside="\u00234E79A7", "Antibacterial fatty acid"="\u00237FB8B5", Bacitracin="\u0023D6B97A",
    Bicyclomycin="\u00238BCB88", Bleomycin="\u0023E39B76", Chloramphenicol="\u0023B5658D",
    Defensin="\u0023B7D989", Edeine="\u00238FB6E8", Factumycin="\u0023D17C98", Florfenicol="\u0023AFC7E8",
    Fosfomycin="\u0023B7E0E5", "Fusidic acid"="\u0023E6BAC4", MLS="\u002374C2B3", Multidrug="\u00237E6BB5",
    Mupirocin="\u00235F9EA0", Novobiocin="\u002372B77E", "Other peptide antibiotics"="\u00239FD58A",
    "Pleuromutilin/Tiamulin"="\u0023E4CF62", Polymyxin="\u002375C0C1", Puromycin="\u00239DBDE0",
    Quinolone="\u00239A84D6", Rifamycin="\u0023A9C98A", Streptothricin="\u00236DBDE3",
    Sulfonamide="\u0023C8A24B", "Tetracenomycin C"="\u0023D8BB92", Tetracycline="\u0023E8D98F",
    Trimethoprim="\u0023E39A9A", Tunicamycin="\u00239AA3A8", Vancomycin="\u0023AFC9A0",
    "Beta-lactam"="\u00237DA34D", Unclassified="\u0023BDBDBD")
  lab <- subset(d, !is.na(Label))
  lab$Label[lab$Label == "Bifidobacteria intrinsic ileS conferring resistance to mupirocin"] <-
    "Intrinsic ileS\n(Bifidobacteria)"
  p <- ggplot(d, aes(Prevalence_pct, Mean_copies_per_cell)) +
    geom_hline(yintercept = 1e-5, colour = "grey65", linetype = 2, linewidth = .35) +
    geom_vline(xintercept = 70, colour = "grey65", linetype = 2, linewidth = .35) +
    geom_point(aes(colour = ARG_class, alpha = core), size = 1, stroke = 0) +
    ggrepel::geom_text_repel(max.time = Inf, max.iter = 10000, data = lab, aes(label = Label), size = 2.4, seed = 12,
      xlim = c(12, 98), nudge_x = -18, nudge_y = .35, min.segment.length = 0,
      segment.color = "grey55", segment.size = .22, max.overlaps = Inf, box.padding = .35) +
    facet_wrap(~Setting, ncol = 2) +
    scale_x_continuous(breaks = seq(0, 100, 20)) +
    scale_y_log10(limits = c(1e-9, 1.4), breaks = 10^c(-9,-6,-3,0), labels = scales::label_log()) +
    scale_colour_manual("ARG class", values = colours) +
    scale_alpha_manual(values = c("FALSE" = .22, "TRUE" = .83), guide = "none") +
    guides(colour = guide_legend(ncol = 6, byrow = TRUE, override.aes = list(size = 2, alpha = 1))) +
    labs(x = "Prevalence (%)", y = "Mean abundance (copies/cell)") +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), strip.background = element_rect(fill = "white"),
          legend.position = "bottom", legend.title.position = "top", legend.text = element_text(size = 7))
  ggsave(file.path(figure_dir, "Fig2e.pdf"), p, width = 9.6, height = 7, device = grDevices::cairo_pdf)
})(), envir = base::local({

  imports <- new.env(parent = as.environment("package:stats"))
  for (pkg in c("ggplot2")) {
    keys <- getNamespaceExports(pkg)
    values <- lapply(stats::setNames(keys, keys), function(key) getExportedValue(pkg, key))
    list2env(values, envir = imports)
  }
  imports
}, envir = base::new.env(parent = base::baseenv())))
