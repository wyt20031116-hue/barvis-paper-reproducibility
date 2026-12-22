# ============================================================
# Figure comparison for Lu-Ades and Ramsberg datasets
# ============================================================

library(gemtc)
library(netmeta)
library(ggplot2)

library(barviz)


# ============================================================
# 1. Output directories
# ============================================================

output_dir <- file.path("reproduced", "figures")
luades_dir <- file.path(output_dir, "LuAdes")
ramsberg_dir <- file.path(output_dir, "Ramsberg")

dir.create(
  luades_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  ramsberg_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. Figure dimensions
# ============================================================

# All eight figures use the same PDF canvas.
# Dimensions are in inches; area is 54 square inches.

figure_width <- 9
figure_height <- 6

font_size <- 12
luades_font_size <- 18

# ============================================================
# 3. Helper function for saving PDF figures
# ============================================================

save_pdf <- function(filename, draw) {
  
  grDevices::pdf(
    file = filename,
    width = figure_width,
    height = figure_height,
    pointsize = font_size,
    bg = "white",
    onefile = FALSE
  )
  
  on.exit(grDevices::dev.off(), add = TRUE)
  
  # Verify the physical size of the PDF device
  stopifnot(
    isTRUE(all.equal(
      unname(grDevices::dev.size("in")),
      c(figure_width, figure_height)
    ))
  )
  
  draw()
  
  invisible(filename)
}


# ============================================================
# 4. Helper function for SUCRA ordering
# ============================================================

get_order <- function(P) {
  
  J <- nrow(P)
  
  sucra <- (
    J - as.vector(P %*% seq_len(J))
  ) / (J - 1)
  
  rownames(P)[order(-sucra, rownames(P))]
}


# ============================================================
# PART I: LU-ADES
# All four figures generated using barviz
# ============================================================


# ------------------------------------------------------------
# 5. Load Lu-Ades posterior samples
# ------------------------------------------------------------

result_luades <- readRDS(
  system.file(
    "extdata/luades-smoking-samples.rds",
    package = "gemtc"
  )
)

P_luades <- as.matrix(
  gemtc::rank.probability(
    result_luades,
    preferredDirection = 1
  )
)


# ------------------------------------------------------------
# 6. Treatment names and ordering
# ------------------------------------------------------------

luades_labels <- c(
  A = "No contact",
  B = "Self-help",
  C = "Individual counselling",
  D = "Group counselling"
)

stopifnot(
  all(rownames(P_luades) %in% names(luades_labels))
)

rownames(P_luades) <- unname(
  luades_labels[rownames(P_luades)]
)

luades_order <- get_order(P_luades)

print(P_luades)
print(luades_order)


# ------------------------------------------------------------
# 7. Stacked bar chart - barviz
# ------------------------------------------------------------

p_luades_stacked <- barviz::bar_stacked(
  P_luades,
  order = luades_order,
  label_size = luades_font_size
)
save_pdf(
  file.path(luades_dir, "01_Stacked_Bar.pdf"),
  draw = function() print(p_luades_stacked)
)


# ------------------------------------------------------------
# 8. Rankograms - barviz
# ------------------------------------------------------------

p_luades_rankogram <- barviz::bar_ranko(
  P_luades,
  order = luades_order,
  label_size = luades_font_size,
  nrow = 2,
  ncol = 2
)

save_pdf(
  file.path(luades_dir, "02_Rankogram.pdf"),
  draw = function() print(p_luades_rankogram)
)


# ------------------------------------------------------------
# 9. Bar-based ridgeline - barviz
# ------------------------------------------------------------

p_luades_ridge <- barviz::bar_ridge(
  P_luades,
  order = luades_order,
  label_size = luades_font_size,
  spacing = 0.75
)

save_pdf(
  file.path(luades_dir, "03_Ridgeline.pdf"),
  draw = function() print(p_luades_ridge)
)


# ------------------------------------------------------------
# 10. Bar-based violin - barviz
# ------------------------------------------------------------

p_luades_violin <- barviz::bar_violin(
  P_luades,
  order = luades_order,
  label_size = luades_font_size,
  spacing = 1.5,
  label_angle = 0
) +
  ggplot2::scale_x_continuous(
    breaks = seq_along(luades_order) * 1.5,
    labels = gsub(" ", "\n", luades_order, fixed = TRUE)
  )

save_pdf(
  file.path(luades_dir, "04_Violin.pdf"),
  draw = function() print(p_luades_violin)
)

# ============================================================
# PART II: RAMSBERG
# gemtc, netmeta and barviz
# ============================================================


# ------------------------------------------------------------
# 11. Load existing Ramsberg posterior samples
# ------------------------------------------------------------
ramsberg_source <- "data"

result_ramsberg <- readRDS(
  file.path(
    ramsberg_source,
    "gemtc_model_result.rds"
  )
)

treatments_ramsberg <- readRDS(
  file.path(
    ramsberg_source,
    "gemtc_treatments.rds"
  )
)


# ------------------------------------------------------------
# 12. Calculate ranking probabilities
# ------------------------------------------------------------

ranks <- gemtc::rank.probability(
  result_ramsberg,
  preferredDirection = 1
)

P_ramsberg <- as.matrix(ranks)


# ------------------------------------------------------------
# 13. Obtain posterior samples with a common reference
# ------------------------------------------------------------

treatment_ids <- rownames(P_ramsberg)
reference <- treatment_ids[1]

relative_result <- gemtc::relative.effect(
  result_ramsberg,
  t1 = reference,
  t2 = treatment_ids,
  preserve.extra = FALSE
)

posterior_samples <- as.matrix(
  relative_result$samples
)

# Match columns to treatment IDs

expected_cols <- paste(
  "d", reference, treatment_ids,
  sep = "."
)

stopifnot(
  all(expected_cols %in% colnames(posterior_samples))
)

posterior_samples <- posterior_samples[
  , expected_cols,
  drop = FALSE
]

colnames(posterior_samples) <- treatment_ids

# Check the reference treatment

stopifnot(
  all(posterior_samples[, reference] == 0)
)

# Calculate rankograms using netmeta

ranks2 <- netmeta::rankogram(
  posterior_samples,
  pooled = "common",
  small.values = "undesirable"
)


# ------------------------------------------------------------
# 14. Verify ranking probabilities
# ------------------------------------------------------------

P_netmeta <- ranks2$ranking.matrix.common

P_netmeta <- P_netmeta[
  rownames(P_ramsberg),
  ,
  drop = FALSE
]

max_difference <- max(
  abs(P_ramsberg - P_netmeta)
)

cat(
  "Maximum difference between gemtc and netmeta:",
  max_difference,
  "\n"
)

stopifnot(
  is.finite(max_difference),
  max_difference < 1e-6
)


# ------------------------------------------------------------
# 15. Unify treatment names and ordering
# ------------------------------------------------------------

ramsberg_labels <- stats::setNames(
  as.character(treatments_ramsberg$description),
  as.character(treatments_ramsberg$id)
)

# Check treatment names

stopifnot(
  all(rownames(P_ramsberg) %in% names(ramsberg_labels)),
  !anyNA(ramsberg_labels),
  !anyDuplicated(ramsberg_labels)
)

# Order treatment IDs by decreasing SUCRA

ramsberg_ids <- get_order(P_ramsberg)

# Corresponding treatment names

ramsberg_order <- unname(
  ramsberg_labels[ramsberg_ids]
)

# Check ID-name correspondence

print(data.frame(
  ID = ramsberg_ids,
  Treatment = ramsberg_order
))

# Probability matrix for barviz

P_ramsberg_barviz <- P_ramsberg[
  ramsberg_ids, ,
  drop = FALSE
]

rownames(P_ramsberg_barviz) <- ramsberg_order

# Preserve gemtc plotting class while using the same
# treatment order and labels as the other figures.

ranks_plot <- ranks

ranks_plot[,] <- P_ramsberg_barviz

rownames(ranks_plot) <- ramsberg_order


# ------------------------------------------------------------
# 16. Stacked bar chart - gemtc
# ------------------------------------------------------------

save_pdf(
  file.path(ramsberg_dir, "01_Stacked_Bar.pdf"),
  
  draw = function() {
    
    par(
      mar = c(9, 5, 1, 8),
      las = 2,
      xpd = NA
    )
    
    plot(
      ranks_plot,
      beside = FALSE,
      cex.names = 0.8,
      ylab = "Ranking probability",
      legend.text = seq_len(ncol(ranks_plot)),
      args.legend = list(
        x = "topright",
        inset = c(-0.15, 0),
        title = "Rank",
        bty = "n",
        cex = 0.85
      )
    )
  }
)


# ------------------------------------------------------------
# 17. Trellis rankograms - netmeta
# ------------------------------------------------------------

# Ensure all rankograms are arranged on a single page.

if (!requireNamespace("gridExtra", quietly = TRUE)) {
  stop(
    "Install gridExtra to export all netmeta rankograms on a single PDF page.",
    call. = FALSE
  )
}

ranks2_plot <- ranks2

# Reorder ranking probability matrix

ranks2_plot$ranking.matrix.common <-
  ranks2$ranking.matrix.common[
    ramsberg_ids, ,
    drop = FALSE
  ]

# Rename treatments

rownames(ranks2_plot$ranking.matrix.common) <-
  ramsberg_order

# Reorder and rename SUCRA values

ranks2_plot$ranking.common <-
  ranks2$ranking.common[ramsberg_ids]

names(ranks2_plot$ranking.common) <-
  ramsberg_order

# Also update cumulative ranking probabilities

ranks2_plot$cumrank.matrix.common <-
  ranks2$cumrank.matrix.common[
    ramsberg_ids, ,
    drop = FALSE
  ]

rownames(ranks2_plot$cumrank.matrix.common) <-
  ramsberg_order

# Verify that the plotted probabilities are unchanged

stopifnot(
  isTRUE(all.equal(
    unname(ranks2_plot$ranking.matrix.common),
    unname(P_ramsberg_barviz),
    tolerance = 1e-6
  ))
)

save_pdf(
  file.path(ramsberg_dir, "02_Rankogram.pdf"),
  
  draw = function() {
    
    plot(
      ranks2_plot,
      type = "bar",
      pooled = "common",
      sort = FALSE,
      nchar.trts = 100
    )
  }
)


# ------------------------------------------------------------
# 18. Bar-based ridgeline - barviz
# ------------------------------------------------------------

p_ramsberg_ridge <- barviz::bar_ridge(
  P_ramsberg_barviz,
  order = ramsberg_order,
  spacing = 0.15,
  label_size = font_size
)

save_pdf(
  file.path(ramsberg_dir, "03_Ridgeline.pdf"),
  draw = function() print(p_ramsberg_ridge)
)


# ------------------------------------------------------------
# 19. Bar-based violin - barviz
# ------------------------------------------------------------

p_ramsberg_violin <- barviz::bar_violin(
  P_ramsberg_barviz,
  order = ramsberg_order,
  spacing = 0.35,
  label_size = font_size,
  label_angle = 45
)

save_pdf(
  file.path(ramsberg_dir, "04_Violin.pdf"),
  draw = function() print(p_ramsberg_violin)
)


# ============================================================
# 20. Summary of figure dimensions
# ============================================================

figure_dimensions <- data.frame(
  
  Dataset = rep(
    c("Lu-Ades", "Ramsberg"),
    each = 4
  ),
  
  Figure = rep(
    c(
      "Stacked bar",
      "Rankogram",
      "Ridgeline",
      "Violin"
    ),
    times = 2
  ),
  
  Package = c(
    "barviz",
    "barviz",
    "barviz",
    "barviz",
    "gemtc",
    "netmeta",
    "barviz",
    "barviz"
  ),
  
  Width = rep(figure_width, 8),
  
  Height = rep(figure_height, 8)
)

figure_dimensions$Area <-
  figure_dimensions$Width *
  figure_dimensions$Height


# Verify that all figures have identical dimensions and area

stopifnot(
  length(unique(figure_dimensions$Width)) == 1L,
  length(unique(figure_dimensions$Height)) == 1L,
  length(unique(figure_dimensions$Area)) == 1L
)

print(figure_dimensions)


# Save figure dimensions

write.csv(
  figure_dimensions,
  file.path(output_dir, "Figure_Dimensions.csv"),
  row.names = FALSE
)


# Save session information

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "Session_Info.txt")
)

cat(
  "\nAll figures saved to:\n",
  output_dir,
  "\n"
)

# Open output folder on macOS

if (Sys.info()[["sysname"]] == "Darwin") {
  system2("open", shQuote(output_dir))
}