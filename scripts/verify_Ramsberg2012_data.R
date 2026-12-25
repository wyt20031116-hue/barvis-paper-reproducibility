# Verify the published Ramsberg et al. (2012) Table S2 against
# the archived nmadb data and the prepared gemtc input.
# Run from the repository root. Only base R is required.
# Source: https://doi.org/10.1371/journal.pone.0042003.s002

published <- read.csv("data/Ramsberg2012_TableS2.csv",
                      check.names = FALSE, stringsAsFactors = FALSE,
                      fileEncoding = "UTF-8")
prepared <- read.csv("data/gemtc_arm_data.csv",
                     stringsAsFactors = FALSE)
treatments <- readRDS("data/gemtc_treatments.rds")
record <- readRDS("data/nmadb_Ramsberg2012_record.rds")
raw <- record$data

# Harmonize documented spelling variants and the synonym
# dothiepin/dosulepin; do not use fuzzy matching.
normalize_drug <- function(x) {
  x <- tolower(trimws(as.character(x)))
  aliases <- c(flouxetine = "fluoxetine",
               milnicipran = "milnacipran",
               maprotilin = "maprotiline",
               nortriptylin = "nortriptyline",
               venlafaxin = "venlafaxine",
               dothiepin = "dosulepin")
  at <- match(x, names(aliases))
  x[!is.na(at)] <- unname(aliases[at[!is.na(at)]])
  x
}

# Keep exact integer counts; reject missing or non-integer values.
as_count <- function(x) {
  y <- suppressWarnings(as.numeric(as.character(x)))
  stopifnot(all(is.finite(y)), all(y == floor(y)),
            all(y >= 0), all(y <= .Machine$integer.max))
  as.integer(y)
}

validate_arms <- function(x) {
  stopifnot(
    nrow(x) == 174L,
    length(unique(x$study)) == 87L,
    length(unique(x$treatment)) == 17L,
    !anyNA(x),
    all(nzchar(x$study)), all(nzchar(x$treatment)),
    all(x$sampleSize > 0L),
    all(x$responders >= 0L),
    all(x$responders <= x$sampleSize),
    all(table(x$study) == 2L),
    !anyDuplicated(x[c("study", "treatment")])
  )
}

# Table S2 has one row per trial; each row contains two arms.
required <- c("Study", "Drug 1", "Drug 2", "N drug 1*",
              "Remission drug 1**", "N drug 2*",
              "Remission drug 2**")
stopifnot(all(required %in% names(published)), nrow(published) == 87L,
          !anyNA(published$Study), all(nzchar(trimws(published$Study))))

published_id <- sprintf("S2_%02d", seq_len(nrow(published)))
published_arms <- rbind(
  data.frame(study = published_id,
             treatment = normalize_drug(published[["Drug 1"]]),
             responders = as_count(published[["Remission drug 1**"]]),
             sampleSize = as_count(published[["N drug 1*"]])),
  data.frame(study = published_id,
             treatment = normalize_drug(published[["Drug 2"]]),
             responders = as_count(published[["Remission drug 2**"]]),
             sampleSize = as_count(published[["N drug 2*"]]))
)
validate_arms(published_arms)

# Check the treatment mapping against the embedded nmadb legend.
stopifnot(all(c("id", "description") %in% names(treatments)),
          nrow(treatments) == 17L,
          all(c("id", "t", "r", "n", "Outcome: Remission",
                "Remission - HAMD score <7; MADRS score <12") %in% names(raw)))

lookup <- setNames(normalize_drug(treatments$description),
                   as.character(treatments$id))
stopifnot(!anyNA(names(lookup)), !anyNA(lookup),
          all(nzchar(names(lookup))), all(nzchar(lookup)),
          !anyDuplicated(names(lookup)), !anyDuplicated(lookup))

code <- suppressWarnings(as.integer(as.character(raw[["Outcome: Remission"]])))
drug <- trimws(as.character(raw[["Remission - HAMD score <7; MADRS score <12"]]))
keep <- !is.na(code) & !is.na(drug) & nzchar(drug) & drug != "treatments"
raw_lookup <- unique(data.frame(id = sprintf("T%02d", code[keep]),
                                name = normalize_drug(drug[keep])))
stopifnot(nrow(raw_lookup) == 17L, !anyDuplicated(raw_lookup$id),
          setequal(raw_lookup$id, names(lookup)),
          identical(unname(lookup[raw_lookup$id]), raw_lookup$name))

# Reconstruct the input directly from the archived nmadb observations.
raw_arms <- data.frame(
  study = paste0("S", raw$id),
  treatment = sprintf("T%02d", as_count(raw$t)),
  responders = as_count(raw$r),
  sampleSize = as_count(raw$n)
)
stopifnot(!anyNA(raw$id))
stopifnot(all(c("study", "treatment", "responders", "sampleSize") %in%
                names(prepared)))
prepared <- data.frame(
  study = as.character(prepared$study),
  treatment = as.character(prepared$treatment),
  responders = as_count(prepared$responders),
  sampleSize = as_count(prepared$sampleSize)
)
validate_arms(raw_arms)
validate_arms(prepared)
stopifnot(setequal(raw_arms$treatment, names(lookup)),
          setequal(prepared$treatment, names(lookup)))

# Compare the archived database with the actual prepared analysis input.
# Include the study and drug IDs as well as both integer counts.
arm_key <- function(x) {
  paste(x$study, x$treatment, x$sampleSize, x$responders, sep = "|")
}
stopifnot(identical(sort(arm_key(raw_arms)), sort(arm_key(prepared))))

# Match whole trials, not individual arms in isolation.
# Sorting within each trial makes the comparison insensitive to arm order.
prepared_named <- prepared
prepared_named$treatment <- unname(lookup[prepared$treatment])
validate_arms(prepared_named)

trial_keys <- function(x) {
  arms <- paste(x$treatment, x$sampleSize, x$responders, sep = "|")
  vapply(split(arms, x$study),
         function(a) paste(sort(a), collapse = " ; "),
         character(1))
}

s2_keys <- trial_keys(published_arms)
input_keys <- trial_keys(prepared_named)
stopifnot(length(s2_keys) == 87L, length(input_keys) == 87L)

# The signatures are unique in these datasets. Refuse ambiguous matches.
stopifnot(!anyDuplicated(s2_keys), !anyDuplicated(input_keys))
matched_ids <- match(unname(s2_keys), unname(input_keys))

if (anyNA(matched_ids) || anyDuplicated(matched_ids)) {
  print(data.frame(Table_S2_row = names(s2_keys)[is.na(matched_ids)],
                   signature = unname(s2_keys[is.na(matched_ids)])))
  stop("Table S2 and the prepared analysis input do not match.", call. = FALSE)
}
stopifnot(identical(sort(unname(s2_keys)), sort(unname(input_keys))),
          setequal(unique(published_arms$treatment), unique(prepared_named$treatment)),
          sum(published_arms$sampleSize) == sum(prepared$sampleSize),
          sum(published_arms$responders) == sum(prepared$responders))

# Save a study-level crosswalk for independent inspection.
crosswalk <- data.frame(
  Table_S2_row = match(names(s2_keys), published_id),
  Table_S2_study = published$Study[match(names(s2_keys), published_id)],
  nmadb_study = names(input_keys)[matched_ids],
  matched = TRUE
)
crosswalk <- crosswalk[order(crosswalk$Table_S2_row), ]
output_dir <- file.path("reproduced", "data_verification")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(crosswalk, file.path(output_dir, "TableS2_study_matches.csv"),
          row.names = FALSE)

cat("PASS: archived nmadb data and prepared gemtc input agree.\n",
    "PASS: all 87 studies and 174 treatment arms match Table S2.\n",
    "Treatments: ", length(unique(prepared$treatment)), "\n",
    "Patients evaluated: ", sum(prepared$sampleSize), "\n",
    "Patients achieving remission: ", sum(prepared$responders), "\n",
    "Study crosswalk saved to: ", output_dir, "\n", sep = "")
