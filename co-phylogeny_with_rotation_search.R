############################################################
# Minimal cophylogeny script with mapping/name-change support
############################################################

# ---- Install dependencies if missing ----
if (!requireNamespace("ape", quietly = TRUE)) install.packages("ape")
if (!requireNamespace("phytools", quietly = TRUE)) install.packages("phytools")

library(ape)
library(phytools)

# ---- USER INPUTS ----
file1 <- "/Users/pjoglekar/Library/CloudStorage/OneDrive-NorthCarolinaStateUniversity/AOV_paper/trimmed_midpoint_newick.txt" # Newick file for Tree 1
file2 <- "/Users/pjoglekar/Library/CloudStorage/OneDrive-NorthCarolinaStateUniversity/AOV_paper/midpoint_portal.trimmed.clu.treefile.txt" # Newick file for Tree 2
mapping_file <- "/Users/pjoglekar/Library/CloudStorage/OneDrive-NorthCarolinaStateUniversity/AOV_paper/UpdatedNonXapPhage_GenomeList2.txt" # tab-delimited with columns: genome, genome_name
out_svg <- "optimized_cophylogeny_portal.svg"
reps <- 100 # Number of random rotation replicates

# ---- Normalization / mapping helpers ----
normalize_label <- function(x) {
  x <- trimws(as.character(x))
  x <- tolower(x)
  x <- sub("^xanthomonas phage\\s+", "", x)
  x <- sub("^>", "", x)
  x <- sub("\\.[0-9]+$", "", x)
  x <- gsub("\\s+", " ", x)
  x
}

# ---- Helper: decode \\uXXXX escapes to actual unicode characters ----
decode_unicode_escapes <- function(vec) {
  vapply(vec, function(s) {
    s <- as.character(s)
    m <- gregexpr("\\\\u[0-9A-Fa-f]{4}", s, perl = TRUE)
    if (identical(m[[1]][1], -1L)) {
      return(s)
    }
    matches <- regmatches(s, m)[[1]]
    if (length(matches) == 0) {
      return(s)
    }
    repls <- vapply(matches, function(p) {
      intToUtf8(strtoi(sub("\\\\u", "", p), 16L))
    }, FUN.VALUE = "")
    regmatches(s, m) <- list(repls)
    s
  }, FUN.VALUE = "")
}
if (!file.exists(mapping_file)) stop("Mapping file not found: ", mapping_file)
map_df <- read.delim(mapping_file, header = TRUE, stringsAsFactors = FALSE, sep = "\t")
if (!all(c("genome", "genome_name") %in% colnames(map_df))) {
  stop("Mapping file must contain columns named 'genome' and 'genome_name'.")
}
# Decode any \uXXXX escapes that might be present in the mapping names
map_df$genome_name <- decode_unicode_escapes(map_df$genome_name)

map_vec <- setNames(map_df$genome_name, map_df$genome)
norm_keys <- vapply(map_df$genome, normalize_label, FUN.VALUE = "")
first_occ <- !duplicated(norm_keys)
map_norm <- setNames(map_df$genome_name[first_occ], norm_keys[first_occ])

mapped_name_for <- function(lbl) {
  lbl_chr <- trimws(as.character(lbl))
  res <- vapply(lbl_chr, FUN.VALUE = "", FUN = function(x) {
    if (x %in% names(map_vec)) {
      return(map_vec[[x]])
    }
    nx <- normalize_label(x)
    if (nx %in% names(map_norm)) {
      return(map_norm[[nx]])
    }
    return(NA_character_)
  })
  res[is.na(res) | res == ""] <- NA_character_
  res
}

# --- Replace occurrences of 'XapPhi' with the Greek phi variant 'Xapϕ' ---
# Perform a case-sensitive replacement in the mapping names and write back
# a UTF-8 version of the mapping file (keep a .bak of the original file).
if (any(grepl("XapPhi", map_df$genome_name, fixed = TRUE))) {
  nchanged <- sum(grepl("XapPhi", map_df$genome_name, fixed = TRUE))
  message("Replacing ", nchanged, " occurrences of 'XapPhi' -> 'Xapϕ' in mapping names")
  map_df$genome_name <- gsub("XapPhi", "Xapϕ", map_df$genome_name, fixed = TRUE)

  # update in-memory maps too
  map_vec <- setNames(map_df$genome_name, map_df$genome)
  map_norm <- setNames(map_df$genome_name[first_occ], norm_keys[first_occ])

  # write a backup of the original mapping file and then overwrite with UTF-8
  try(
    {
      bak <- paste0(mapping_file, ".bak")
      if (!file.exists(bak)) file.copy(mapping_file, bak)
      write.table(map_df, file = mapping_file, sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
      message("Wrote updated mapping to ", mapping_file, " (backup at ", bak, ")")
    },
    silent = TRUE
  )
}

# ---- LOAD TREES ----
tr1 <- read.tree(file1)
tr2 <- read.tree(file2)

# ---- Relabel tips using mapping (if mapping exists) ----
relabel_with_map <- function(tr) {
  orig <- tr$tip.label
  new <- vapply(orig, function(x) {
    mn <- mapped_name_for(x)
    if (!is.na(mn)) {
      return(mn)
    }
    return(trimws(as.character(x)))
  }, FUN.VALUE = "")
  tr$tip.label <- new
  tr
}

tr1 <- relabel_with_map(tr1)
tr2 <- relabel_with_map(tr2)

# Some inputs may still contain literal "XapPhi" or \u escapes in tip labels
# ensure tip labels use the real Greek phi and decode any \uXXXX sequences
tr1$tip.label <- decode_unicode_escapes(tr1$tip.label)
tr2$tip.label <- decode_unicode_escapes(tr2$tip.label)
tr1$tip.label <- gsub("XapPhi", "Xapϕ", tr1$tip.label, fixed = TRUE)
tr2$tip.label <- gsub("XapPhi", "Xapϕ", tr2$tip.label, fixed = TRUE)

# ---- PRUNE TO COMMON TIPS ----
common_tips <- intersect(tr1$tip.label, tr2$tip.label)
message(
  "After relabeling: tree1 tips = ", length(tr1$tip.label),
  "; tree2 tips = ", length(tr2$tip.label), "; shared = ", length(common_tips)
)
if (length(common_tips) < 3) stop("Need at least 3 common taxa shared between the trees.")

tr1p <- drop.tip(tr1, setdiff(tr1$tip.label, common_tips))
tr2p <- drop.tip(tr2, setdiff(tr2$tip.label, common_tips))

# ---- MULTIPLE RANDOM ROTATIONS ----
message("Running multiple rotations (", reps, " replicates) ...")

best_coph <- NULL
best_score <- Inf

for (i in seq_len(reps)) {
  res <- tryCatch(
    phytools::cophylo(tr1p, tr2p, rotate = TRUE, method = "random"),
    error = function(e) {
      message("cophylo() error at iteration ", i, ": ", conditionMessage(e))
      return(NULL)
    }
  )
  if (is.null(res)) next
  s <- NA_real_
  if (!is.null(attr(res, "link.score"))) {
    s <- as.numeric(attr(res, "link.score"))
  } else {
    l1 <- res$trees[[1]]$tip.label
    l2 <- res$trees[[2]]$tip.label
    pos <- match(l1, l2)
    valid <- which(!is.na(pos))
    if (length(valid) >= 2) {
      pos <- pos[valid]
      inv <- 0L
      for (a in seq_len(length(pos) - 1)) inv <- inv + sum(pos[a] > pos[(a + 1):length(pos)])
      s <- as.numeric(inv)
    } else {
      s <- Inf
    }
  }

  if (is.finite(s) && s < best_score) {
    best_score <- s
    best_coph <- res
  }

  if (i %% 10 == 0) message("  Completed ", i, " / ", reps, " replicates")
}

message("Best link.score = ", round(best_score, 3))

# ---- PLOT BEST CONFIGURATION ----
if (is.null(best_coph)) stop("No valid cophylo result was produced.")

svg(out_svg, width = 10, height = 8)
plot(best_coph,
  fsize = 0.7,
  link.type = "curved",
  link.lwd = 1.2,
  link.col = "grey60",
  main = paste("Optimized Cophylogeny (", reps, " rotations)", sep = "")
)
dev.off()

cat("Saved optimized cophylogeny to:", out_svg, "\n")
