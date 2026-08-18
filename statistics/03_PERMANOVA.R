##############################################################
###################### Permanova #############################
##############################################################


## -----------------------------------------------------------
## 0. packages
## -----------------------------------------------------------
library(dplyr)
library(tidyr)
library(vegan)


# -----------------------------
# 1) Load MAG count data
# -----------------------------
data <- read.csv("MAG_table.csv", head=TRUE, row.names=1, check.names = FALSE)
si <- read.csv2("metadata.csv", head=TRUE)


# -----------------------------
# 2) Prepare data
# -----------------------------
data_t <- t(data)
dist_bc <- vegdist(data_t, method = "bray")


# extract sample names from dist_bc
if(inherits(dist_bc, "dist")) {
  dist_obj <- dist_bc
  sample_names <- attr(dist_obj, "Labels")
} else if(is.matrix(dist_bc)) {
  # if square matrix, convert to dist
  if(nrow(dist_bc) != ncol(dist_bc)) stop("dist_bc is a matrix but not square.")
  sample_names <- rownames(dist_bc)
  dist_obj <- as.dist(as.matrix(dist_bc))
} else {
  stop("dist_rare must be a 'dist' object or a square matrix.")
}

# check sample id matching
si$sample_id <- as.character(si$sample_id)
missing_in_si <- setdiff(sample_names, si$sample_id)
missing_in_dist <- setdiff(si$sample_id, sample_names)

if(length(missing_in_si) > 0) {
  stop("These samples are present in dist_rare but missing in si$sample_id: ",
       paste(missing_in_si, collapse = ", "))
}
if(length(missing_in_dist) > 0) {
  warning("These samples are present in si but not in dist_rare and will be ignored: ",
          paste(head(missing_in_dist, 10), collapse = ", "),
          if(length(missing_in_dist) > 10) " ...")
  si <- si %>% filter(sample_id %in% sample_names)
}

# reorder si to match dist labels
si_ord <- si %>% dplyr::slice(match(sample_names, sample_id))


# -----------------------------
# 3) Betadisper
# -----------------------------
factors <- c("sample", "EQ")
betadisper_out <- list()

cat("\n--- Betadisper tests (homogeneity of dispersion) ---\n")
for(f in factors) {
  grp <- si_ord[[f]]
  if(length(unique(na.omit(grp))) < 2) {
    cat(sprintf("Factor '%s' has <2 groups; skipping betadisper.\n", f))
    next
  }
  bd <- betadisper(dist_obj, grp)
  bt <- permutest(bd, permutations = 999)
  betadisper_out[[f]] <- list(betadisper = bd, permutest = bt)
  cat(sprintf("\nFactor: %s\n", f))
  print(bt)
}


# -----------------------------
# 4) PERMANOVA (adonis2)
# -----------------------------

adonis_mod <- adonis2(dist_obj ~ EQ + sample,
                      data = si_ord,
                      permutations = 999,
                      by = "margin")

cat("\n--- adonis2 results ---\n")
print(adonis_mod)