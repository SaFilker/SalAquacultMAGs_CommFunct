## -----------------------------------------------------------
## 0. packages
## -----------------------------------------------------------
library(dplyr)
library(tidyr)
library(vegan)
library(pheatmap)


##############################################################
###################### Figure 6 ##############################
##############################################################

# -----------------------------
# 1) Load MAG count data, taxonomy-based
# -----------------------------
data <- read.csv("MAG_taxo_table.csv", head=TRUE, row.names=1, check.names = FALSE)
si <- read.csv2("metadata.csv", head=TRUE)


# -----------------------------
# 2) Prepare data
# -----------------------------

data <- data[order(data$genus), ]

data %>%
  dplyr::count(genus, sort = TRUE)

data_genus <- data[!(is.na(data$genus)), ]

genusdata_summarized <- data_genus %>%
  group_by(genus) %>%
  summarise(across(where(is.numeric), \(x) sum(x, na.rm = TRUE)))


df <- genusdata_summarized
df$global_abundance <- rowSums(df[ , -1])


# -----------------------------
# 3) Extract top 50 genera
# -----------------------------

rank_df <- df %>%
  arrange(desc(global_abundance)) %>%
  mutate(rank = row_number())

top50 <- rank_df %>% filter(rank <= 50)


# -----------------------------
# 4) Prepare heatmap input
# -----------------------------

heatmap_df <- df %>%
  filter(genus %in% top50$genus) %>%
  dplyr::select(genus, dplyr::everything(), -global_abundance) %>%
  arrange(match(genus, top50$genus))

mat <- as.matrix(heatmap_df[ , -1])
rownames(mat) <- heatmap_df$genus

si_sorted <- si %>%
  rename(geographic_location = sample) %>%
  mutate(geographic_location = factor(geographic_location, levels = c("NOR", "SCO")),
         EQ = factor(EQ, levels = c(1,2,3,4,5))) %>%
  arrange(geographic_location, EQ)

ordered_samples <- si_sorted$sample_id
ordered_samples <- ordered_samples[ordered_samples %in% colnames(mat)]

mat <- mat[ , ordered_samples]
mat_t <- t(mat)

ann_df <- si_sorted %>%
  dplyr::select(sample_id, geographic_location, EQ) %>%
  column_to_rownames("sample_id")


# -----------------------------
# 5) Colour scheme
# -----------------------------
ann_colors <- list(
  geographic_location = c("NOR" = "#A6BDD7",
                        "SCO" = "#999999"),
  EQ = c("1" = "#4F7942",
         "2" = "#7FBF7F",
         "3" = "#F5E96B",
         "4" = "#E6A65B",
         "5" = "#D95F5F")
)


# -----------------------------
# 6) Plot heatmap
# -----------------------------

pheatmap(mat_t,
         scale = "row",
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         annotation_row = ann_df,
         annotation_colors = ann_colors,
         border_color = NA,
         show_rownames = FALSE,
         show_colnames = TRUE,
         fontsize=12,
         fontsize_col = 10,
         breaks = seq(-1, 2, length.out = 100))

