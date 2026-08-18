## -----------------------------------------------------------
## 0. packages
## -----------------------------------------------------------
library(dplyr)
library(tidyr)
library(vegan)
library(ggplot)



##############################################################
###################### Figure 2 ##############################
##############################################################

# -----------------------------
# 1) Load MAG count data 
# -----------------------------
data <- read.csv("MAG_table.csv", head=TRUE, row.names=1, check.names = FALSE)
si <- read.csv2("metadata.csv", head=TRUE)


### ------------------------------------------------------------
### 2) Bray–Curtis distance
### ------------------------------------------------------------

data_t <- data |>
  t() |>
  as.data.frame()

data_hell <- decostand(data_t, method = "hellinger")

set.seed(123)
nmds <- metaMDS(data_hell, distance="bray",k=2, trymax=100)

nmds$stress


### ------------------------------------------------------------
### 3) Plot
### ------------------------------------------------------------

scores_df <- as.data.frame(scores(nmds, display = "sites"))
scores_df$sample_id <- rownames(scores_df)

plot_df <- merge(scores_df, si, by = "sample_id")

ggplot(plot_df, aes(x = NMDS1, y = NMDS2,
                    color = factor(EQ),
                    shape = factor(sample))) +
  geom_point(size = 3) +
  scale_color_manual(
    values = c(
      "1" = "#4F7942",
      "2" = "#7FBF7F",
      "3" = "#F5E96B",
      "4" = "#E6A65B",
      "5" = "#D95F5F")
  ) +
  scale_shape_manual(
    values = c(
      "SCO" = 16,
      "NOR" = 17
    )
  ) +
  labs(
    color = "EQ",
    shape = "geographic location",
  )



##############################################################
###################### Figure 3 ##############################
##############################################################

# -----------------------------
# 1) Load MAG count data, taxonomy-based
# -----------------------------
data <- read.csv("MAG_taxo_table.csv", head=TRUE, row.names=1, check.names = FALSE)
si <- read.csv2("metadata.csv", head=TRUE)


### ------------------------------------------------------------
### 2) GENUS level
### ------------------------------------------------------------

data <- data[order(data$genus), ]
data %>%
  dplyr::count(genus, sort = TRUE)
data_genus <- data[!(is.na(data$genus)), ]

#collate all same genera
genusdata_summarized <- data_genus %>%
  group_by(genus) %>%
  summarise(across(where(is.numeric), \(x) sum(x, na.rm = TRUE)))


### ------------------------------------------------------------
### 3) Bray–Curtis distance
### ------------------------------------------------------------

data_genus <- genusdata_summarized[ , 2:214]
datag_t <- as.data.frame(t(data_genus))

datag_relab <-decostand(datag_t,"hellinger")

set.seed(123)
nmds <- metaMDS(datag_relab, distance="bray", binary=FALSE, trymax=100)
nmds$stress


### ------------------------------------------------------------
### 4) Plot
### ------------------------------------------------------------

scores_df <- as.data.frame(scores(nmds, display = "sites"))
scores_df$sample_id <- rownames(scores_df)

plot_df <- merge(scores_df, si, by = "sample_id")


ggplot(plot_df, aes(x = NMDS1, y = NMDS2)) +
  stat_ellipse(
    aes(color = sample),
    type = "t",
    level = 0.95,
    linewidth = 0.9,
    alpha = 1
  ) +
  geom_point(
    aes(color = factor(EQ), shape = sample),
    size = 3
  ) +
  scale_color_manual(values = c(
    "1" = "#4F7942",
    "2" = "#7FBF7F",
    "3" = "#F5E96B",
    "4" = "#E6A65B",
    "5" = "#D95F5F",
    "SCO" = "black",
    "NOR" = "black"
  )) +
  scale_shape_manual(values = c("SCO" = 16, "NOR" = 17)
  )



### ------------------------------------------------------------
### 5) FAMILY level
### ------------------------------------------------------------

data <- data[order(data$family), ]
data %>%
  dplyr::count(family, sort = TRUE)
data_family <- data[!(is.na(data$family)), ]

#collate all same genera
familydata_summarized <- data_family %>%
  group_by(family) %>%
  summarise(across(where(is.numeric), \(x) sum(x, na.rm = TRUE)))


### ------------------------------------------------------------
### 6) Bray–Curtis distance
### ------------------------------------------------------------

data_family <- familydata_summarized[ , 2:214]
dataf_t <- as.data.frame(t(data_family))

datag_relab <-decostand(datag_t,"hellinger")

##run NMDS
set.seed(123)
nmds <- metaMDS(datag_relab, distance="bray", binary=FALSE, trymax=100)
nmds$stress


### ------------------------------------------------------------
### 7) Plot
### ------------------------------------------------------------

scores_df <- as.data.frame(scores(nmds, display = "sites"))
scores_df$sample_id <- rownames(scores_df)

plot_df <- merge(scores_df, si, by = "sample_id")


ggplot(plot_df, aes(x = NMDS1, y = NMDS2)) +
  stat_ellipse(
    aes(color = sample),
    type = "t",
    level = 0.95,
    linewidth = 0.9,
    alpha = 1
  ) +
  geom_point(
    aes(color = factor(EQ), shape = sample),
    size = 3
  ) +
  scale_color_manual(values = c(
    "1" = "#4F7942",
    "2" = "#7FBF7F",
    "3" = "#F5E96B",
    "4" = "#E6A65B",
    "5" = "#D95F5F",
    "SCO" = "black",
    "NOR" = "black"
  )) +
  scale_shape_manual(values = c("SCO" = 16, "NOR" = 17)
  )



### ------------------------------------------------------------
### 8) ORDER level
### ------------------------------------------------------------

data <- data[order(data$order), ]
data %>%
  dplyr::count(order, sort = TRUE)
data_order <- data[!(is.na(data$order)), ]

#collate all same genera
orderdata_summarized <- data_order %>%
  group_by(order) %>%
  summarise(across(where(is.numeric), \(x) sum(x, na.rm = TRUE)))


### ------------------------------------------------------------
### 9) Bray–Curtis distance
### ------------------------------------------------------------

data_order <- orderdata_summarized[ , 2:214]
datao_t <- as.data.frame(t(data_order))

datao_relab <-decostand(datao_t,"hellinger")

##run NMDS
set.seed(123)
nmds <- metaMDS(datao_relab, distance="bray", binary=FALSE, trymax=100)
nmds$stress


### ------------------------------------------------------------
### 10) Plot
### ------------------------------------------------------------

scores_df <- as.data.frame(scores(nmds, display = "sites"))
scores_df$sample_id <- rownames(scores_df)

plot_df <- merge(scores_df, si, by = "sample_id")


ggplot(plot_df, aes(x = NMDS1, y = NMDS2)) +
  stat_ellipse(
    aes(color = sample),
    type = "t",
    level = 0.95,
    linewidth = 0.9,
    alpha = 1
  ) +
  geom_point(
    aes(color = factor(EQ), shape = sample),
    size = 3
  ) +
  scale_color_manual(values = c(
    "1" = "#4F7942",
    "2" = "#7FBF7F",
    "3" = "#F5E96B",
    "4" = "#E6A65B",
    "5" = "#D95F5F",
    "SCO" = "black",
    "NOR" = "black"
  )) +
  scale_shape_manual(values = c("SCO" = 16, "NOR" = 17)
  )




##############################################################
###################### Figure 4 ##############################
##############################################################

# -----------------------------
# 1) Load MAG count data, KO-based
# -----------------------------
ko_mat <- read.csv("ScoNor_MAGs_Ko_abund.csv", head=TRUE, row.names=1, check.names = FALSE)
si <- read.csv2("metadata.csv", head=TRUE)


### ------------------------------------------------------------
### 2) Bray–Curtis distance
### ------------------------------------------------------------

ko_mat_t <- t(ko_mat) |>
  as.data.frame()

ko_mat_relab <-decostand(ko_mat_t,"hellinger")

set.seed(123)
nmds <- metaMDS(ko_mat_relab, distance="bray",k=2, trymax=100)
nmds$stress


### ------------------------------------------------------------
### 3) Plot
### ------------------------------------------------------------

scores_df <- as.data.frame(scores(nmds, display = "sites"))
scores_df$sample_id <- rownames(scores_df)

plot_df <- merge(scores_df, si, by = "sample_id")


ggplot(plot_df, aes(x = NMDS1, y = NMDS2,
                    color = factor(EQ),
                    shape = factor(sample))) +
  geom_point(size = 3) +
  scale_color_manual(
    values = c(
      "1" = "#4F7942",
      "2" = "#7FBF7F",
      "3" = "#F5E96B",
      "4" = "#E6A65B",
      "5" = "#D95F5F")
  ) +
  scale_shape_manual(
    values = c(
      "SCO" = 16,
      "NOR" = 17
    )
  ) +
  labs(
    color = "EQ",
    shape = "geographic location",
  )




##############################################################
###################### Figure 5 ##############################
##############################################################

# -----------------------------
# 1) Load MAG feature data, KO-based
# -----------------------------
f10 <- read.csv("top10_abund.csv", head=TRUE, row.names=1, check.names = FALSE)
f20 <- read.csv("top20_abund.csv", head=TRUE, row.names=1, check.names = FALSE)
f30 <- read.csv("top20_abund.csv", head=TRUE, row.names=1, check.names = FALSE)
si <- read.csv2("metadata.csv", head=TRUE)


### ------------------------------------------------------------
### 2) Bray–Curtis distance
### ------------------------------------------------------------

f30_t <- f30 |>
  t() |>
  as.data.frame()

f30_relab <-decostand(f30_t,"hellinger")

set.seed(123)
nmds <- metaMDS(f30_relab, distance="bray",k=2, trymax=100)
nmds$stress


### ------------------------------------------------------------
### 3) Plot
### ------------------------------------------------------------

scores_df <- as.data.frame(scores(nmds, display = "sites"))
scores_df$sample_id <- rownames(scores_df)

plot_df <- merge(scores_df, si, by = "sample_id")


ggplot(plot_df, aes(x = NMDS1, y = NMDS2,
                    color = factor(EQ),
                    shape = factor(sample))) +
  geom_point(size = 3) +
  scale_color_manual(
    values = c(
      "1" = "#4F7942",
      "2" = "#7FBF7F",
      "3" = "#F5E96B",
      "4" = "#E6A65B",
      "5" = "#D95F5F")
  ) +
  scale_shape_manual(
    values = c(
      "SCO" = 16,
      "NOR" = 17
    )
  ) +
  labs(
    color = "EQ",
    shape = "geographic location",
  )
