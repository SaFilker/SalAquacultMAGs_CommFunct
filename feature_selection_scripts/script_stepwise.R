library(tidyverse)
library(mixlm)
library(midiv)
source("myforward.R")


#################
### The data
###
sample.tbl <- read_delim("sample_data_sco-lars.csv", delim = ";") |> 
  arrange(geo_loc, EQ) |> 
  mutate(subset = rep(1:10, length.out = n()))
abd.tbl <- read_delim("ScoNor_MAGs_Ko_abund.csv", delim = ",")
abd.mat <- abd.tbl |> 
  column_to_rownames("ko_id") |> 
  as.matrix() |> 
  t()
abd.mat <- abd.mat / rowSums(abd.mat)
data.tbl <- abd.mat |> 
  as.data.frame() |> 
  rownames_to_column("sample_id") |> 
  full_join(sample.tbl |> select(sample_id, EQ, subset), by = "sample_id") |> 
  relocate(sample_id, EQ, subset)


########################
### Forward selection
###
dta.tbl <- data.tbl |> 
  select(-sample_id, -subset)
X <- dta.tbl |> 
  select(starts_with("K")) |> 
  as.matrix()
csd <- apply(X, 2, sd)
X <- X[,csd > 0]
X.clr <- t(apply(X, 1, clr, n.pseudo = 1e-10))


dt.tbl <- dta.tbl |>
  select(EQ) |>
  bind_cols(as.data.frame(X.clr))
fs.lst <- myWideForward(EQ~., data = dt.tbl, alpha = 0.05)
select.tbl <- data.frame(feature = names(fs.lst$p.values),
                         p_value = fs.lst$p.values) |>
  slice(1:(n()-1))
write_tsv(select.tbl, file = "forward_pvalue.tsv")
