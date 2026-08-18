library(tidyverse)
library(randomForest)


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



############################
### Random forest regression
###
X <- data.tbl |> 
  select(starts_with("K")) |> 
  as.matrix()
rownames(X) <- data.tbl$sample_id
y <- data.tbl |> 
  select(EQ) |> 
  as.matrix()
lst <- randomForest(x = X, y = y, importance = T)
importance.tbl <- lst$importance |> 
  as.data.frame() |> 
  rownames_to_column("feature") |> 
  arrange(desc(`%IncMSE`))
mse0 <- min(lst$mse)


# #######################################
# ### Testing the top 10-20-30 features
# ###
# X10 <- data.tbl |> 
#   select(all_of(imp.tbl$feature[1:10])) |> 
#   as.matrix()
# lst10 <- randomForest(x = X10, y = y, importance = T)
# mse10 <- min(lst10$mse)
# 
# X20 <- data.tbl |> 
#   select(all_of(imp.tbl$feature[1:20])) |> 
#   as.matrix()
# lst20 <- randomForest(x = X20, y = y, importance = T)
# mse20 <- min(lst20$mse)
# 
# X30 <- data.tbl |> 
#   select(all_of(imp.tbl$feature[1:30])) |> 
#   as.matrix()
# lst30 <- randomForest(x = X30, y = y, importance = T)
# mse30 <- min(lst30$mse)

write_tsv(importance.tbl, file = "randomforest_importance.tsv")

