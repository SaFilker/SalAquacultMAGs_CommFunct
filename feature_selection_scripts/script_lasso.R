library(tidyverse)
library(midiv)
library(glmnet)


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
### LASSO regression
###
X <- data.tbl |> 
  select(starts_with("K")) |> 
  as.matrix()
rownames(X) <- data.tbl$sample_id
y <- data.tbl |> 
  select(EQ) |> 
  as.matrix()
X.clr <- t(apply(X, 1, clr, n.pseudo = 1e-10))


predict.tbl <- data.frame(segment = sample.tbl$subset,
                          EQ = y,
                          EQ_hat = -1)
folds <- unique(sample.tbl$subset)
select.tbl <- data.frame(fold = folds,
                         cv.MSE = 1000,
                         n_train = 0,
                         n_test = 0,
                         n_selected = 0) |> 
  mutate(betas = vector("list", length(folds)))
for(i in 1:length(folds)){
  cat("Fold", i, "out of", length(folds), "...")
  idx <- which(sample.tbl$subset == folds[i])
  Xtr <- X.clr[-idx,]
  ytr <- y[-idx]
  foldids <- as.integer(factor(sample.tbl$subset[-idx]))
  Xtst <- X.clr[idx,]
  
  cv.obj <- cv.glmnet(x = Xtr, y = ytr, foldid = foldids)
  
  predict.tbl$EQ_hat[idx] <- predict(cv.obj, newx = Xtst)
  beta.hat <- cv.obj$glmnet.fit$beta[,cv.obj$index[2]]
  beta.hat <- beta.hat[which(beta.hat != 0)]
  cat("selected", length(beta.hat), "features...\n")
  select.tbl$betas[[i]] <- beta.hat
  select.tbl$cv.MSE[i] <- cv.obj$cvm[cv.obj$index[2]]
  select.tbl$n_train[i] <- length(ytr)
  select.tbl$n_test[i] <- length(idx)
  select.tbl$n_selected[i] <- length(beta.hat)
}

selected <- unlist(lapply(select.tbl$betas, names))
st <- sort(table(selected), decreasing = T)
frequency.tbl <- data.frame(feature = names(st),
                            frequency = as.numeric(st)/10)
write_tsv(frequency.tbl, file = "lasso_frequency.tsv")

