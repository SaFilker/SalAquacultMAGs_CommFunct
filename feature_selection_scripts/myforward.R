myWideForward <- function (formula, data, alpha = 0.2, force.in = NULL){
  cl <- match.call()
  mf <- match.call(expand.dots = FALSE)
  m <- match(c("formula", "data"), names(mf), 0L)
  mf <- mf[c(1L, m)]
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())
  p <- ncol(mf) - 1
  N <- nrow(mf)
  varLeft <- colnames(mf)[-1]
  varIncluded <- character()
  formulaIncluded <- update(formula, ~1)
  if (!is.null(force.in)) {
    for (i in 1:length(force.in)) {
      formulaIncluded <- update(formulaIncluded, paste(". ~ .+", 
                                                       force.in[i]))
      varLeft <- setdiff(varLeft, force.in[i])
    }
  }
  modPre <- lm(formulaIncluded, data = data)
  pInclusion <- numeric()
  forcedIn <- ifelse(!is.null(force.in), length(force.in), 0)
  for (i in 1:min(N - 1 - forcedIn, p - forcedIn)) {
    cat("Have selected", length(pInclusion), "features\n")
    pThis <- numeric(length(varLeft))
    names(pThis) <- varLeft
    for (varThis in varLeft) {
      varCurrent <- c(varIncluded, varThis)
      currFormula <- update(formulaIncluded, paste(". ~ . +", varThis))
      mod <- lm(currFormula, data = data)
      pThis[varThis] <- anova(modPre, mod)$`Pr(>F)`[2]
      pThis[varThis] <- base::ifelse(is.na(pThis[varThis]), 1, pThis[varThis])
    }
    pInclusion <- c(pInclusion, min(pThis))
    if (length(pThis) > 1 && any(!is.na(pThis) & any(pThis < alpha))) {
      varIncluded <- c(varIncluded, names(which.min(pThis)))
      varLeft <- setdiff(varLeft, names(which.min(pThis)))
      formulaIncluded <- update(formulaIncluded, paste(". ~ .+", names(which.min(pThis))))
      names(pInclusion)[length(pInclusion)] <- names(which.min(pThis))
      modPre <- lm(formulaIncluded, data = data)
    }
    else {
      if (any(!is.na(pThis))) {
        if (all(pThis >= alpha)) {
          names(pInclusion)[length(pInclusion)] <- paste("(", names(which.min(pThis)), ")", sep = "")
        }
        else {
          formulaIncluded <- update(formulaIncluded, 
                                    paste(". ~ .+", names(which.min(pThis))))
          names(pInclusion)[length(pInclusion)] <- names(which.min(pThis))
          modPre <- lm(formulaIncluded, data = data)
        }
      }
      else {
        pInclusion <- pInclusion[1:(length(pInclusion) - 1)]
      }
      (break)()
    }
  }
  object <- list(model = modPre, p.values = pInclusion)
  class(object) <- c("WF", "list")
  return(object)
}