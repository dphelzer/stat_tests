#' Extract marginal covariance matrix from a fitted lmer model
#'
#' @param fit A fitted lmerMod object
#' @return An n x n positive definite marginal covariance matrix V = ZGZ' + R
#'
#' @details
#' Constructs the marginal covariance matrix implied by the lmer model.
#' Works with any combination of random intercepts, random slopes, or both,
#' and with multiple grouping factors.
#'
#' Theory:
#'   V = ZGZ' + R
#'   Z : n x q random effects design matrix
#'   G : q x q block diagonal variance-covariance matrix of random effects
#'   R : n x n diagonal residual covariance (sigma^2 * I)

extractMarginalCov <- function(fit) {
  
  stopifnot(inherits(fit, "lmerMod"))
  
  if (isSingular(fit)) {
    message(
      "Note: singular fit detected. Check VarCorr(fit) for zero variance ",
      "components. V may still be positive definite."
    )
  }
  
  # Z: random effects design matrix (n x q)
  Z     <- getME(fit, "Z")
  flist <- getME(fit, "flist")
  
  # G: block diagonal variance-covariance matrix of random effects (q x q)
  vc_list  <- VarCorr(fit)
  G_blocks <- lapply(names(vc_list), function(grp) {
    vc_mat   <- as.matrix(vc_list[[grp]])
    n_levels <- nlevels(flist[[grp]])
    do.call(bdiag, rep(list(vc_mat), n_levels))
  })
  G <- as.matrix(do.call(bdiag, G_blocks))
  
  # R: residual covariance (n x n)
  n <- nrow(getME(fit, "X"))
  R <- diag(sigma(fit)^2, n)
  
  # V = ZGZ' + R
  V <- as.matrix(Z %*% G %*% t(Z)) + R
  
  # Validate
  eig <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  if (!all(eig > 0)) {
    warning(
      "V is not positive definite. Minimum eigenvalue: ", round(min(eig), 8),
      "\nConsider regularization: V <- V + epsilon * diag(nrow(V))"
    )
  } else {
    message("V is positive definite. Condition number: ", 
            round(max(eig) / min(eig), 2))
  }
  
  return(V)
}


## use this an cov input to rrpp

# for example

### Not run, showing example usage ####
# fit_rrpp <- lm.rrpp(
#   
#   ## define model
#   y ~ Group,
#   
#   ## block by data clusters
#   block = df$block,
#   
#   ## input the covariance matrix constructed above
#   Cov = cov_mat,
#   
#   ## set for reproducibility
#   seed = NULL,
#   
#   ## do not fit the full model, use the null model residuals
#   full.resid = FALSE,
#   
#   ## runs on all cores but one
#   Parallel = TRUE,
#   
#   ## number of permutations
#   iter = 9999,
#   
#   ## residual randomizaiton
#   RRPP = TRUE
# )
# 
# 
# ## results
# anove(fit_rrpp)

## results should be similar as permutes::permmodels(fit),
## where fit is a lmer object