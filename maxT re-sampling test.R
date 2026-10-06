## based on permutation testing and max-T method described in:
### Janssen (1997) "Studentized permutation tests for non-i.i.d. hypotheses and the generalized Behrens-Fisher problem"
### Westfall & Young (1993) "Resampling‑based multiple testing: Examples and methods for p‑value adjustment" 
### Romano & Wolf (2005) "Exact and Approximate Stepdown Methods for Multiple Hypothesis Testing"
### Pesarin & Salmaso (2010) "Permutation Tests for Complex Data: Theory, Applications and Software"
### Neubert & Brunner (2007) "A studentized permutation test for the non-parametric Behrens–Fisher problem"
### Conover & Iman (1981) "Rank Transformations as a Bridge Between Parametric and Nonparametric Statistics"
### Zimmerman & Zumbo (1993) "Rank Transformations and the Power of the Student t Test and Welch t' Test for Non-Normal Populations With Unequal Variances"
### Chung & Romano (2013) "Exact and asymptotically robust permutation tests"

perm_maxT <- function(data,
                      formula,
                      n_resamples = 10000, 
                      seed = 1325, 
                      stat = c("welch", "BM", "wilcox"),
                      resampling = c("permutation", "wild", "bootstrap"),
                      wild_method = c("rademacher", "mammen"),
                      correction = c("maxT", "fdr"),
                      label = NULL,
                      parallel = FALSE,
                      nCores = future::availableCores() - 1) {
  
  set.seed(seed)
  
  ## set statistic
  stat <- match.arg(stat)
  
  resampling <- match.arg(resampling)
  
  correction <- match.arg(correction)
  
  if (resampling == "permutation") {
    wild_method <- NULL 
  } else {
    wild_method <- match.arg(wild_method)
  }
  
  ## packages
  if (!requireNamespace("permuco", quietly = TRUE))
    stop("Package 'permuco' is required.")
  
  if (!requireNamespace("ASSISTant", quietly = TRUE))
    stop("Package 'ASSISTant' is required.")
  
  if (parallel) {
    if (!requireNamespace("future", quietly = TRUE))
      install.packages("future")
    if (!requireNamespace("future.apply", quietly = TRUE))
      install.packages("future.apply")
  }
  
  ## exact data
  mf <- model.frame(formula, data)
  value <- mf[[1]]
  group <- factor(mf[[2]])
  
  ## wild weights if using
  if (resampling == "wild") {
    
    r_ij <- value - mean(value) 
  
    calculate_weights <- function(n, type) {
      if (type == "rademacher") {
        sample(c(-1, 1), n, replace = TRUE)
      } else {
        a <- (1 - sqrt(5)) / 2
        b <- (1 + sqrt(5)) / 2
        p <- (sqrt(5) + 1) / (2 * sqrt(5))
        sample(c(a, b), n, replace = TRUE, prob = c(p, 1 - p))
      }
    }
  }
  
  if (!is.null(label)) {
    Comparison <- data[[label]]
    Comparison_name <- unique(Comparison)[1]
  }
  
  ## groups
  groups <- levels(group)
  
  if (length(groups) == 2) {
    
    comparisons <- list(c(groups[1], groups[2]))
    two_sample <- TRUE
    
  } else if (length(groups) > 2) {
    
    comparisons <- combn(groups, 2, simplify = FALSE)
    two_sample <- FALSE
    
  } else {
    stop("Need at least two groups for testing.")
  }
  
  
  if(stat != "welch" && resampling == "wild")
    stop("wild bootstrap with rank based methods are not supported")
  
  ## statistic calculation 
  stat_fun <- switch(
    stat,
    
    ## welch on raw data
    welch = function(x1, x2) {
      n1 <- length(x1); n2 <- length(x2)
      s1 <- var(x1); s2 <- var(x2)
      (mean(x1) - mean(x2)) / sqrt(s1 / n1 + s2 / n2)
    },
    
    ## Brunner–Munzel (rank-based, studentized)
    BM = function(x1, x2) {
      
      # Compute ranks
      r1 <- rank(x1, ties.method = "average")
      r2 <- rank(x2, ties.method = "average")
      r <- rank(c(x1, x2), ties.method = "average")
      
      # Group means of pooled ranks
      n1 <- length(x1); n2 <- length(x2)
      m1 <- mean(r[1:n1]); m2 <- mean(r[(n1+1):(n1+n2)])
      
      # residual variances
      v1 <- sum( (r[1:n1] - r1 - m1 + (n1 + 1)/2)^2 ) / 
        (n1 - 1)
      
      v2 <- sum( (r[(n1+1):(n1+n2)] - r2 - m2 + (n2 + 1)/2)^2 ) / 
        (n2 - 1)
      
      # BM statistic
      W <- n1 * n2 * (m2 - m1) / (n1 + n2) / sqrt(n1 * v1 + n2 * v2)
      
      #W <- as.numeric(lawstat::brunner.munzel.test(x1, x2)$statistic)
      if (is.infinite(W) || is.na(W)) warning("Brunner–Munzel statistic returned NA or Inf for one or more comparisons. Check your groups (e.g., complete separation or very small n).")
      W
      
    },
    
    ## wilcoxon with standardized statistic
    wilcox = function(x1, x2) {
      as.numeric(ASSISTant::wilcoxon(x1, x2))
    }
    
  )
  
  ## observed statistic
  obs_t <- sapply(comparisons, function(cmp){
    x1 <- value[group == cmp[1]]
    x2 <- value[group == cmp[2]]
    stat_fun(x1, x2)
  })
  
  names(obs_t) <- sapply(comparisons, function(cmp) 
    paste(cmp, collapse = " - "))
  
  ## resampling method
  resample_method <- function() {
    if (resampling == "permutation") {
      perm_group <- factor(sample(group), levels = groups)
      sapply(comparisons, function(cmp) {
        x1 <- value[perm_group == cmp[1]]
        x2 <- value[perm_group == cmp[2]]
        stat_fun(x1, x2)
      })
    } else if (resampling == "wild") {
      w <- calculate_weights(length(r_ij), wild_method)
      
      value_star <- mean(value) + w * r_ij
      
      
      sapply(comparisons, function(cmp) {
        x1 <- value_star[group == cmp[1]]
        x2 <- value_star[group == cmp[2]]
        stat_fun(x1, x2)
      })
    }
    else if (resampling == "bootstrap") {
      
      pooled <- value
  sapply(comparisons, function(cmp) {
    x1 <- sample(pooled, size = sum(group == cmp[1]), replace = TRUE)
    x2 <- sample(pooled, size = sum(group == cmp[2]), replace = TRUE)
    stat_fun(x1, x2)
  })
    } 
    }
  
  
  
  ## re-sampling method here
  if (parallel) {
    oldPlan <- future::plan() # reset to baseline after computation is done
    on.exit(future::plan(oldPlan), add = TRUE)
    future::plan(future::multisession, workers = nCores) # parallel
    
    resamp_mat <- future.apply::future_sapply(
      seq_len(n_resamples),
      function(p) resample_method(),
      future.seed = TRUE
    )
    
    resamp_mat <- matrix(resamp_mat, 
                         nrow = n_resamples, 
                         ncol = length(comparisons), 
                         byrow = TRUE)
    
  } else {
    
    resamp_mat <- matrix(NA, nrow = n_resamples, ncol = length(comparisons))
    
    for (p in seq_len(n_resamples)) {
      resamp_mat[p, ] <- resample_method()
    }
    
    
  }
  
  colnames(resamp_mat) <- names(obs_t)
  
  ## observed is required as first row
  resamp_mat_full <- rbind(obs_t, resamp_mat)
  
  ## p-value method
  if (two_sample) {
    
    t_perm <- resamp_mat
    t_obs  <- obs_t
    pvalue <- (1 + colSums(abs(t_perm) >= abs(t_obs))) / (1 + n_resamples)
    
  } else if (correction == "maxT") {
    
    pvalue <- as.numeric(
      permuco::compute_stepdownmaxT(resamp_mat_full, alternative = "two.sided")$main[,2]
    )
    
  } else if (correction == "fdr") {
    
    t_perm <- resamp_mat
    t_obs  <- obs_t
    
    raw_pvalue <- sapply(seq_along(t_obs), function(j) {
      (1 + sum(abs(t_perm[, j]) >= abs(t_obs[j]))) / (1 + n_resamples)
    })
    names(raw_pvalue) <- names(t_obs)
    
    pvalue <- p.adjust(raw_pvalue, method = "BH")
    
  }
  
  ## add significance marker
  star <- ifelse(pvalue < 0.0001, "****",
                 ifelse(pvalue < 0.001, "***",
                        ifelse(pvalue < 0.01, "**",
                               ifelse(pvalue < 0.05, "*", "ns"))))
  
  ## results
  res <- data.frame(Contrast = names(obs_t),
                    statistic = obs_t,
                    pval = pvalue,
                    signif = star
                    )
  
  ## add comparison if it is present
  if (!is.null(label)) {
    res$Comparison <- rep(Comparison_name, nrow(res))
    res <- res[, c("Comparison", "Contrast", "statistic", "pval", "signif")]
  }
  
  rownames(res) <- NULL
  res
  
}

## Apply across all
results <- lapply(dataList, perm_maxT)

results

## save results
for (i in 1:length(results)) {
  openxlsx::write.xlsx(x = results[[i]],
                       file = ".xlsx")
}