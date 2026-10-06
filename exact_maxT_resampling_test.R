## based on permutation testing and max-T method described in:
### Janssen (1997) "Studentized permutation tests for non-i.i.d. hypotheses and the generalized Behrens-Fisher problem"
### Westfall & Young (1993) "Resampling‑based multiple testing: Examples and methods for p‑value adjustment"
### Romano & Wolf (2005) "Exact and Approximate Stepdown Methods for Multiple Hypothesis Testing"
### Pesarin & Salmaso (2010) "Permutation Tests for Complex Data: Theory, Applications and Software"
### Neubert & Brunner (2007) "A studentized permutation test for the non-parametric Behrens–Fisher problem"
### Conover & Iman (1981) "Rank Transformations as a Bridge Between Parametric and Nonparametric Statistics"
### Zimmerman & Zumbo (1993) "Rank Transformations and the Power of the Student t Test and Welch t' Test for Non-Normal Populations With Unequal Variances"
### Chung & Romano (2013) "Exact and asymptotically robust permutation tests"

.exact_indicators_3group <- function(N, sizes, groups) {
  n1 <- sizes[1]; n2 <- sizes[2]
  g1_idx <- combn(N, n1); n_k <- ncol(g1_idx)
  comb2_local <- combn(N - n1, n2); n_m <- ncol(comb2_local)
  n_exact <- n_k * n_m
  
  IND1_base <- matrix(0L, nrow = n_k, ncol = N)
  IND1_base[cbind(rep(seq_len(n_k), each = n1), as.vector(g1_idx))] <- 1L
  IND1 <- IND1_base[rep(seq_len(n_k), each = n_m), , drop = FALSE]
  
  IND2 <- matrix(0L, nrow = n_exact, ncol = N)
  row_start <- 1L
  for (k in seq_len(n_k)) {
    remaining <- setdiff(seq_len(N), g1_idx[, k])
    g2_mat <- matrix(remaining[comb2_local], nrow = n2)
    rows <- row_start:(row_start + n_m - 1L)
    IND2[cbind(rep(rows, each = n2), as.vector(g2_mat))] <- 1L
    row_start <- row_start + n_m
  }
  IND3 <- 1L - IND1 - IND2
  setNames(list(IND1, IND2, IND3), groups)
}

.exact_indicators_general <- function(N, sizes, groups) {
  build <- function(universe, sizes) {
    M <- length(universe)
    if (length(sizes) == 1) {
      IND <- matrix(0L, nrow = 1, ncol = N); IND[1, universe] <- 1L
      return(list(IND))
    }
    n1 <- sizes[1]; idx1 <- combn(M, n1); n_k <- ncol(idx1)
    sub_results <- vector("list", n_k); n_local_each <- integer(n_k)
    for (k in seq_len(n_k)) {
      g1u <- universe[idx1[, k]]; rem <- setdiff(universe, g1u)
      sub_results[[k]] <- build(rem, sizes[-1])
      n_local_each[k] <- nrow(sub_results[[k]][[1]])
    }
    n_total <- sum(n_local_each)
    IND_this <- matrix(0L, nrow = n_total, ncol = N); row_start <- 1L
    for (k in seq_len(n_k)) {
      nk <- n_local_each[k]; rows <- row_start:(row_start + nk - 1L)
      IND_this[rows, universe[idx1[, k]]] <- 1L; row_start <- row_start + nk
    }
    IND_rest <- lapply(seq_len(length(sizes) - 1),
                       function(g) do.call(rbind, lapply(sub_results, `[[`, g)))
    c(list(IND_this), IND_rest)
  }
  setNames(build(seq_len(N), sizes), groups)
}

## Builds one N-wide 0/1 indicator matrix per group; n_exact rows total
## (n_exact = N! / prod(size_g!)). Dispatches to the fast path for K==3.
build_exact_indicators <- function(group) {
  groups <- levels(group)
  sizes  <- as.integer(table(group)[groups])
  N <- length(group)
  n_exact <- factorial(N) / prod(factorial(sizes))
  if (n_exact > 2e6) {
    warning(sprintf(
      "Exact enumeration has %.0f arrangements -- this may be slow/memory-heavy. Consider Monte Carlo instead.",
      n_exact))
  }
  if (length(groups) == 3) {
    .exact_indicators_3group(N, sizes, groups)
  } else {
    .exact_indicators_general(N, sizes, groups)
  }
}

## Group mean/var/n across ALL exact arrangements at once via matrix algebra.
.vectorized_group_stats <- function(value, IND) {
  n_g    <- rowSums(IND)
  sum1   <- as.vector(IND %*% value)
  sum2   <- as.vector(IND %*% (value^2))
  mean_g <- sum1 / n_g
  var_g  <- (sum2 - n_g * mean_g^2) / (n_g - 1)
  list(mean = mean_g, var = var_g, n = n_g)
}

## Fully vectorized exact Welch statistic across all comparisons and all arrangements.
exact_welch_matrix <- function(value, group, comparisons) {
  IND <- build_exact_indicators(group)
  stats_per_group <- lapply(IND, function(m) .vectorized_group_stats(value, m))
  n_exact <- nrow(IND[[1]])
  out <- matrix(NA_real_, nrow = n_exact, ncol = length(comparisons))
  colnames(out) <- sapply(comparisons, paste, collapse = " - ")
  for (j in seq_along(comparisons)) {
    g1 <- comparisons[[j]][1]; g2 <- comparisons[[j]][2]
    s1 <- stats_per_group[[g1]]; s2 <- stats_per_group[[g2]]
    out[, j] <- (s1$mean - s2$mean) / sqrt(s1$var / s1$n + s2$var / s2$n)
  }
  out
}

## For non-Welch stats (BM, wilcox) under exact resampling: loop over exact
## arrangements. Still exact (not Monte Carlo), just not matrix-vectorized --
## rank statistics don't reduce to matrix multiplication the way mean/var do.
exact_general_matrix <- function(value, group, comparisons, stat_fun) {
  IND <- build_exact_indicators(group)
  n_exact <- nrow(IND[[1]])
  groups <- names(IND)
  out <- matrix(NA_real_, nrow = n_exact, ncol = length(comparisons))
  colnames(out) <- sapply(comparisons, paste, collapse = " - ")
  for (p in seq_len(n_exact)) {
    lbl <- character(length(value))
    for (g in groups) lbl[IND[[g]][p, ] == 1] <- g
    perm_group <- factor(lbl, levels = groups)
    out[p, ] <- sapply(comparisons, function(cmp) {
      x1 <- value[perm_group == cmp[1]]; x2 <- value[perm_group == cmp[2]]
      stat_fun(x1, x2)
    })
  }
  out
}


perm_maxT <- function(data,
                      formula,
                      n_resamples = 10000,
                      seed = 1325,
                      stat = c("welch", "BM", "wilcox"),
                      resampling = c("permutation", "wild", "bootstrap", "exact"),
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
  
  if (resampling %in% c("permutation", "exact")) {
    wild_method <- NULL
  } else if (resampling == "wild") {
    wild_method <- match.arg(wild_method)
  } else {
    wild_method <- NULL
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
  
  if(stat != "welch" && resampling == "exact")
    message("Note: exact enumeration for stat = '", stat,
            "' uses a per-arrangement loop (still exact, not Monte Carlo, ",
            "but not matrix-vectorized like 'welch'). This may be slow for large n_exact.")
  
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
  ## Monte Carlo
  ## used for permutation/wild/bootstrap
  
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
  if (resampling == "exact") {
    
    # override permutation if exact is possible
    if (stat == "welch") {
      resamp_mat <- exact_welch_matrix(value, group, comparisons)
    } else {
      resamp_mat <- exact_general_matrix(value, group, comparisons, stat_fun)
    }
    n_resamples <- nrow(resamp_mat)
    
  } else if (parallel) {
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
  ## Note: for resampling == "exact", the observed labeling is already one
  ## of the enumerated rows in resamp_mat, so the classic Monte Carlo "+1"
  ## smoothing (a finite-sample correction for the fact that the observed
  ## statistic itself counts as one more draw under H0) is not needed
  ## p = mean(...) is already an exact, unbiased p-value. We keep the +1
  ## form for "permutation"/"wild"/"bootstrap" since those are Monte Carlo
  ## approximations
  if (two_sample) {
    
    t_perm <- resamp_mat
    t_obs  <- obs_t
    
    if (resampling == "exact") {
      pvalue <- sapply(seq_along(t_obs), function(j) {
        mean(abs(t_perm[, j]) >= abs(t_obs[j]) - 1e-10)
      })
      names(pvalue) <- names(t_obs)
    } else {
      pvalue <- (1 + colSums(abs(t_perm) >= abs(t_obs))) / (1 + n_resamples)
    }
    
  } else if (correction == "maxT") {
    
    pvalue <- as.numeric(
      permuco::compute_stepdownmaxT(resamp_mat_full, alternative = "two.sided")$main[,2]
    )
    
  } else if (correction == "fdr") {
    
    t_perm <- resamp_mat
    t_obs  <- obs_t
    
    if (resampling == "exact") {
      raw_pvalue <- sapply(seq_along(t_obs), function(j) {
        mean(abs(t_perm[, j]) >= abs(t_obs[j]) - 1e-10)
      })
    } else {
      raw_pvalue <- sapply(seq_along(t_obs), function(j) {
        (1 + sum(abs(t_perm[, j]) >= abs(t_obs[j]))) / (1 + n_resamples)
      })
    }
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
# results <- lapply(dataList, perm_maxT)
#
# results
#
# ## save results
# for (i in 1:length(results)) {
#   openxlsx::write.xlsx(x = results[[i]],
#                        file = ".xlsx")
# }