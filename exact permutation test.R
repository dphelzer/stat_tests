# permutation test ####
exactPermTest <- function(formula, 
                   data, 
                   stat = c("welch", "welch_rank", "BM")) {
  
  stat <- match.arg(stat)
  
  ## response and grouping variables
  mf <- model.frame(formula, data)
  
  ## use ranks?
  if(stat == "welch_rank") {
    y <- rank(mf[[1]], ties.method = "average")
  } else {
    y <- mf[[1]]   # response variable
  }

  g <- mf[[2]]   # grouping variable
  
  lev <- levels(factor(g))
  
  # Check that grouping variable has exactly 2 levels
  if(length(unique(lev)) != 2) stop("Grouping variable must have exactly 2 levels")
  
  # Split y according to group
  x1 <- y[g == lev[1]] # first group
  x2 <- y[g == lev[2]] # second group
  
  # Combine all values
  N <- c(x1, x2)
  n1 <- length(x1)
  n2 <- length(x2)
  
  # Generate all combinations
  combs <- combn(length(N), n1)
  
  # Observed t-statistic
  stat_fun <- switch(
    
    stat,
    
    welch = function(x1, x2) {
      
      ( mean(x1) - mean(x2) ) /
        ( sqrt( (var(x1)/n1) + (var(x2)/n2) ) )
      
    },
    
    welch_rank = function(x1, x2) {
      
      ( mean(x1) - mean(x2) ) /
        ( sqrt( (var(x1)/n1) + (var(x2)/n2) ) )
    },
    
    BM = function(x1, x2) {
      
      # Compute ranks
      r1 <- rank(x1, ties.method = "average")
      r2 <- rank(x2, ties.method = "average")
      r <- rank(c(x1, x2), ties.method = "average")
      
      # Group means of pooled ranks
      m1 <- mean(r[1:n1])
      m2 <- mean(r[(n1+1):(n1+n2)])
      
      # Residual variances
      v1 <- sum((r[1:n1] - r1 - m1 + (n1 + 1)/2)^2) / (n1 - 1)
      v2 <- sum((r[(n1+1):(n1+n2)] - r2 - m2 + (n2 + 1)/2)^2) / (n2 - 1)
      
      # BM statistic
      W <- n1 * n2 * (m2 - m1) / (n1 + n2) / sqrt(n1 * v1 + n2 * v2)
      W
      
      #if (is.infinite(W) || is.na(W)) stop("Brunner–Munzel statistic returned NA or Inf for one or more comparisons. Check your groups (e.g., complete separation or very small n).")
      
    }
    
    
  )
  
  obs <- stat_fun(x1, x2)
  
  # Permutation distribution
  perm_dist <- apply(combs, 2, function(idx) {
    A <- N[idx]
    B <- N[-idx]
    stat_fun(A, B)
  })
  
  list(
    observed = obs,
    pvalue = mean(abs(perm_dist) >= abs(obs)),
    dist = perm_dist
  )
}


## pairwise ####
pairwiseExactPermTest <- function(formula, data, stat = "welch") {
  
  mf <- model.frame(formula, data)
  yname <- names(mf)[1]
  gname <- names(mf)[2]
  
  groups <- levels(factor(mf[[2]]))
  pairs <- combn(groups, 2, simplify = FALSE)
  
  results <- lapply(pairs, function(p) {
    
    subdat <- data[data[[gname]] %in% p, ]
    subdat[[gname]] <- droplevels(subdat[[gname]])
    
    res <- exactPermTest(
      as.formula(paste(yname, "~", gname)),
      data = subdat,
      stat = stat
    )
    
    data.frame(
      group1 = p[1],
      group2 = p[2],
      statistic = res$observed,
      pvalue = res$pvalue
    )
  })
  
  do.call(rbind, results)
}

