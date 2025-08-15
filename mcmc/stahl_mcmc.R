CHROMS <- setNames( 1:20, c(paste0("chr", 1:19),"chrX") )
NCHROM <- length(CHROMS)

## calculate log-likelihood for data given (nu, p) under Stahl model from `xoi`
loglik <- function(nu, p, xoloc, chrlen, max_conv = 10, integr_tol = 1e-6, max_subd = 100, min_subd = 10) {
  
  ## Input comes as list of meiotic products which should be "unrolled" such that data from
  ## multiple individuals is just concatenated.
  n_chroms <- as.integer( length(xoloc) )
  n_xo <- as.integer( sapply(xoloc, length) )
  
  ## chromosome lengths should arrive already matched up to meiotic products
  if (n_chroms != length(chrlen)) {
    stop("Mismatch between data (meiotic products) and chromosome lenghts.")
  }
  
  result <- .C("R_stahl_loglik",
               n_chroms, # how many meiotic products
               n_xo, # how many crossovers per meiotic product
               as.double( unlist(xoloc)/100 ), # convert to Morgans
               as.double( chrlen/100 ), # convert to Morgans
               1L, # how many values of nu -- by construction, just one
               as.double(nu),
               as.double(p),
               loglik = 0.0, # just one loglik since just one value of nu
               as.integer(max_conv),
               as.double(integr_tol),
               as.integer(max_subd), 
               as.integer(min_subd),
               0L, # logical flag: chromosome lengths are NOT all same
               PACKAGE="xoi")
  
  return(result$loglik)
  
}

## calculate log-likelihood for data given (nu, p) under Stahl model from `xoi`
## in this case, group input by chromosome to save re-computation of part of likelihood function
loglik_bychrom <- function(nu, p, xoloc_bychrom, chromwise = FALSE, chrom_groups = NULL,
                           max_conv = 10, integr_tol = 1e-6, max_subd = 100, min_subd = 10) {
  
  ll <- 0.0
  for (chrom in names(xoloc_bychrom$chrlen)) {
    
    ## Input comes as list of meiotic products which should be "unrolled" such that data from
    ## multiple individuals is just concatenated.
    these_xoloc <- xoloc_bychrom$xoloc[[chrom]]
    n_chroms <- as.integer( length(these_xoloc) )
    n_xo <- as.integer( sapply(these_xoloc, length) )
    this_chrlen <- rep( xoloc_bychrom$chrlen[[chrom]], n_chroms )
    #this_chrlen <- xoloc_bychrom$chrlen[[chrom]]
    #message("calculating likelihood for ", n_chroms, " meiotic products with ", sum(n_xo),
    #		" crossovers for ", chrom, " (", this_chrlen[1], " cM)")
    
    ## if (nu,p) are estimated separately for each chromosome, use those
    if (!is.null(chromwise)) {
      ## first look up parameter group for this chromosome
      idx <- chrom_groups[ CHROMS[chrom] ]
      #message(" chromosome '", chrom, "' : index ", CHROMS[chrom], " : group ", idx)
      nu <- chromwise$nu[idx]
      p <- chromwise$p[idx]
    }
    
    if (is.na(p))
      p <- 0
    
    #message("calculating likelihood for ", chrom, " with p = ", p, " ; nu = ", nu)
    
    result <- .C("R_stahl_loglik",
                 n_chroms, # how many meiotic products
                 n_xo, # how many crossovers per meiotic product
                 as.double( unlist(these_xoloc)/100 ), # convert to Morgans
                 as.double( this_chrlen/100 ), # convert to Morgans
                 1L, # how many values of nu -- by construction, just one
                 as.double(nu),
                 as.double(p),
                 loglik = 0.0, # just one loglik since just one value of nu
                 as.integer(max_conv),
                 as.double(integr_tol),
                 as.integer(max_subd), 
                 as.integer(min_subd),
                 1L, # logical flag: chromosome lengths ARE all same
                 PACKAGE="xoi")
    
    ll <- ll + result$loglik
    
  }
  
  return(ll)
  
}

## (log)prior prob at current values of theta
logprior <- function(theta, mu = NULL, sigma = NULL, ...) {
  
  if (is.null(mu))
    mu <- rep(0, length(theta))
  if (is.null(sigma))
    sigma <- diag(length(theta))
  
  #print("theta = ")
  #print(theta)
  #print("mu = ")
  #print(mu)
  #print("Sigma = ")
  #print(sigma)
  
  which_keep <- diag(sigma) != 0 & !is.na(theta)
  #print("keeps = ")
  #print(which_keep)
  theta <- theta[ ,which_keep, drop=FALSE ]
  sigma <- sigma[ which_keep,which_keep, drop=FALSE ]
  mu <- mu[ which_keep ] 
  
  #print("after pruning ...")
  #print(theta)
  #print(mu)
  #print(sigma)
  
  lp <- mvtnorm::dmvnorm(theta, mean = mu, sigma = sigma, log = TRUE)
  #print(lp)
  return(lp)
  
}

## proposal distribution
## multivariate gaussian, centered on current values of theta
proposal <- function(theta, Sigma, ...) {
  
  #Sigma <- sigma*diag(length(theta))
  x <- mvtnorm::rmvnorm(1, mean = theta, sigma = Sigma)
  #print(x)
  return(x)
  
}

#' Set up variables for hierarchical model using formula notation
.prep_data_splits <- function(formula, subj, xoloc, chrlen, ...) {
  
  M <- model.matrix(formula, subj)
  nn <- colnames(M)
  grouper <- apply(M, 1, paste0, collapse = "")
  k <- ncol(M)
  rez <- list( subj = split.data.frame(subj, grouper),
               design = split.data.frame(M, grouper),
               coefs = nn,
               k = k )
  
  ## once subjects are grouped based on design matrix, now extract corresponding meiotic products
  ## NB: assume that all subjects have same sex and therefore same genetic map
  data <- vector("list", length( rez$subj ))
  pb <- txtProgressBar(max = length(data), style = 3)
  for (ii in seq_along(data)) {
    
    iids <- rez$subj[[ii]]$iid
    sex <- rez$subj[[ii]]$sex[1]
    
    if ( !all(iids %in% names(xoloc)) )
      stop("Some of the supplied iids not found in breaks")
    
    these_xoloc <- Reduce("c", xoloc[ iids ])
    these_chrlen <- chrlen[[sex]][ names(these_xoloc) ]
    data[[ii]] <- list(xoloc = these_xoloc, chrlen = these_chrlen)
    
    ## now split it up by chromosome
    uu <- names(these_xoloc)
    by_chrom <- list( xoloc = split(unname(these_xoloc), uu) )
    by_chrom$chrlen <- chrlen[[sex]][ names(by_chrom$xoloc) ]
    data[[ii]]$by_chrom <- by_chrom
    
    setTxtProgressBar(pb, ii)
    
  }
  
  rez$data <- data
  
  return(rez)
  
}

#' Calculate log-likelihood in each split (under current and proposed `nu`); sum them up
.splitwise_loglik <- function(obj, theta, chromwise = FALSE, chrom_groups = NULL, n_chrom_groups = NULL, ...) {
  
  k <- obj$k
  ll <- rep(0.0, length(obj$data))
  for (ii in seq_along(obj$data)) {
    
    ## if (nu,p) are being estimated chromosome-wise, need to do more bookkeeping
    nu_curr <- NA_real_
    p_curr <- NA_real_
    if (chromwise) {
      
      if (is.null(n_chrom_groups)) {
        stop("Number of parameter groups not specified.")
      }
      
      ## OLD VERSION ##
      # nu_chromwise <- setNames( vector("numeric", NCHROM), names(CHROMS) )
      # p_chromwise <- setNames( vector("numeric", NCHROM), names(CHROMS) )
      # for (chrom in CHROMS) {
      #   chrom_offset <- 2*k*(chrom-1)
      #   nu_chromwise[chrom] <- exp( obj$design[[ii]][1,] %*% theta[ (chrom_offset+1):(chrom_offset+k) ] )
      #   p_chromwise[chrom] <- inv_logit( obj$design[[ii]][1,] %*% theta[ (chrom_offset+1+k):(chrom_offset+k+k) ] )
      # }
      # params_chromwise <- list(nu = nu_chromwise, p = p_chromwise)
      
      nu_chromwise <- vector("numeric", n_chrom_groups)
      p_chromwise <- vector("numeric", n_chrom_groups)
      GROUPS <- seq_len(n_chrom_groups)
      for (gg in GROUPS) {
        group_offset <- 2*k*(gg-1)
        nu_chromwise[gg] <- exp( obj$design[[ii]][1,] %*% theta[ (group_offset+1):(group_offset+k) ] )
        p_chromwise[gg] <- inv_logit( obj$design[[ii]][1,] %*% theta[ (group_offset+1+k):(group_offset+k+k) ] )
      }
      params_chromwise <- list(nu = nu_chromwise, p = p_chromwise)
    }
    else {
      nu_curr <- exp(obj$design[[ii]][1,] %*% theta[ 1:k ])
      p_curr <- inv_logit(obj$design[[ii]][1,] %*% theta[ k+1:k ])
      params_chromwise <- NULL
    }
    
    #message("nu_curr = ", nu_curr, " at index = ", ii)
    #message("p_curr = ", p_curr, " at index = ", ii)
    #print(params_chromwise)
    #ll_this <- loglik(nu_curr, p_curr, obj$data[[ii]]$xoloc, obj$data[[ii]]$chrlen)
    ll_this <- loglik_bychrom(nu_curr, p_curr, obj$data[[ii]]$by_chrom,
                              chromwise = params_chromwise, chrom_groups = chrom_groups)
    ll[ii] <- ll_this
  }
  lltot <- sum(ll)
  return(lltot)
  
}

# Metropolis-Hastings MCMC function
do_mcmc <- function(fm, subj, xoloc, chrlen, num_iterations, intercept_mu = 2.5, intercept_p = -2.0,
                    proposal_sigma = 0.5, prior_sigma = 0.5,
                    null_model = FALSE, no_escape = FALSE, chromwise = FALSE, chrom_groups = NULL,
                    do_inference = TRUE) {
  
  # prepare data
  fm <- as.formula(fm)
  #fm <- formula(~ sex)
  #fm <- formula(~ 0 + sex:parents_ss)
  data_split <- .prep_data_splits(fm, subj, xoloc, chrlen)
  k <- data_split$k
  ntot <- sum( sapply(data_split$subj, nrow) )
  
  ## show overview of input data
  message("")
  message("Covariates for design matrix (formula): ", fm)
  message("")
  message("--- Summary of input data: ", k, " groupings (", ntot, " subjects) --")
  ssz <- tibble(n_ind = rep(0L, k), n_chrom = rep(0L, k))
  for (ii in seq_len(k)) {
    ssz$n_ind[ii] <- nrow(data_split$subj[[ii]])
    ssz$n_chrom[ii] <- length(data_split$data[[ii]]$xoloc)
    message("   grouping: ", paste0(data_split$design[[ii]][1,], collapse = ""))
    message("      ", ssz$n_ind[ii], " subjects" )
    message("      ", ssz$n_chrom[ii], " meiotic products" )
  }
  message("")
  
  # prepare containers for MCMC trace (to store sampled values)
  if (!chromwise) {
    mm <- 1
    message("Fitting model with GLOBAL interference parameters")
  }
  else {
    
    these_chr <- lapply(xoloc, names) %>% Reduce(union, .)
    m <- length(these_chr)
    
    message("Fitting model with CHROMOSOME-WISE interference parameters (beware curse of dimensionality)")
    message("There are ", m, " chromosomes represented [ ", paste0(these_chr, collapse = ","), " ]")
   
    ## map sets of chromosome(s) onto parameters
    if (is.null(chrom_groups)) {
      chr_idx <- seq(1,m)
    }
    else {
      chr_idx <- rep(0,m)
      for (ii in seq_along(chrom_groups)) {
        chr_idx[ chrom_groups[[ii]] ] <- ii
      }
    }
    
    mm <- length(unique(chr_idx))
    message("There are ", mm, " parameter groups; mapping of chromosomes onto parameter groups as follows: ")
    for (ii in seq_along(chr_idx)) {
      message("  chr", ii, " --> ", chr_idx[ii])
    }
    message("")
     
  }
  
  chain <- matrix(0.0, ncol = 2*k*mm, nrow = num_iterations) 
  ll <- numeric(num_iterations) # save log-likelihoods
  
  ## NB: ONLY FULL MODEL ACTUALLY WORKS NOW
  # define parameter covariance matrix
  # under "null" (intercept-only) model, only the intercept term varies and others are fixed at zero
  # under "full" model, all parameters can vary
  if (null_model) {
    stop("NOT IMPLEMENTED YET")
    Sigma_prior <- 0*diag(2*k)
    Sigma_prior[1,1] <- prior_sigma
    Sigma_prop <- 0*diag(2*k)
    Sigma_prop[1,1] <- proposal_sigma
    message("Fitting NULL MODEL")
  }
  else {
    Sigma_prior <- prior_sigma*diag(2*k*mm)
    Sigma_prop <- proposal_sigma*diag(2*k*mm)
  }
  
  # draw initial values for theta
  nu_prior <- c(intercept_mu, rep(0, k-1))
  p_prior <- c(intercept_p, rep(0, k-1))
  if (no_escape) {
    message("Fitting model without interference escape")
    p_prior <- rep(NA_real_, k)
  }
  mu_prior <- rep( c(nu_prior, p_prior), mm )
  initial_value <- mvtnorm::rmvnorm(1, mu_prior, Sigma_prior)
  
  current <- initial_value # Initial state
  
  message("Prior mean: mu = ", intercept_mu, "; p = ", intercept_p)
  message("   ", sum(!is.na(mu_prior)), " parameters to estimate")
  message("Prior covariance = ")
  print(Sigma_prior)
  message("")
  message("Proposal covariance = ")
  print(Sigma_prop)
  message("")
  
  ll_curr <- .splitwise_loglik(data_split, current, chromwise = chromwise, chrom_groups = chr_idx, n_chrom_groups = mm) # current log-likelihood
  message("Initial theta = [", paste0(round(current, 2), collapse = " "), "] , loglik = ", ll_curr)
  
  if (!do_inference) {
    message("")
    message("This was just a dry run. Exiting now.")
    message("")
    quit(save = "no", runLast = FALSE)
  }
  
  did_accept <- 0
  last_accept <- 1
  t_last <- Sys.time()
  ii_last <- 0
  for (ii in 1:num_iterations) {
    
    if (ii %% 10 == 0) {
      
      t_now <- Sys.time()
      t_diff <- difftime(t_last, t_now, units = "secs")/(ii_last-ii)
      message(" ... iter ", ii, " : theta = [", paste0(round(current, 2), collapse = " "), "] , loglik = ", ll_curr)
      message("      ", round(t_diff, 3), " secs per iteration ; cumulative accept = ", round(did_accept/ii, 4),
              " ; last accept at iteration ", last_accept)
      
      ii_last <- ii
      t_last <- t_now
      
    }
    
    # Generate a proposal from the proposal distribution
    proposed <- proposal(current, Sigma_prop)
    
    # log-likelihood of proposed value
    ll_prop <- .splitwise_loglik(data_split, proposed, chromwise = chromwise, chrom_groups = chr_idx, n_chrom_groups = mm)
    
    # Calculate acceptance probability
    acceptance_prob <- min(1.0, exp((ll_prop + logprior(proposed, mu_prior, Sigma_prior))
                                    - (ll_curr + logprior(current, mu_prior, Sigma_prior))))
    
    if (is.na(acceptance_prob))
      acceptance_prob <- 0
    
    # Accept or reject the proposed value
    if (runif(1) < acceptance_prob) {
      last_accept <- ii
      chain[ii,] <- proposed
      ll[ii] <- ll_prop
      current <- proposed
      ll_curr <- ll_prop
      did_accept <- did_accept + 1
    } else {
      chain[ii,] <- current
      ll[ii] <- ll_curr
    }
    
  }
  
  message("Acceptance prob = ", did_accept / num_iterations)
  rez <- list(
    intercept_mu = intercept_mu,
    prior_sigma = Sigma_prior,
    proposal_sigma = Sigma_prop,
    trace = chain,
    loglik = ll,
    acceptance_prop = did_accept/num_iterations,
    data = data_split,
    sample_sizes = ssz,
    no_escape = no_escape,
    chromwise = chromwise )
  
  return(rez)
  
}

logit <- function(x) {
  log(x / (1-x))
}

inv_logit <- function(x) {
  1 / (1 + exp(-x))
}
