CHROMS <- setNames( 1:20, c(paste0("chr", 1:19),"chrX") )
NCHROM <- length(CHROMS)

## function to process MCMC result into object that returns both estimates in terms of original covariates
## (like `predict()` for a linear model) and the actual coefficient estimates (to allow post-hoc contrasts)
process_mcmc_result <- function(ff, chains = LETTERS[1:4], covars = c("age","cross"), chromwise = FALSE,
								thin_factor = 1, burnin = 0, ...) {
	
	coefs_nu <- tibble()
	coefs_p <- tibble()
	df <- tibble()
	ll <- vector("numeric", 0L)
	
	if (thin_factor < 1) {
		thin_factor <- as.integer(1/thin_factor)
	}
	
	message("Discarding first ", burnin, " iterations as burnin.")
	message("Thinning by factor of ", thin_factor, ".")
	
	for (cc in chains) {
		ff_f <- paste0(ff, "_", cc, ".rds")
		if (!file.exists(ff_f)) {
		  message("  ** skipping ", ff_f, " which does not exist ...")
		  next
		}
		message("reading ", ff_f, " ...")
		xx <- readRDS(ff_f)
		
		k <- xx$data$k
		
		if (chromwise) {
			message("  processing chromosome-wise ...")
			m <- ncol(xx$trace)/(2*k)
		}
		else {
			m <- 1
		}
		
		if ( ncol(xx$trace) != 2*k*m ) {
			stop("Acutal and expected number of model parameters do not match.")
		}
		
		iter <- seq_len(nrow(xx$trace))
		idx_keep <- (iter > burnin) & (iter %% thin_factor == 0)
		ll <- c(ll, xx$loglik[ idx_keep ])
		
		for (jj in 1:m) {
			
			if (m == 1)
				this_chrom <- NULL
			else 
				this_chrom <- names(CHROMS)[jj]
			
			chrom_offset <- 2*k*(jj-1)
			trace_nu <- xx$trace[ ,chrom_offset+1:k,drop=FALSE ]
			trace_p <- xx$trace[ ,chrom_offset+k+1:k,drop=FALSE ]
			
			colnames(trace_nu) <- xx$data$coefs
			colnames(trace_p) <- xx$data$coefs
			
			for (ii in 1:length(xx$data$data)) {
				d <- xx$data$subj[[ii]][1,]
				this_nu <- as.vector(trace_nu %*% xx$data$design[[ii]][1,])
				this_p <- as.vector(trace_p %*% xx$data$design[[ii]][1,])
				
				this_df <- tibble(nu = this_nu[ idx_keep ], 
								  p = this_p[ idx_keep ], 
								  .iter = iter[ idx_keep ], 
								  .chain = cc, chr = this_chrom)
				for (covar in covars) {
					this_df[[covar]] <- d[[covar]][1]
				}
				df <- bind_rows(df, this_df)
			}
			
			coefs_nu <- bind_rows(coefs_nu,
								  as_tibble(trace_nu[ idx_keep,,drop=FALSE ]) %>% 
								  	mutate(.iter = iter[ idx_keep ], .chain = cc, chr = this_chrom))
			coefs_p <- bind_rows(coefs_p,
								 as_tibble(trace_p[ idx_keep,,drop=FALSE ]) %>% 
								 	mutate(.iter = iter[ idx_keep ], .chain = cc, chr = this_chrom))
			
		}
	}
	
	return(list(predicted = df,
				coefs_nu = coefs_nu,
				coefs_p = coefs_p,
				lokglik = ll))
	
}

## gather MCMC results into a plain coda object
load_mcmc_result <- function(ff, chains = LETTERS[1:4], ...) {
	
	rez <- vector("list", length = length(chains))
	names(rez) <- chains 
	for (cc in chains) {
		ff_f <- paste0(ff, "_", cc, ".rds")
		if (!file.exists(ff_f)) {
		  message("** skipping ", ff_f, " which does not exist ...")
		  next
		}
		message("reading ", ff_f, " ...")
		x <- readRDS(ff_f)
		k <- x$data$k
		m <- ncol(x$trace)/(2*k)
		chain <- x$trace
		if (false_if_null(x$chromwise)) {
			cn <- vector("character", 0)
			for (chrom in 1:m) {
				cn <- c( cn,
						 paste0(names(CHROMS)[chrom], "_", c(paste0("nu_", x$data$coefs), paste0("p_", x$data$coefs)))
						 )
			}
		}
		else {
			cn <- c( paste0("nu_", x$data$coefs), paste0("p_", x$data$coefs) )
		}
		colnames(chain) <- cn
		drops <- colSums( is.na(chain) ) > 0
		rez[[cc]] <- coda::as.mcmc(chain[ ,!drops, drop=FALSE ])
	}
	
	not_nulls <- !sapply(rez, is.null)
	rez_final <- rez[ not_nulls ]
	
	return( coda::mcmc.list(rez_final) )
	
}

plot_mcmc_diagnostics <- function(x, which_params = NULL, ...) {
	
	params <- colnames(x[[1]])
	params <- setNames( params, params )
	these_params <- params[which_params]
	
	p1 <- bayesplot::mcmc_dens(x, pars = these_params, ...)
	p2 <- bayesplot::mcmc_trace(x, pars = these_params, ...) +
	  ylim(c(-5,5))
	
	cowplot::plot_grid(p1, p2, align = "v", ncol = 2)
	
}

plot_mcmc_diagnostics_2 <- function(x, which_params = NULL, ...) {
  
  params <- colnames(x[[1]])
  params <- setNames( params, params )
  these_params <- params[which_params]
  
  p1 <- bayesplot::mcmc_dens(x, pars = these_params, facet_args = list(ncol = 1), ...) +
    xlim(c(-5,5))
  p2 <- bayesplot::mcmc_trace(x, pars = these_params, facet_args = list(ncol = 1), ...) +
    ylim(c(-5,5)) +
    theme(axis.text = element_text(angle = 90, hjust = 1))
  
  cowplot::plot_grid(p1, p2, align = "v", ncol = 2)
  
}

## function to calculate pointwise log-likelihood from MCMC chain and the input data
## (this is needed to calculate WAIC and similar quantities, for formal model comparison)
## TODO: fix this to work with Stahl model
# calc_pointwise_loglik <- function(x, idx = seq(5001,25000,40), ...) {
# 	
# 	message("Preparing data ...")
# 	XX <- Reduce(rbind, x$data$design)
# 	data <- Reduce(rbind, x$data$data)
# 	nobs <- nrow(XX)
# 	nsamples <- length(idx)
# 	L <- matrix(0, nrow = nsamples, ncol = nobs)
# 	
# 	message("Calculating pointwise log-likelihoods for ", nobs, " observations x ", nsamples, " posterior samples ...")
# 	
# 	pb <- txtProgressBar(min = 0, max = nsamples, style = 3)
# 	for (ii in seq_len(nsamples)) {
# 		nu <- XX %*% x$trace[ idx[ii], ] %>% as.vector() %>% exp()
# 		#print(unique(nu))
# 		for (jj in seq_len(nobs)) {
# 			lambda <- loglik( nu[jj], data[jj,] )
# 			#print(lambda)
# 			L[ii,jj] <- lambda
# 		}
# 		setTxtProgressBar(pb, ii)
# 	}
# 	
# 	message("Done.\n")
# 	return(L)
# 	
# }

calc_hpdi <- function(x, burnin = NULL, prob = 0.95, ...) {
	
	if (!is.null(burnin)) {
		xx <- coda::mcmc(x[ seq(burnin+1, nrow(x)),,drop=FALSE ])
		message("Original chain length ", nrow(x), "; after dropping ", burnin, " iterations, final chain length is ", nrow(xx))
	}
	else {
		xx <- coda::mcmc(x)
	}
	
	hpds <- vector("list", length(prob))
	
	for (ii in seq_along(hpds)) {
		smm <- summary(xx)
		if (!is.matrix(smm$statistics)) {
			smm$statistics <- t( as.matrix(smm$statistics) )
			rownames(smm$statistics) <- colnames(xx)
		}
		hpd <- coda::HPDinterval(xx, prob = prob[ii], ...)
		rez <- tibble( term = rownames(smm$statistics),
					   estimate = smm$statistics[,"Mean"],
					   conf_lo = hpd[,1],
					   conf_hi = hpd[,2],
					   prob = prob[ii]
		)
		hpds[[ii]] <- rez
	}
	
	return( bind_rows(hpds) )
	
}

calc_hpdi_from_vector <- function(x, prob = 0.95, ...) {
	
	x <- as.vector(x)
	if (all(is.na(x))) {
		rez <- tibble( estimate = NA_real_,
					   conf_lo = NA_real_,
					   conf_hi = NA_real_ )
	}
	else {
		x <- matrix(x, ncol = 1)
		x <- coda::as.mcmc(x)
		hpd <- coda::HPDinterval(x, prob = prob, ...)
		rez <- tibble( estimate = mean(x, na.rm = TRUE),
					   conf_lo = hpd[,1],
					   conf_hi = hpd[,2] )
	}
	
	return(rez)
	
}

calc_hpdis_for_model <- function(df, prob = 0.95, transform = FALSE, ...) {
	
	back_transformer <- list( "nu" = exp, "p" = inv_logit )
	.calc_hpdi_for_term <- function(f) {
		hpdis <- calc_hpdi_from_vector(df[[f]], prob)
		if (transform) {
			hpdis$estimate <- back_transformer[[f]](hpdis$estimate)
			hpdis$conf_lo <- back_transformer[[f]](hpdis$conf_lo)
			hpdis$conf_hi <- back_transformer[[f]](hpdis$conf_hi)
		}
		return(hpdis)
	}
	
	list( "nu" = "nu", "p" = "p" ) %>%
		lapply(., .calc_hpdi_for_term) %>%
		bind_rows(.id = "term")
	
}

plot_stahl_model_estimates <- function(pred, what = c("nu","p"), group_by = "generation", burnin = 5e3, ...) {
	
	
	pred$.group <- pred[[group_by]]
	what <- match.arg(what)
	
	if (what == "nu") {
		
		p <- subset(pred, .iter > burnin) %>%
			ggplot() +
			tidybayes::stat_halfeye(aes(x = .group, y = exp(nu), colour = sex),
									position = position_dodge(width = 0.5)) +
			scale_y_continuous(expression("interference"~(nu)), trans = "log2") +
			scale_color_sex() +
			coord_flip()
		
	}
	else if (what == "p") {
		
		p <- subset(pred, .iter > burnin) %>%
			ggplot() +
			tidybayes::stat_halfeye(aes(x = .group, y = inv_logit(p), colour = sex),
									position = position_dodge(width = 0.5)) +
			scale_y_continuous(expression("escape proportion"~(italic(p))), trans = "log10") +
			scale_color_sex() +
			coord_flip()
		
	}
	
	return(p)
	
}

plot_stahl_posterior_correlations <- function(pred, burnin = 5e3, ...) {
	
	p <- subset(pred, .iter > burnin) %>%
		ggplot() + 
		geom_bin2d(aes(x = nu, y = p)) + 
		scale_x_continuous(expression("log"~(nu))) +
		scale_y_continuous(expression("logit"~(italic(p)))) +
		scale_fill_viridis_c(guide = "none")
	return(p)
	
}

plot_stahl_model_estimates_by_chromosome <- function(pred, what = c("nu","p"), burnin = 5e3, ...) {
	
	
	what <- match.arg(what)
	
	if (what == "nu") {
		
		p <- subset(pred, .iter > burnin) %>%
			mutate(chr = factor_chrom(chr)) %>%
			ggplot() +
			tidybayes::stat_halfeye(aes(x = chr, y = exp(nu), colour = sex),
									position = position_dodge(width = 0.5)) +
			scale_y_interference_nu() +
			scale_x_discrete("\nchromosome", labels = chrom_labeller) +
			scale_color_sex()
		
	}
	else if (what == "p") {
		
		p <- subset(pred, .iter > burnin) %>%
		  mutate(chr = factor_chrom(chr)) %>%
		  ggplot() +
			tidybayes::stat_halfeye(aes(x = chr, y = inv_logit(p), colour = sex),
									position = position_dodge(width = 0.5)) +
			scale_y_interference_p() +
		  scale_x_discrete("\nchromosome", labels = chrom_labeller) +
			scale_color_sex()
		
	}
	
	return(p)
	
}

scale_x_interference_nu <- function(...) {
	scale_x_continuous(expression("interference"~(nu)), trans = "log2", ...)
}

scale_y_interference_nu <- function(...) {
	scale_y_continuous(expression("interference"~(nu)), trans = "log2", ...)
}

scale_y_interference_p <- function(...) {
	scale_y_continuous(expression("escape proportion"~(italic(p))), trans = "log10", ...)
}

false_if_null <- function(x) {
	if (is.null(x)) FALSE else x
}

inv_logit <- function(x) {
  exp(x)/(1+exp(x))
}

PIG_CHROMS <- paste0("chr", 1:18)