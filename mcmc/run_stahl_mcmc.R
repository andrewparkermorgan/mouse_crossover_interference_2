#! /usr/bin/env Rscript

library(optparse)
library(tidyverse)
library(xoi)

source("mcmc/stahl_mcmc.R")

opts <- list(
  make_option("--formula", type="character", default = "~1", 
              help="formula to be used to construct design matrix [default '%default']",
              metavar="formula"),
  make_option("--prop_sigma", type="double", default = 0.5, 
              help="std dev of proposal distribution [default %default]",
              metavar="proposal std dev"),
  make_option("--prior_sigma", type="double", default = 0.5, 
              help="std dev by which coovariance matrix of prior distribution is scaled [default %default]",
              metavar="prior std dev"),
  make_option("--intercept_mu", type="double", default = 2.5, 
              help="prior mean for intercept term, interference parameter [default %default]",
              metavar="prior mean for intercept only"),
  make_option("--intercept_p", type="double", default = -2.0, 
              help="prior mean for intercept term, escape parameter [default %default]",
              metavar="prior mean for intercept only"),
  make_option("--null_model", action="store_true", default=FALSE,
              help="fit null (intercept-only) model"),
  make_option("--no_escape", action="store_true", default=FALSE,
              help="restrict escape parameter to 0 (ie fit gamma model)"),
  make_option("--chromwise", action="store_true", default=FALSE,
              help="estimate (nu,p) separately per chromosome"),
  make_option("--chrom_groups", type="character", default=NULL,
              help="create chromosome groups which share same values of (nu,p) [eg '1,2,3;4,5,6']"),
  make_option("--dryrun", action="store_true", default=FALSE,
              help="show model set up but don't actually start MCMC"),
  make_option(c("-n","--niter"), type="integer", default = 10000, 
              help="number of MCMC iterations [default %default]",
              metavar="num iterations"),
  make_option(c("-o","--output"), type="character", default = "out.rds", 
              help="name of output file [default %default]",
              metavar="output file"),
  make_option(c("--xoloc"), type="character", default = "xoloc.rds", 
              help="*.rds file containing chromosome segments (nested list: [iid][chrom]) [default %default]",
              metavar="input chromosome segments"),
  make_option(c("--subj"), type="character", default = "subjects.rds", 
              help="*.rds file containing dataframe of individual-level metadata [default %default]",
              metavar="individual metadata"),
  make_option(c("--chrlen"), type="character", default = "chrlen.rds", 
              help="*.rds file containing chromosome lengths (list of named vectors, indexed by sex) [default %default]",
              metavar="chromosome lengths by sex in cM")
)

## parse command-line args
args <- parse_args( OptionParser(option_list = opts) )

## read input data
message("Reading individual metadata from <", args$subj, "> ...")
subj <- readRDS(args$subj)
message("Reading chromosome lengths from <", args$chrlen, "> ...")
xoloc <- readRDS(args$xoloc)
message("Reading individual chromosome segments from <", args$xoloc, "> ...")
chrlen <- readRDS(args$chrlen)

## parse chromsome groups
chrom_groups <- args$chrom_groups
if (!is.null(chrom_groups)) {
  chrom_groups <- stringr::str_split_1(chrom_groups, "\\;") %>%
    stringr::str_split(., "\\,") %>%
    sapply(., as.integer)
}

## run the MCMC
result <- do_mcmc(args$formula,
				  subj, xoloc, chrlen, args$niter,
				  intercept_mu = args$intercept_mu,
				  proposal_sigma = args$prop_sigma,
				  prior_sigma = args$prior_sigma,
				  null_model = args$null_model,
				  no_escape = args$no_escape,
				  chromwise = args$chromwise,
				  chrom_groups = chrom_groups,
				  do_inference = !args$dryrun)

result$intercept_mu <- args$intercept_mu
result$proposal_sigma <- args$prop_sigma
result$prior_sigma <- args$prior_sigma
result$formula <- args$formula
result$chrom_groups

saveRDS(result, args$output)
