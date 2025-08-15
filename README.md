# Crossover interference and escape in house mice

This repository provides code supporting the manuscript "Sex differences in crossover interference in house mice" (bioRxiv [doi:10.1101/2025.08.10.669551](https://doi.org/10.1101/2025.08.10.669551)). The data comes from genomes of 8-way intercross offspring (the so-called G2:F1) from the Collaborative Cross, as described in detail by Lui _et al_ (2014) [doi:10.1534/genetics.114.161653](https://doi.org/10.1534/genetics.114.161653).

# Data preparation
See [my notebook (`prelim_reanalysis.html`)](prelim_reanalysis.html), in this repository, for exploration and sanity checks on the input data. This is a quick recap of the more detailed description in the original publication about the CC G2:F1 mice by Liu _et al_.

# Model and inference
The Housworth-Stahl model (Housworth & Stahl 2003, [doi:10.1086/376610](https://doi.org/10.1086/376610)), also caled the **"gamma-sprinlking"** model in some more recent papers, models interference as a mixture of two processes: one component with positive crossover interference under the gamma model (McPeek & Speed 1995, [doi:10.1093/genetics/139.2.1031](https://doi.org/10.1093/genetics/139.2.1031)) with shape parameter `nu` (and mixing proportion `1-p`), and one component with no interference (mixing proportion `p`). Karl Broman implemented the likelihood function for the gamma-sprinkling model in his `R` package [`xoi`](https://github.com/kbroman/xoi).

In this project I impelement a Bayesian model that allows the values of `nu` and `p` to vary over groups of meioses. The specification looks like the linear predictor for a GLM but the resemblance is strictly coincidental:
```
log(nu)   = beta_0  + beta_1  + beta_2  + ...
logit(p)  = alpha_0 + alpha_1 + alpha_2 + ...
```

Transforming `nu` to the log scale and `p` to the logit scale puts both on the open interval `(-inf, +inf)` and realistic values for my applications are roughly in `(-5, +5)`. The same covariate structure is assumed to apply for the `nu` and the `p`. I treat each meiosis as one observation, so covariates are attached to input data at the level of a single meiosis. The covariate structure is specified via `R` formula syntax, for example:
```
~ sex + age + genotype
```

Inference is done by (very) simple MCMC. The covariance matrices for both the prior and proposal distributinos are assumed to be diagonal. Motivated by the observation that strength of interference appears to vary between chromosomes, I also implement a version of the model that estimates different `nu` and `p` for each chromosome (or group of chromosomes.)

All of this is implemented in `R`. The most expensive step is the likelihood calculation, which Karl Broman already implemented in `C`.

## Input data

Required input data are as follows. All of these are `.rds` files, not plain text.
* **Transmitted haplotype intervals `(--xoloc)`**: formatted as a nested list with **named** entries (`[meiosis][chromosome]`), entries of which are vectors of crossover breakpoints in centimorgans. For non-recombinant chromosomes, the entry is a vector of length zero.
* **Meioses `(--subj)`**: dataframe of "subjects" with one row per meiosis, with required columns `iid` (corresponding to names in first level of nested list of transmitted haplotype intervals above) and `sex` (M or F), plus any additional columns. Design matrix is constructed from this dataframe using `model.matrix()` (as would happen with `lm()` in base `R`).
* **Sex-specific chromosome lengths `(--chrlen)`**: formatted as a list with **named** entries that must correspond to the sexes used in the table of meioses. Each entry is a **named** vector of giving the genetic length of each chromosome.

## Output objects
Results are returned in a single `.rds` file containing a list with entries as follows:
* Values of hyperparameters that were specified on the command line:
  * `formula`: formula (`R` linear model notation) used to construct design matrix
  * `intercept_mu`
  * `prior_sigma`
  * `proposal_sigma`
  * `no_escape`: boolean; if `TRUE` this was gamma not gamma-sprinkling model
  * `chromwise`: boolean; if `TRUE`, different parameters for each chromosome (or group)
  * `chrom_groups`: groups of chromosomes, if any
* `trace`: `N x k` matrix which is the MCMC chain (`N` iterations, `k` parameters)
* `loglik`: log-likelihood at each iteration (length `N`)
* `acceptance_prop`: cumulative acceptance probability of MCMC chain
* `data`: input data, possibly split up by chromosome; this is complicated but was useful for me while debugging the MCMC algorithm
* `sample_sizes`: number of meioses and transmitted chromosomes in each subgroup of the input data, as defined by the design matrix

## Usage
```
Usage: ./mcmc/run_stahl_mcmc.R [options]

Options:
	--formula=FORMULA
		formula to be used to construct design matrix [default '~1']

	--prop_sigma=PROPOSAL STD DEV
		std dev of proposal distribution [default 0.5]

	--prior_sigma=PRIOR STD DEV
		std dev by which coovariance matrix of prior distribution is scaled [default 0.5]

	--intercept_mu=PRIOR MEAN FOR INTERCEPT ONLY
		prior mean for intercept term, interference parameter [default 2.5]

	--intercept_p=PRIOR MEAN FOR INTERCEPT ONLY
		prior mean for intercept term, escape parameter [default -2]

	--null_model
		fit null (intercept-only) model

	--no_escape
		restrict escape parameter to 0 (ie fit gamma model)

	--chromwise
		estimate (nu,p) separately per chromosome

	--chrom_groups=CHROM_GROUPS
		create chromosome groups which share same values of (nu,p) [eg '1,2,3;4,5,6']

	--dryrun
		show model set up but don't actually start MCMC

	-n NUM ITERATIONS, --niter=NUM ITERATIONS
		number of MCMC iterations [default 10000]

	-o OUTPUT FILE, --output=OUTPUT FILE
		name of output file [default out.rds]

	--xoloc=INPUT CHROMOSOME SEGMENTS
		*.rds file containing chromosome segments (nested list: [iid][chrom]) [default xoloc.rds]

	--subj=INDIVIDUAL METADATA
		*.rds file containing dataframe of individual-level metadata [default subjects.rds]

	--chrlen=CHROMOSOME LENGTHS BY SEX IN CM
		*.rds file containing chromosome lengths (list of named vectors, indexed by sex) [default chrlen.rds]

	-h, --help
		Show this help message and exit
```

When executing in `--dryrun` mode, input data will be processed and all the necessary data structures for inference constructed, and likelihood calculated at the first draw from the prior distribution. The script then exits. This should be enough to catch errors in the formatting of input data, model specification, etc. before committing to a full inference run (which may last hours or days.)

## Example 1: fit sex-specific interference, gamma-sprinlking model
```
(base) Andrews-MacBook-Air:xoi_g2f1 apm$ ./mcmc/run_stahl_mcmc.R \
  --xoloc xos_inferred/breaks_by_iid.rds \
  --subj xos_inferred/meioses.rds \
  --chrlen xos_inferred/chrlen.rds \
  --formula="~sex" \
  --dryrun

Reading individual metadata from <xos_inferred/meioses.rds> ...
Reading chromosome lengths from <xos_inferred/chrlen.rds> ...
Reading individual chromosome segments from <xos_inferred/breaks_by_iid.rds> ...
  |======================================================================| 100%
Covariates for design matrix (formula): ~sex

--- Summary of input data: 2 groupings (1896 subjects) --
   grouping: 10
      948 subjects
      13101 meiotic products
   grouping: 11
      948 subjects
      13132 meiotic products

Fitting model with GLOBAL interference parameters
Prior mean: mu = 2.5; p = -2
   4 parameters to estimate
Prior covariance =
     [,1] [,2] [,3] [,4]
[1,]  0.5  0.0  0.0  0.0
[2,]  0.0  0.5  0.0  0.0
[3,]  0.0  0.0  0.5  0.0
[4,]  0.0  0.0  0.0  0.5

Proposal covariance =
     [,1] [,2] [,3] [,4]
[1,]  0.5  0.0  0.0  0.0
[2,]  0.0  0.5  0.0  0.0
[3,]  0.0  0.0  0.5  0.0
[4,]  0.0  0.0  0.0  0.5

Initial theta = [2.98 0.13 -1.51 -0.17] , loglik = -14538.1137478693

This was just a dry run. Exiting now.

```

## Example 2: fit sex-specific interference, gamma model (no interference escape)
```
(base) Andrews-MacBook-Air:xoi_g2f1 apm$ ./mcmc/run_stahl_mcmc.R \
  --xoloc xos_inferred/breaks_by_iid.rds \
  --subj xos_inferred/meioses.rds \
  --chrlen xos_inferred/chrlen.rds \
  --formula="~sex" \
  --no_escape \
  --dryrun

Reading individual metadata from <xos_inferred/meioses.rds> ...
Reading chromosome lengths from <xos_inferred/chrlen.rds> ...
Reading individual chromosome segments from <xos_inferred/breaks_by_iid.rds> ...
  |======================================================================| 100%
Covariates for design matrix (formula): ~sex

--- Summary of input data: 2 groupings (1896 subjects) --
   grouping: 10
      948 subjects
      13101 meiotic products
   grouping: 11
      948 subjects
      13132 meiotic products

Fitting model with GLOBAL interference parameters
Fitting model without interference escape
Prior mean: mu = 2.5; p = -2
   2 parameters to estimate
Prior covariance =
     [,1] [,2] [,3] [,4]
[1,]  0.5  0.0  0.0  0.0
[2,]  0.0  0.5  0.0  0.0
[3,]  0.0  0.0  0.5  0.0
[4,]  0.0  0.0  0.0  0.5

Proposal covariance =
     [,1] [,2] [,3] [,4]
[1,]  0.5  0.0  0.0  0.0
[2,]  0.0  0.5  0.0  0.0
[3,]  0.0  0.0  0.5  0.0
[4,]  0.0  0.0  0.0  0.5

Initial theta = [2.71 -0.05 NA NA] , loglik = -13940.6640002498

This was just a dry run. Exiting now.

```

See that there are `NA`s in the parameter vector (`theta`) -- these are entries that would correspond to the parameter `p` (proportion of non-interfering crossovers).

## Example 3: fit sex-specific interference, lumped by groups of chromosomes
Here I apply the `--chromwise` option which, on its own, would fit separate `nu` and `p` for each chromosome. This increases the complexity of the model substantially; convergence is unlikely without large sample size (at least several thousand meioses per subgroup of data, in my experience) and there still may be some pathological behavior. To mitigate this I implement lumping of chromosomes via `--chrom_groups`, which is comma-separated list of chromosomes (without `chr` prefix) in which groups are separated by a semicolon.
```
(base) Andrews-MacBook-Air:xoi_g2f1 apm$ ./mcmc/run_stahl_mcmc.R \
  --xoloc xos_inferred/breaks_by_iid.rds \
  --subj xos_inferred/meioses.rds \
  --chrlen xos_inferred/chrlen.rds \
  --formula="~sex" \
  --chromwise \
  --chrom_groups="1,2,3,4,5,6,7,8,9,10;11,12,13,14,15,16,17,18,19" \
  --dryrun

Reading individual metadata from <xos_inferred/meioses.rds> ...
Reading chromosome lengths from <xos_inferred/chrlen.rds> ...
Reading individual chromosome segments from <xos_inferred/breaks_by_iid.rds> ...
  |======================================================================| 100%
Covariates for design matrix (formula): ~sex

--- Summary of input data: 2 groupings (1896 subjects) --
   grouping: 10
      948 subjects
      13101 meiotic products
   grouping: 11
      948 subjects
      13132 meiotic products

Fitting model with CHROMOSOME-WISE interference parameters (beware curse of dimensionality)
There are 19 chromosomes represented [ chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19 ]
There are 2 parameter groups; mapping of chromosomes onto parameter groups as follows:
  chr1 --> 1
  chr2 --> 1
  chr3 --> 1
  chr4 --> 1
  chr5 --> 1
  chr6 --> 1
  chr7 --> 1
  chr8 --> 1
  chr9 --> 1
  chr10 --> 1
  chr11 --> 2
  chr12 --> 2
  chr13 --> 2
  chr14 --> 2
  chr15 --> 2
  chr16 --> 2
  chr17 --> 2
  chr18 --> 2
  chr19 --> 2

Prior mean: mu = 2.5; p = -2
   8 parameters to estimate
Prior covariance =
     [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8]
[1,]  0.5  0.0  0.0  0.0  0.0  0.0  0.0  0.0
[2,]  0.0  0.5  0.0  0.0  0.0  0.0  0.0  0.0
[3,]  0.0  0.0  0.5  0.0  0.0  0.0  0.0  0.0
[4,]  0.0  0.0  0.0  0.5  0.0  0.0  0.0  0.0
[5,]  0.0  0.0  0.0  0.0  0.5  0.0  0.0  0.0
[6,]  0.0  0.0  0.0  0.0  0.0  0.5  0.0  0.0
[7,]  0.0  0.0  0.0  0.0  0.0  0.0  0.5  0.0
[8,]  0.0  0.0  0.0  0.0  0.0  0.0  0.0  0.5

Proposal covariance =
     [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8]
[1,]  0.5  0.0  0.0  0.0  0.0  0.0  0.0  0.0
[2,]  0.0  0.5  0.0  0.0  0.0  0.0  0.0  0.0
[3,]  0.0  0.0  0.5  0.0  0.0  0.0  0.0  0.0
[4,]  0.0  0.0  0.0  0.5  0.0  0.0  0.0  0.0
[5,]  0.0  0.0  0.0  0.0  0.5  0.0  0.0  0.0
[6,]  0.0  0.0  0.0  0.0  0.0  0.5  0.0  0.0
[7,]  0.0  0.0  0.0  0.0  0.0  0.0  0.5  0.0
[8,]  0.0  0.0  0.0  0.0  0.0  0.0  0.0  0.5

Initial theta = [2.54 0.82 -1.49 -0.16 3 0.27 -2.22 0.59] , loglik = -14455.4856111631

This was just a dry run. Exiting now.

```

## Tuning
Optimal values for the hyperparameters of the prior and proposal distributions will depend on the dataset, and plenty of experimentation is recommended.
