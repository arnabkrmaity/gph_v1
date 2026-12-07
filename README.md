# mGPT: Bayesian time-to-event density regression

R code for the method of

> Maity, A. K., Pati, D., Ghosh, I. and Mallick, B. K. *Bayesian time-to-event density
> regression with application to high dimensional data.*

mGPT is a model for right-censored survival times with many covariates, such as gene
expressions. It transforms the log survival time by an unknown increasing function G,

    G(log T) = x'beta + epsilon,    epsilon ~ N(0, 1),

so the shape of the survival distribution is learned from the data instead of being fixed
in advance, as it is in a log-normal or Weibull model.

- **G** has a Gaussian-process prior restricted to increasing functions, built on the
  finite basis of Maatouk and Bay (2017).
- **beta** has a horseshoe prior, which shrinks the coefficients of unimportant covariates
  towards zero.
- **Censored times** are handled by filling them in at each iteration of the sampler.

The code also fits the log-normal accelerated failure time (AFT) model with the same
priors and sampler, which the paper uses for comparison.

## Getting started

The code uses only base R (version 3.5 or later). The examples also use the `posterior`
package to check convergence and `survival` for the concordance index, if they are installed. Download or clone this repository, start
R in its folder, and load the functions:

```r
for (file in list.files("R", full.names = TRUE)) source(file)
```

A small example with simulated data:

```r
set.seed(1)
n <- 100; p <- 20
X <- matrix(rnorm(n * p), n, p)
z <- as.vector(X %*% c(1, -1, rep(0, p - 2))) + rnorm(n)
log_event_time <- sign(z) * abs(z)^(1/3)              # true G(y) = y^3
log_censoring_time <- rnorm(n, 1, 1)
time   <- exp(pmin(log_event_time, log_censoring_time))
status <- as.numeric(log_event_time <= log_censoring_time)

fit <- fit_mgpt(time, status, X, n_burnin = 1000, n_iter = 5000)
print_fit(fit)                                        # WAIC, DIC, largest coefficients
select_variables(fit)$table                           # variables chosen by the 2-means rule
predict_survival(fit, X[1:3, ], times = c(0.5, 1, 2)) # S(t | x) for three patients
```

## What is in the repository

| File | Contents |
|---|---|
| `R/fit_mgpt.R` | `fit_mgpt()`: the model and the MCMC sampler, step by step |
| `R/sampler_steps.R` | the individual updates the sampler calls |
| `R/basis.R` | the transformation G: its basis, derivative and inverse |
| `R/gp_prior.R` | the Gaussian-process prior on G |
| `R/likelihood.R` | the likelihood, WAIC and DIC |
| `R/predict_and_select.R` | `predict_survival()`, `predict_median_log_time()`, `estimate_G()`, `select_variables()`, `combine_chains()`, `print_fit()` |
| `examples/01_simulated_data.Rmd` | a first example: simulate data, fit, check convergence, select variables, predict |
| `examples/02_your_own_data.Rmd` | a full analysis of a data file with one row per patient and many genes: reading and checking the data, a training/test split, mGPT against the log-normal AFT model, selected genes and test-set predictions |
| `tests/run_tests.R` | checks of every part of the code; run `Rscript tests/run_tests.R` from the repository folder |

Each example is an R Markdown file; the `.md` file of the same name shows it with its
output. Both use simulated data. To analyse your own data, follow
`examples/02_your_own_data.Rmd` from the step "Read the data", with `read.csv()` pointed
at your file. To run an example yourself, start R in the repository folder and use
`rmarkdown::render("examples/02_your_own_data.Rmd")`, or run its code chunks one by one.

## Using fit_mgpt()

```r
fit <- fit_mgpt(time, status, X,
                model = "mgpt",          # or "lognormal_aft" for the comparator
                n_burnin = 5000,         # iterations discarded
                n_iter = 50000,          # iterations kept
                thin = 10)               # keep every 10th
```

- `time` holds the observed times, and `status` is 1 for an observed event and 0 for a
  censored time.
- `X` must not contain a column of ones, because G already includes the location.
  Standardise the covariates first if they are on different scales.
- Set the seed with `set.seed()` before each call. Each chain starts from a random point
  drawn from the prior.
- Run several chains with different seeds and combine them with `combine_chains()`.
  The paper uses three chains and requires a split R-hat of at most 1.01 and a bulk
  effective sample size of at least 400; both examples show how to check this with the
  `posterior` package.
- The coefficients beta are on the scale of G, where the error has standard deviation 1.
  A positive coefficient means longer survival.

The defaults are the settings used in the paper: 60 knots, a Matern 3/2 kernel with
length-scale a quarter of the knot range, and a log-normal prior on the scale of G.

## Your data

`fit_mgpt()` needs three things:

- `time`: the survival or follow-up time of each patient, positive, in any unit;
- `status`: 1 if the event was observed, 0 if the time is censored;
- `X`: a numeric matrix of covariates, one row per patient, with no missing values.

Run times grow with the number of patients and of covariates. As a guide, a chain of
55,000 iterations for 233 patients and 48 covariates takes about 4 minutes on one core.

## License

GPL-3. See `LICENSE`.
