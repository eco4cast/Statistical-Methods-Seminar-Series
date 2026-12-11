rm(list = ls())

library(tidyverse)
library(stLMM)
library(sf)
library(patchwork)

## 1. Read the sample, direct estimates, and population frame

## Paths are relative to the stLMM_examples directory.

sample_points <- read_csv("simulated_data/sample_points.csv")

area_estimates <- read_csv("simulated_data/area_estimates.csv")

population_frame <- read_csv("simulated_data/population_frame.csv")

areas <- read_rds("simulated_data/areas.rds")

sample_points
area_estimates

## The frame contains all 1,000 units, their locations, and their reporting areas.
## Only the 200 sampled units have observed responses in sample_points.

new_points <- population_frame |> filter(!sampled)

area_sizes <- population_frame |>
    count(area_id, name = "N_area") |>
    arrange(area_id)

## MCMC chain settings.

n_samples <- 6000
burn <- 2000
n_chains <- 3
thin_prediction <- 10
posterior_sub_sample <- list(start = burn + 1, thin = thin_prediction)

## 2. Fit an NNGP to the sampled responses and inspect the chains

## Coordinates index the spatial process.

## Intuition about priors. half_t() specifies a prior on the standard deviation.
curve(2 * dt(x, df = 3), from = 0, to = 5,
      xlab = "Standard deviation", ylab = "Prior density",
      main = "Half-t(df = 3, scale = 1)")

d_max <- max(dist(sample_points[, c("coord_x", "coord_y")]))
d_max

## For exponential correlation exp(-phi * distance), the effective spatial
## range is -log(0.05)/phi, approximately 3/phi. With phi ~ U(1, 30),
## the range lies between about 0.1 and 3 distance units.

## Make the fit reproducible with the optional chain controls left commented.
set.seed(1)

fit_nngp <- stLMM(
    y ~ nngp(coord_x, coord_y, m = 15, cov_model = "exp", ordering = "coord"),
    data = sample_points,
    priors = list(
        beta = normal(0, 10), ## Gaussian default: beta = flat().
        resid = list(tau_sq = half_t(df = 3, scale = 1)),
        nngp_1 = list(sigma_sq = half_t(df = 3, scale = 1), phi = uniform(1, 30))
    ),
    n_samples = n_samples,
    chains = n_chains,

    ## chain_control = list(seed = 1, dispersion = 1),

    ## describe_terms = TRUE, ## Display the interpreted model terms.

    ## metropolis = list( ## Proposal blocking and adaptation during retained sampling.
    ##     blocking = "joint",
    ##     target_accept = 0.234,
    ##     batch_length = 25
    ## ),

    ## warmup = list( ## Discarded proposal-calibration phase before retained sampling.
    ##     batch_length = 25,
    ##     min_batches = 0,
    ##     max_batches = 20,
    ##     target = c(0.15, 0.45)
    ## ),

    ## cholmod_control = list(ordering = "auto"), ## Sparse Cholesky ordering.

    ## Threads within supported numerical kernels.
    n_omp_threads = 1,

    n_report = 3000,
    verbose = TRUE
)

fit_nngp

## Parameter estimates, 95% credible intervals, R-hat, and effective sample sizes.

summary(fit_nngp, burn = burn)

## Trace and posterior-density plots use the same colors for the same chains.
## plot() uses burnin; summary() uses burn.
chain_colors <- c("#0072B2", "#D55E00", "#009E73")

plot(fit_nngp, burnin = burn, chain_colors = chain_colors)

plot(fit_nngp, type = "density", burnin = burn, chain_colors = chain_colors)

## 3. Recover the process and jointly predict responses at unsampled units

## Joint response draws retain the dependence needed for area summaries.

set.seed(1)

rec_nngp <- recover(fit_nngp, sub_sample = posterior_sub_sample)

## This summary uses the selected recovery draws.

summary(rec_nngp)

## Posterior mean of the fitted response mean at each sampled unit.

plot(sample_points$y, fitted(rec_nngp),
     xlab = "Observed response", ylab = "Fitted mean")
abline(0, 1, col = "gray50", lty = 2)

## Generate posterior predictive samples.

pred_nngp <- predict(
    rec_nngp, newdata = new_points, y_samples = TRUE,
    joint = TRUE, joint_method = "vecchia", pred_m = 15,
    return_w_samples = FALSE
)

## Prediction object.
pred_nngp
pred_nngp$chains[[1]]

y_draws <- pred_nngp$chains[[1]]$y_samples
dim(y_draws) ## First chain: selected draws x unsampled locations (400 x 800 here).

## Summaries of the mean (mu) and response (y) at unsampled units.
prediction_summary_nngp <- summary(pred_nngp)

## Conditional mean: beta_0 + w.
head(prediction_summary_nngp$mu)

## Response: beta_0 + w + eps, including residual variation.
head(prediction_summary_nngp$y)

plot(pred_nngp, sample = "y", rows = 1:20)

## Map the predicted response mean and SD at the 800 unsampled locations.
## The y summaries include residual variation; mu summarizes the mean function.

prediction_map_data <- new_points |>
    mutate(pred_mean = prediction_summary_nngp$y[, "mean"],
           pred_sd = prediction_summary_nngp$y[, "sd"])

prediction_mean_plot <- ggplot(prediction_map_data,
                               aes(coord_x, coord_y, color = pred_mean)) +
    geom_point(size = 1.5) +
    scale_color_viridis_c(name = "Mean") +
    coord_equal() +
    labs(title = "Predicted response mean", x = "x", y = "y") +
    theme_bw()

prediction_sd_plot <- ggplot(prediction_map_data,
                             aes(coord_x, coord_y, color = pred_sd)) +
    geom_point(size = 1.5) +
    scale_color_viridis_c(name = "SD", option = "magma") +
    coord_equal() +
    labs(title = "Prediction SD", x = "x", y = "y") +
    theme_bw()

prediction_maps <- prediction_mean_plot + prediction_sd_plot

print(prediction_maps)

## Keep joint draws for area summaries, pooling the selected draws from all chains.

y_draws_nngp <- as.matrix(as_samples(pred_nngp, sample = "y", metadata = FALSE))
dim(y_draws_nngp) ## Selected draws across all chains x unsampled locations.

## 4. Calculate area and whole-population means for each posterior draw

## Area mean = (observed total + predicted unsampled total) / population count.
## For the finite-population target, observed responses stay fixed.
## Aggregate draws before calculating intervals.

area_draws_nngp <- sapply(area_sizes$area_id, function(a) {
    observed_total <- sum(sample_points$y[sample_points$area_id == a])
    predicted_total <- rowSums(y_draws_nngp[, new_points$area_id == a, drop = FALSE])
    (observed_total + predicted_total) / area_sizes$N_area[area_sizes$area_id == a]
})

dim(area_draws_nngp) ## Selected draws across all chains x areas (1,200 x 100 here).

## One whole-population mean per selected posterior draw.

domain_draws_nngp <- (sum(sample_points$y) + rowSums(y_draws_nngp)) /
    nrow(population_frame)

length(domain_draws_nngp) ## 1,200 draws after burn-in and prediction thinning.

## 5. Use the same sampled responses with a shared effect for each area

## area_id indexes the CAR effect; coordinates are unused by this model.

g <- car_graph(areas, id = "area_id")
plot(g)

fit_unit_car <- stLMM(
    y ~ car(area_id, graph = g, car_model = "leroux"),
    data = sample_points,
    priors = list(
        beta = normal(0, 10),
        resid = list(tau_sq = half_t(df = 3, scale = 1)),
        car_1 = list(sigma_sq = half_t(df = 3, scale = 1), rho = uniform(0, 0.99))
    ),
    n_samples = n_samples, chains = n_chains, chain_control = list(seed = 1),
    n_omp_threads = 5, verbose = FALSE
)

summary(fit_unit_car, burn = burn)

plot(fit_unit_car, burnin = burn, chain_colors = chain_colors)

set.seed(1)
rec_unit_car <- recover(fit_unit_car, sub_sample = posterior_sub_sample)
head(fitted(rec_unit_car))

pred_unit_car <- predict(
    rec_unit_car, newdata = new_points |> select(unit_id, area_id),
    y_samples = TRUE, return_w_samples = FALSE
)

prediction_summary_unit_car <- summary(pred_unit_car)
head(prediction_summary_unit_car$y)

y_draws_unit_car <- as.matrix(as_samples(pred_unit_car, sample = "y", metadata = FALSE))

## The same finite-population calculation with the CAR response draws.

area_draws_unit_car <- sapply(area_sizes$area_id, function(a) {
    observed_total <- sum(sample_points$y[sample_points$area_id == a])
    predicted_total <- rowSums(y_draws_unit_car[, new_points$area_id == a, drop = FALSE])
    (observed_total + predicted_total) / area_sizes$N_area[area_sizes$area_id == a]
})

domain_draws_unit_car <- (sum(sample_points$y) + rowSums(y_draws_unit_car)) /
    nrow(population_frame)

## 6. Model direct area estimates and their estimated sampling variances

## The supplied v_hat = s_a^2 / n_a is treated as fixed by this model.
## The data have 100 area rows. The 10 unsampled areas and 27 singletons have
## missing responses; all 100 area effects remain in the graph.

fit_direct_car <- stLMM(
    y_hat ~ car(area_id, graph = g, car_model = "leroux") +
        resid(model = "fixed", variance = v_hat),
    data = area_estimates,
    priors = list(
        beta = normal(0, 10),
        car_1 = list(sigma_sq = half_t(df = 3, scale = 1), rho = uniform(0, 0.99))
    ),
    n_samples = n_samples, chains = n_chains, chain_control = list(seed = 1),
    n_omp_threads = 1, verbose = FALSE
)

summary(fit_direct_car, burn = burn)

plot(fit_direct_car, burnin = burn, chain_colors = chain_colors)

set.seed(1)
rec_direct_car <- recover(fit_direct_car, sub_sample = posterior_sub_sample)

## fitted() returns posterior mean estimates; summary = FALSE returns draws.

head(fitted(rec_direct_car))

## Fitted draws estimate area means, without adding sampling error to them.

area_draws_direct_car <- as.matrix(as_samples(
    fitted(rec_direct_car, summary = FALSE), metadata = FALSE
))

area_draws_direct_car <- area_draws_direct_car[
    , match(area_sizes$area_id, area_estimates$area_id)
]

## Unequal area populations require population-size weights for the domain mean.

area_weights <- area_sizes$N_area / sum(area_sizes$N_area)

domain_draws_direct_car <- drop(area_draws_direct_car %*% area_weights)

## 7. Summarize the estimates and compare with the simulated truth

## Truth is read only here, after fitting, prediction, and aggregation.

area_truth <- read_csv("simulated_data/area_truth.csv")

domain_truth <- weighted.mean(area_truth$y_true, area_truth$N_area)

area_draws <- list("NNGP" = area_draws_nngp,
                   "Unit-level CAR" = area_draws_unit_car,
                   "Area-level CAR" = area_draws_direct_car)

domain_draws <- list("NNGP" = domain_draws_nngp,
                     "Unit-level CAR" = domain_draws_unit_car,
                     "Area-level CAR" = domain_draws_direct_car)

area_summary <- imap_dfr(area_draws, function(x, model) {
    tibble(model, area_id = area_sizes$area_id, mean = colMeans(x),
           lower = apply(x, 2, quantile, 0.025), upper = apply(x, 2, quantile, 0.975))
}) |>
    left_join(area_truth, by = "area_id") |>
    left_join(area_estimates |> select(area_id, n_sample), by = "area_id") |>
    mutate(model = factor(model, levels = names(area_draws)))

domain_summary <- imap_dfr(domain_draws, function(x, model) {
    tibble(model, mean = mean(x), lower = quantile(x, 0.025),
           upper = quantile(x, 0.975), truth = domain_truth)
})

print(area_summary)

print(domain_summary)

map_plot <- areas |>
    left_join(area_summary, by = "area_id") |>
    ggplot(aes(fill = mean)) +
    geom_sf(linewidth = 0.15) +
    facet_wrap(~model) +
    scale_fill_viridis_c() +
    labs(fill = "Area mean") +
    theme_void()

print(map_plot)

comparison_plot <- ggplot(area_summary, aes(y_true, mean, color = n_sample)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "gray50") +
    geom_linerange(aes(ymin = lower, ymax = upper), linewidth = 0.3) +
    geom_point(size = 1.2) +
    facet_wrap(~model) +
    scale_color_viridis_c() +
    labs(x = "True finite-population area mean", y = "Estimated area mean (95% interval)",
         color = "Sample size") +
    theme_bw()

print(comparison_plot)
