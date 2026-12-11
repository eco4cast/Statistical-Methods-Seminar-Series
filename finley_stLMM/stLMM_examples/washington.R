## https://finleya.github.io/stLMM/articles/wa-direct-car-time-scaled-variance-tcc-svc.html
rm(list=ls())

library(stLMM)
library(sf)
library(tidyverse)

show_table <- function(x, caption = NULL) {
    if (!is.null(caption)) cat("\n", caption, "\n", sep = "")
    print(as_tibble(x), n = Inf, width = Inf)
    invisible(x)
}

fmt_num <- function(x, digits = 1) {
    format(round(x, digits), big.mark = ",", scientific = FALSE)
}

summarize_draw_matrix <- function(draw_matrix, prefix = "") {
    tibble(
        prediction_row = seq_len(ncol(draw_matrix)),
        "{prefix}mean" := colMeans(draw_matrix, na.rm = TRUE),
        "{prefix}median" := apply(draw_matrix, 2, median, na.rm = TRUE),
        "{prefix}lower" := apply(draw_matrix, 2, quantile, probs = 0.025, na.rm = TRUE),
        "{prefix}upper" := apply(draw_matrix, 2, quantile, probs = 0.975, na.rm = TRUE),
        "{prefix}sd" := apply(draw_matrix, 2, sd, na.rm = TRUE)
    )
}

biomass_colors <- rev(hcl.colors(200, palette = "Spectral"))
primary_color <- biomass_colors[25]
secondary_color <- biomass_colors[175]
coefficient_colors <- colorRampPalette(c(
    "#021326", "#053059", "#105185", "#236B90", "#327B88", "#408A7F",
    "#539A74", "#70B369", "#A6D278", "#DCE6AD", "#FCF3D8"
), space = "Lab")(200)

theme_set(theme_bw(base_size = 12))

## 1. Read the county and county-year data
## Paths are relative to the stLMM_examples directory, as in simulated.R.
## Biomass is in Mg/ha; TCC is tree canopy cover (%).
## Missing responses retain county-year support but do not enter the likelihood.

wa_counties <- read_rds("wa_data/wa_counties.rds")
direct_estimates <- read_csv("wa_data/wa_direct_estimates.csv")

wa_counties <- wa_counties |>
mutate(county_fips = as.character(county_fips))

direct_estimates <- direct_estimates |>
mutate(
    county_fips = as.character(county_fips),
    year = as.integer(year),
    county_mean_tcc_scaled = as.numeric(scale(county_mean_tcc))
) |>
arrange(county_fips, year)

observed_direct <- direct_estimates |>
filter(!is.na(direct_biomass_model))

## 2. Inspect coverage, sampling precision, and TCC

direct_summary <- tibble(
    quantity = c(
        "counties",
        "years",
        "county-years",
        "model-ready direct estimates",
        "missing model responses",
        "single-plot rows retained but excluded",
        "variance-floor rows",
        "median plot count among modeled county-years",
        "median direct-estimate SE"
    ),
    value = c(
        n_distinct(direct_estimates$county_fips),
        n_distinct(direct_estimates$year),
        nrow(direct_estimates),
        sum(direct_estimates$direct_estimate_in_model),
        sum(is.na(direct_estimates$direct_biomass_model)),
        sum(direct_estimates$direct_estimate_status == "single_plot_no_variance"),
        sum(direct_estimates$direct_estimate_in_model &
            direct_estimates$direct_biomass_vhat_source == "floor", na.rm = TRUE),
        median(observed_direct$n, na.rm = TRUE),
        median(observed_direct$direct_biomass_se_model, na.rm = TRUE)
    )
) |>
mutate(value = fmt_num(as.numeric(value), 1))

show_table(direct_summary, caption = "County-year direct-estimate data used in the scaled-variance CAR-time SVC model.")

year_coverage <- direct_estimates |>
group_by(year) |>
summarise(
    counties_with_direct_estimates = sum(direct_estimate_in_model),
    median_plot_n = median(n[n > 0], na.rm = TRUE),
    median_direct_biomass = median(direct_biomass_model, na.rm = TRUE),
    median_direct_se = median(direct_biomass_se_model, na.rm = TRUE),
    .groups = "drop"
)

show_table(
    year_coverage |>
    filter(year %in% c(2016, 2018, 2020, 2022, 2024, 2025)) |>
    mutate(
        median_plot_n = fmt_num(median_plot_n, 0),
        median_direct_biomass = fmt_num(median_direct_biomass, 1),
        median_direct_se = fmt_num(median_direct_se, 1)
    ),
    caption = "Selected-year direct-estimate coverage and precision."
)

tcc_summary <- direct_estimates |>
summarise(
    mean_tcc = mean(county_mean_tcc, na.rm = TRUE),
    sd_tcc = sd(county_mean_tcc, na.rm = TRUE),
    min_tcc = min(county_mean_tcc, na.rm = TRUE),
    max_tcc = max(county_mean_tcc, na.rm = TRUE),
    observed_cor = cor(direct_biomass_model, county_mean_tcc, use = "complete.obs")
) |>
pivot_longer(everything(), names_to = "quantity", values_to = "value") |>
mutate(
    quantity = recode(
        quantity,
        mean_tcc = "mean county TCC",
        sd_tcc = "SD county TCC",
        min_tcc = "minimum county TCC",
        max_tcc = "maximum county TCC",
        observed_cor = "correlation with direct biomass"
    ),
    value = fmt_num(value, 2)
)

show_table(tcc_summary, caption = "County-year TCC summary.")

## 3. Map TCC and construct the county graph

tcc_map_year <- 2024

tcc_map_dat <- wa_counties |>
left_join(
    direct_estimates |>
    filter(year == tcc_map_year) |>
    select(county_fips, county_mean_tcc),
    by = "county_fips"
)

tcc_plot <- ggplot(tcc_map_dat) +
    geom_sf(aes(fill = county_mean_tcc), color = "grey80", linewidth = 0.12) +
    coord_sf(expand = FALSE) +
    scale_fill_gradientn(
        colors = biomass_colors,
        name = "TCC (%)"
    ) +
    labs(title = paste("County mean TCC,", tcc_map_year))

print(tcc_plot)

## Island bridges are part of the model specification; retain the article rule.
g <- car_graph(
    wa_counties,
    id = "county_fips",
    island = "nearest",
    island_k = 4
)

print(g$island_added_edges)

## The built-in plot highlights added island bridges.
graph_plot <- plot(g)

print(graph_plot)

## 4. Fit the article model with longer chains for the seminar
## This fits fresh chains. Recovery retains 100 post-burn-in draws per chain;
## the fit summary uses all post-burn-in samples.
## The longer run improves mixing of the process variance and time correlation.
set.seed(1)

n_samples <- 60000
burnin <- 20000
chains <- 3
n_keep <- 100
posterior_thin <- max(1L, floor((n_samples - burnin) / n_keep))
posterior_sub_sample <- list(start = burnin + 1, thin = posterior_thin)
chain_control <- list(seed = 11, dispersion = 1.5)
warmup_control <- list(batch_length = 25, min_batches = 10)
summary_parameters <- c(
    "(Intercept)",
    "county_mean_tcc_scaled",
    "kappa",
    "tau0_sq",
    "car_1_sigma_sq",
    "car_1_rho",
    "car_time_1_sigma_sq",
    "car_time_1_rho",
    "car_time_1_phi"
)

## Fixed effects use the Gaussian default flat priors, as in the article.
fit <- stLMM(
    direct_biomass_model ~
        county_mean_tcc_scaled +
        county_mean_tcc_scaled:car(county_fips, graph = g, car_model = "leroux") +
        car_time(county_fips, year, graph = g, car_model = "leroux") +
        resid(
            model = "scaled",
            variance = direct_biomass_vhat_model,
            n = n_eff_model,
            shrinkage = 10,
            kappa_log_prior = c(mean = 0, sd = 1)
        ),
    data = direct_estimates,
    priors = list(
        car_1 = list(
            sigma_sq = half_t(
                df = 3,
                scale = 0.5 * sd(observed_direct$direct_biomass_model, na.rm = TRUE)
            ),
            rho = uniform(0.01, 0.99)
        ),
        car_time_1 = list(
            sigma_sq = half_t(
                df = 3,
                scale = sd(observed_direct$direct_biomass_model, na.rm = TRUE)
            ),
            rho = uniform(0.01, 0.99),
            phi = uniform(0.01, 0.99)
        )
    ),
    n_samples = n_samples,
    chains = chains,
    chain_control = chain_control,
    warmup = warmup_control,
    verbose = TRUE,
    n_report = 5000
)

## 5. Inspect parameter estimates and chain diagnostics

fit_summary <- summary(fit, burn = burnin, parameters = summary_parameters)

print(fit_summary)

chain_colors <- c("#0072B2", "#D55E00", "#009E73")
plot(fit, burnin = burnin, parameters = summary_parameters,
     chain_colors = chain_colors)
plot(fit, type = "density", burnin = burnin, parameters = summary_parameters,
     chain_colors = chain_colors)

## 6. Recover effects and map the spatially varying TCC coefficient
## The county coefficient is the global TCC slope plus its CAR deviation.

rec <- recover(
    fit,
    sub_sample = posterior_sub_sample
)

rec_draws <- as_samples(rec, include_w = TRUE, metadata = FALSE)
w_svc_cols <- paste0("w_car_1_", seq_along(g$ids))

tcc_coef_draws <- sweep(
    rec_draws[, w_svc_cols, drop = FALSE],
    1,
    rec_draws$county_mean_tcc_scaled,
    `+`
)

tcc_coef_summary <- summarize_draw_matrix(tcc_coef_draws, prefix = "tcc_coef_") |>
mutate(county_fips = g$ids)

tcc_coef_map <- wa_counties |>
left_join(tcc_coef_summary, by = "county_fips")

tcc_coefficient_plot <- ggplot(tcc_coef_map) +
    geom_sf(aes(fill = tcc_coef_mean), color = "grey80", linewidth = 0.12) +
    coord_sf(expand = FALSE) +
    scale_fill_gradientn(
        colors = coefficient_colors,
        name = "Mg/ha per\nSD TCC"
    ) +
    labs(title = "Posterior mean TCC coefficient")
print(tcc_coefficient_plot)

## 7. Summarize latent county-year means
## These are draws of the latent mean, without new observation noise.

fitted_draws <- as.matrix(as_samples(fitted(rec, summary = FALSE), metadata = FALSE))

county_year_summary <- direct_estimates |>
bind_cols(
    summarize_draw_matrix(fitted_draws, prefix = "theta_") |>
    select(-prediction_row)
)

show_table(
    county_year_summary |>
    filter(year == 2024) |>
    arrange(desc(theta_mean)) |>
    select(
        county, n, direct_biomass_model, direct_biomass_se_model,
        theta_mean, theta_lower, theta_upper
    ) |>
    slice_head(n = 10) |>
    mutate(
        across(
            c(direct_biomass_model, direct_biomass_se_model, theta_mean, theta_lower, theta_upper),
            ~ fmt_num(.x, 1)
        )
    ),
    caption = "Highest 2024 model-smoothed county-year biomass means, with 95% posterior credible intervals."
)

## 8. Compare direct estimates and model-smoothed means

panel_years <- c(2016, 2018, 2020, 2022, 2024)

map_dat <- wa_counties |>
left_join(
    county_year_summary |> filter(year %in% panel_years),
    by = "county_fips"
)

map_long <- bind_rows(
    map_dat |> mutate(quantity = "direct estimate", value = direct_biomass_model),
    map_dat |> mutate(quantity = "model-smoothed\nmean", value = theta_mean)
) |>
mutate(quantity = factor(quantity, levels = c("direct estimate", "model-smoothed\nmean")))

direct_smoothed_plot <- ggplot(map_long) +
    geom_sf(aes(fill = value), color = "grey80", linewidth = 0.12) +
    coord_sf(expand = FALSE) +
    facet_grid(quantity ~ year) +
    scale_fill_gradientn(
        colors = biomass_colors,
        name = "Mg/ha",
        na.value = "grey92"
    ) +
    theme(
        panel.spacing = grid::unit(0.02, "lines"),
        strip.text = element_text(margin = margin(1, 1, 1, 1)),
        plot.margin = margin(0, 0, 0, 0)
    )

print(direct_smoothed_plot)

scatter_dat <- county_year_summary |>
filter(!is.na(direct_biomass_model))

fit_axis_limits <- range(
    c(scatter_dat$direct_biomass_model, scatter_dat$theta_mean, 0),
    na.rm = TRUE
)

direct_smoothed_scatter <- ggplot(scatter_dat, aes(x = direct_biomass_model, y = theta_mean)) +
    geom_abline(slope = 1, intercept = 0, color = "grey45", linewidth = 0.45) +
    geom_point(
        aes(size = 1 / direct_biomass_vhat_model, color = year),
        alpha = 0.55
    ) +
    scale_size_continuous(range = c(0.5, 3.5), guide = "none") +
    scale_color_viridis_c(option = "C") +
    coord_equal(xlim = fit_axis_limits, ylim = fit_axis_limits) +
    labs(
        x = "Direct estimate Mg/ha",
        y = "CAR-time posterior mean Mg/ha",
        color = "Year"
    )
print(direct_smoothed_scatter)

## 9. Examine selected county trajectories

selected_counties <- c("Clallam", "King", "Okanogan", "Yakima")

series_dat <- county_year_summary |>
filter(county %in% selected_counties) |>
mutate(county = factor(county, levels = selected_counties))

county_series_plot <- ggplot(series_dat, aes(x = year)) +
    geom_ribbon(
        aes(ymin = theta_lower, ymax = theta_upper),
        fill = "#9ecae1",
        alpha = 0.45
    ) +
    geom_line(aes(y = theta_mean), color = primary_color, linewidth = 0.7) +
    geom_point(
        aes(y = direct_biomass_model, size = n),
        color = secondary_color,
        alpha = 0.75,
        na.rm = TRUE
    ) +
    facet_wrap(~ county, ncol = 2, scales = "free_y") +
    scale_x_continuous(breaks = seq(min(series_dat$year), max(series_dat$year), by = 5)) +
    scale_size_continuous(range = c(1, 3.5), name = "Plot n") +
    labs(
        x = "Year",
        y = "Live aboveground biomass Mg/ha"
    )

print(county_series_plot)
