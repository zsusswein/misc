Testing out “epimodulation”
================

Trying out Gibson et al.’s “epimodulation” technique to correct for peak
structure @article{gibson2025improving}. I’m keeping this really simple
and working on the final data and ignoring reporting structure to focus
on the method.

Starting with a very simple reproduction of their work on the US
overall.

``` r
library(covidHubUtils)
library(dplyr)
```

    ## 
    ## Attaching package: 'dplyr'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     filter, lag

    ## The following objects are masked from 'package:base':
    ## 
    ##     intersect, setdiff, setequal, union

``` r
library(ggplot2)
```

    ## Need help? Try Stackoverflow: https://stackoverflow.com/tags/ggplot2

``` r
library(purrr)
library(mgcv)
```

    ## Loading required package: nlme

    ## 
    ## Attaching package: 'nlme'

    ## The following object is masked from 'package:dplyr':
    ## 
    ##     collapse

    ## This is mgcv 1.9-1. For overview type 'help("mgcv-package")'.

``` r
# Using v2.1.2
library(scoringutils)
library(tidyr)

# Taken from Gibson et al. (2025)
start_date <- as.Date("2020-07-14")
end_date <- as.Date("2023-09-15") - (4 * 7)
# Start fitting after 6 months to avoid dealing with short initial period
date_seq <- seq(start_date + 180, end_date, by = 7)
forecast_len <- 28

hosps <- load_truth(
    truth_source = "HealthData",
    target_variable = "inc hosp"
) |>
    filter(
        # Need to use a small state to keep hosp numbers manageable. If using US overall the cumsums get huge and
        # thetas go to zero with no effect.
        location_name == "Delaware",
        target_end_date >= start_date,
        target_end_date <= end_date + forecast_len
    )


hosps |>
    ggplot(aes(target_end_date, value)) +
    geom_point() +
    theme_bw() +
    labs(x = "Date of Hospital Visit", y = "Number of Hospital Visits")
```

![](epimodulation_files/figure-gfm/data-1.png)<!-- -->

Using more or less what @article{gibson2025improving} calls their
“spline” model but souping it up a bit. They [use `mgcv`
defaults](https://github.com/gcgibson1989/epimodulation/blob/fc4d494ff243e60e5a1e2819bc1c95e183bc663e/covid.R#L12):
a thin plate regression spline and a Gaussian family. I tweak it to
match what UKHSA originally recommended and we find works well: a GP on
the trend of time and an NB family.

``` r
fit <- function(target_date, hosps) {
    df <- hosps |>
        # Use only the last 8 weeks of data to fit. Keeps things snappy.
        filter(target_end_date <= target_date, target_end_date >= target_date - (8 * 7)) |>
        mutate(t = as.numeric(target_end_date - min(target_end_date)))

    k <- as.integer(nrow(df) / 5)

    fit <- gam(value ~ s(t, bs = "gp", k = k, m = 3),
        data = df, family = "nb", method = "REML"
    )

    preds <- predict(
        fit,
        newdata = data.frame(
            t = max(df$t) + (1:forecast_len)
        ),
        type = "response"
    )

    data.frame(
        target_end_date = seq(
            from = target_date + 1,
            by = 1,
            length.out = forecast_len
        ),
        predicted_hosps = preds,
        model_date = target_date
    )
}
```

The resultings fits seem about what I would expect – reasonable enough
forecasts up to the two-week-ahead horizon but still show characteristic
overshoot on peaks further out.

``` r
fitted <- map_dfr(as.Date(date_seq), fit, hosps = hosps)

fitted |>
    left_join(
        hosps,
        by = c("target_end_date" = "target_end_date")
    ) |>
    ggplot() +
    geom_point(aes(x = target_end_date, y = value)) +
    geom_line(aes(target_end_date, predicted_hosps, color = as.factor(model_date)), show.legend = F) +
    theme_bw() +
    labs(x = "Date of Hospital Visit", y = "Predicted Number of Hospital Visits", color = "Model Date") +
    scale_y_continuous(trans = "log")
```

    ## Warning in scale_y_continuous(trans = "log"): log-2.718282 transformation
    ## introduced infinite values.

![](epimodulation_files/figure-gfm/forecast-1.png)<!-- -->

Now to apply the epimodulation correction. They define it as
$$\tilde{y}_{t:(t + k)} = \hat{y}_{t:(t + k)} \exp(-\theta \sum_{i=t + 1}^{k} \hat{y}_{i})$$
where $\hat{y}$ are the original model forecasts, $\tilde{y}$ are the
corrected forecasts, and $\theta$ is a parameter to be optimized. I’m
still a little fuzzy on the time index $t$ but I believe it’s looking
back at forecasts from all previous weeks to inform the current
forecast. This feels weird to me – based on the theoretical argument in
the paper for susceptible depletion as a mechanism I would have expected
$\theta$ to be strongly time-varying especially across the scale of
multiple seasons/waves – but they find averaging over all previous weeks
works better than using only recent weeks.

``` r
preds_modified <- data.frame()

for (date in date_seq[10:length(date_seq)]) { # Start from 10th date to have enough history
    preds_by_date <- fitted |>
        # Use only predictions made before the target date
        filter(model_date < date, model_date > (date - 7 * 8)) |>
        inner_join(hosps, by = join_by(target_end_date)) |>
        filter(!is.na(value), !is.na(predicted_hosps)) |> # Only use dates where we have truth data
        arrange(model_date, target_end_date) |>
        # Group by model_date and calculate cumsum within each forecast period
        mutate(
            day_ahead = as.numeric(target_end_date - model_date),
            .by = model_date
        ) |>
        group_by(model_date) |>
        mutate(cumsum_preds = cumsum(predicted_hosps)) |>
        ungroup() |>
        select(target_end_date, model_date, predicted_hosps, value, cumsum_preds)

    loss_f <- function(log_theta) {
        theta <- exp(log_theta)
        p <- preds_by_date$predicted_hosps * exp(-theta * preds_by_date$cumsum_preds)
        mean(abs(p - preds_by_date$value), na.rm = TRUE)
    }

    # Test the loss function at different theta values
    if (date == date_seq[15]) { # Debug for one sample date
        test_thetas <- seq(-10, 10, by = 0.1) # Adjusted range for proper cumsum values
        test_losses <- sapply(test_thetas, loss_f)
        cat("Loss function test for date", as.character(date), ":\n")

        # Find the minimum
        min_idx <- which.min(test_losses)
        cat("Minimum at theta:", test_thetas[min_idx], "with loss:", test_losses[min_idx], "\n")

        # Show a few around the minimum
        show_idx <- max(1, min_idx - 2):min(length(test_thetas), min_idx + 2)
        for (i in show_idx) {
            cat("Theta:", test_thetas[i], "- Loss:", test_losses[i], "\n")
        }

        # Also show cumsum range
        cat("Cumsum range:", range(preds_by_date$cumsum_preds), "\n")
    }

    optim_call <- optim(
        -10,
        method = "BFGS",
        f = loss_f,
    )

    cat("Date:", format(as.Date(date), "%Y-%m-%d"), "- Theta:", optim_call$par, "- Convergence:", optim_call$convergence, "\n")

    # Apply the correction to the current forecast
    current_preds <- fitted |>
        filter(model_date == date) |>
        mutate(cumsum_preds = cumsum(predicted_hosps))

    preds_modified <- bind_rows(preds_modified, current_preds |>
        mutate(
            theta = exp(optim_call$par),
            epimodulated_hosps = predicted_hosps * exp(-theta * cumsum_preds)
        ))
}
```

    ## Date: 2021-03-14 - Theta: -8.452736 - Convergence: 0 
    ## Date: 2021-03-21 - Theta: -9.673967 - Convergence: 1 
    ## Date: 2021-03-28 - Theta: -16.38681 - Convergence: 0 
    ## Date: 2021-04-04 - Theta: -12.30587 - Convergence: 0 
    ## Date: 2021-04-11 - Theta: -14.09749 - Convergence: 0 
    ## Loss function test for date 18735 :
    ## Minimum at theta: -7.6 with loss: 7.434085 
    ## Theta: -7.8 - Loss: 7.440031 
    ## Theta: -7.7 - Loss: 7.434666 
    ## Theta: -7.6 - Loss: 7.434085 
    ## Theta: -7.5 - Loss: 7.441218 
    ## Theta: -7.4 - Loss: 7.467743 
    ## Cumsum range: 10.02012 871.9461 
    ## Date: 2021-04-18 - Theta: -7.626371 - Convergence: 0 
    ## Date: 2021-04-25 - Theta: -6.891462 - Convergence: 0 
    ## Date: 2021-05-02 - Theta: -6.666472 - Convergence: 0 
    ## Date: 2021-05-09 - Theta: -6.65138 - Convergence: 0 
    ## Date: 2021-05-16 - Theta: -6.627576 - Convergence: 0 
    ## Date: 2021-05-23 - Theta: -6.498756 - Convergence: 0 
    ## Date: 2021-05-30 - Theta: -6.452056 - Convergence: 0 
    ## Date: 2021-06-06 - Theta: -6.300059 - Convergence: 0 
    ## Date: 2021-06-13 - Theta: -6.259403 - Convergence: 0 
    ## Date: 2021-06-20 - Theta: -6.193326 - Convergence: 0 
    ## Date: 2021-06-27 - Theta: -5.820843 - Convergence: 0 
    ## Date: 2021-07-04 - Theta: -8.64658 - Convergence: 1 
    ## Date: 2021-07-11 - Theta: -9.530656 - Convergence: 1 
    ## Date: 2021-07-18 - Theta: -9.936369 - Convergence: 1 
    ## Date: 2021-07-25 - Theta: -13.18036 - Convergence: 0 
    ## Date: 2021-08-01 - Theta: -13.17921 - Convergence: 0 
    ## Date: 2021-08-08 - Theta: -14.76186 - Convergence: 0 
    ## Date: 2021-08-15 - Theta: -6.747855 - Convergence: 0 
    ## Date: 2021-08-22 - Theta: -6.760024 - Convergence: 0 
    ## Date: 2021-08-29 - Theta: -6.865981 - Convergence: 0 
    ## Date: 2021-09-05 - Theta: -6.937197 - Convergence: 0 
    ## Date: 2021-09-12 - Theta: -6.949951 - Convergence: 0 
    ## Date: 2021-09-19 - Theta: -6.923819 - Convergence: 0 
    ## Date: 2021-09-26 - Theta: -6.950275 - Convergence: 0 
    ## Date: 2021-10-03 - Theta: -7.095573 - Convergence: 0 
    ## Date: 2021-10-10 - Theta: -7.143973 - Convergence: 0 
    ## Date: 2021-10-17 - Theta: -7.139983 - Convergence: 0 
    ## Date: 2021-10-24 - Theta: -7.145504 - Convergence: 0 
    ## Date: 2021-10-31 - Theta: -7.140004 - Convergence: 0 
    ## Date: 2021-11-07 - Theta: -7.496642 - Convergence: 0 
    ## Date: 2021-11-14 - Theta: -7.504042 - Convergence: 0 
    ## Date: 2021-11-21 - Theta: -7.807995 - Convergence: 0 
    ## Date: 2021-11-28 - Theta: -9.43982 - Convergence: 1 
    ## Date: 2021-12-05 - Theta: -9.209443 - Convergence: 0 
    ## Date: 2021-12-12 - Theta: -16.27709 - Convergence: 0 
    ## Date: 2021-12-19 - Theta: -16.51254 - Convergence: 0 
    ## Date: 2021-12-26 - Theta: -18.29041 - Convergence: 0 
    ## Date: 2022-01-02 - Theta: -18.40965 - Convergence: 0 
    ## Date: 2022-01-09 - Theta: -7.954338 - Convergence: 0 
    ## Date: 2022-01-16 - Theta: -7.848711 - Convergence: 0 
    ## Date: 2022-01-23 - Theta: -7.840024 - Convergence: 0 
    ## Date: 2022-01-30 - Theta: -7.831862 - Convergence: 0 
    ## Date: 2022-02-06 - Theta: -7.823703 - Convergence: 0 
    ## Date: 2022-02-13 - Theta: -7.755738 - Convergence: 0 
    ## Date: 2022-02-20 - Theta: -7.723573 - Convergence: 0 
    ## Date: 2022-02-27 - Theta: -7.71647 - Convergence: 0 
    ## Date: 2022-03-06 - Theta: -7.910701 - Convergence: 0 
    ## Date: 2022-03-13 - Theta: -7.601178 - Convergence: 0 
    ## Date: 2022-03-20 - Theta: -7.227261 - Convergence: 0 
    ## Date: 2022-03-27 - Theta: -14.55108 - Convergence: 0 
    ## Date: 2022-04-03 - Theta: -13.16084 - Convergence: 0 
    ## Date: 2022-04-10 - Theta: -14.75992 - Convergence: 0 
    ## Date: 2022-04-17 - Theta: -14.75997 - Convergence: 0 
    ## Date: 2022-04-24 - Theta: -14.7599 - Convergence: 0 
    ## Date: 2022-05-01 - Theta: -14.76537 - Convergence: 0 
    ## Date: 2022-05-08 - Theta: -14.77743 - Convergence: 0 
    ## Date: 2022-05-15 - Theta: -6.694838 - Convergence: 0 
    ## Date: 2022-05-22 - Theta: -6.662832 - Convergence: 0 
    ## Date: 2022-05-29 - Theta: -6.734509 - Convergence: 0 
    ## Date: 2022-06-05 - Theta: -6.756285 - Convergence: 0 
    ## Date: 2022-06-12 - Theta: -6.763331 - Convergence: 0 
    ## Date: 2022-06-19 - Theta: -6.762917 - Convergence: 0 
    ## Date: 2022-06-26 - Theta: -6.763441 - Convergence: 0 
    ## Date: 2022-07-03 - Theta: -6.940446 - Convergence: 0 
    ## Date: 2022-07-10 - Theta: -7.876346 - Convergence: 0 
    ## Date: 2022-07-17 - Theta: -8.771449 - Convergence: 0 
    ## Date: 2022-07-24 - Theta: -14.22592 - Convergence: 0 
    ## Date: 2022-07-31 - Theta: -16.22551 - Convergence: 0 
    ## Date: 2022-08-07 - Theta: -13.96249 - Convergence: 0 
    ## Date: 2022-08-14 - Theta: -9.039322 - Convergence: 0 
    ## Date: 2022-08-21 - Theta: -8.146905 - Convergence: 0 
    ## Date: 2022-08-28 - Theta: -7.655462 - Convergence: 0 
    ## Date: 2022-09-04 - Theta: -7.499189 - Convergence: 0 
    ## Date: 2022-09-11 - Theta: -7.440255 - Convergence: 0 
    ## Date: 2022-09-18 - Theta: -7.374197 - Convergence: 0 
    ## Date: 2022-09-25 - Theta: -7.336167 - Convergence: 0 
    ## Date: 2022-10-02 - Theta: -7.335945 - Convergence: 0 
    ## Date: 2022-10-09 - Theta: -7.246172 - Convergence: 0 
    ## Date: 2022-10-16 - Theta: -7.45622 - Convergence: 0 
    ## Date: 2022-10-23 - Theta: -7.55681 - Convergence: 0 
    ## Date: 2022-10-30 - Theta: -7.734384 - Convergence: 0 
    ## Date: 2022-11-06 - Theta: -7.551214 - Convergence: 0 
    ## Date: 2022-11-13 - Theta: -7.488899 - Convergence: 0 
    ## Date: 2022-11-20 - Theta: -7.735155 - Convergence: 0 
    ## Date: 2022-11-27 - Theta: -14.75985 - Convergence: 0 
    ## Date: 2022-12-04 - Theta: -9.449534 - Convergence: 1 
    ## Date: 2022-12-11 - Theta: -13.12246 - Convergence: 0 
    ## Date: 2022-12-18 - Theta: -14.7754 - Convergence: 0 
    ## Date: 2022-12-25 - Theta: -14.77377 - Convergence: 0 
    ## Date: 2023-01-01 - Theta: -13.1087 - Convergence: 0 
    ## Date: 2023-01-08 - Theta: -7.235106 - Convergence: 0 
    ## Date: 2023-01-15 - Theta: -6.983478 - Convergence: 0 
    ## Date: 2023-01-22 - Theta: -6.977653 - Convergence: 0 
    ## Date: 2023-01-29 - Theta: -6.835427 - Convergence: 0 
    ## Date: 2023-02-05 - Theta: -6.834658 - Convergence: 0 
    ## Date: 2023-02-12 - Theta: -6.693473 - Convergence: 0 
    ## Date: 2023-02-19 - Theta: -6.670348 - Convergence: 0 
    ## Date: 2023-02-26 - Theta: -6.652206 - Convergence: 0 
    ## Date: 2023-03-05 - Theta: -6.876738 - Convergence: 0 
    ## Date: 2023-03-12 - Theta: -6.69652 - Convergence: 0 
    ## Date: 2023-03-19 - Theta: -6.645642 - Convergence: 0 
    ## Date: 2023-03-26 - Theta: -6.423053 - Convergence: 0 
    ## Date: 2023-04-02 - Theta: -6.390053 - Convergence: 0 
    ## Date: 2023-04-09 - Theta: -6.11031 - Convergence: 0 
    ## Date: 2023-04-16 - Theta: -6.18617 - Convergence: 0 
    ## Date: 2023-04-23 - Theta: -6.105307 - Convergence: 0 
    ## Date: 2023-04-30 - Theta: -5.80742 - Convergence: 0 
    ## Date: 2023-05-07 - Theta: -5.637867 - Convergence: 0 
    ## Date: 2023-05-14 - Theta: -5.488601 - Convergence: 0 
    ## Date: 2023-05-21 - Theta: -5.342905 - Convergence: 0 
    ## Date: 2023-05-28 - Theta: -8.655576 - Convergence: 1 
    ## Date: 2023-06-04 - Theta: -9.430828 - Convergence: 1 
    ## Date: 2023-06-11 - Theta: -9.837651 - Convergence: 1 
    ## Date: 2023-06-18 - Theta: -11.58422 - Convergence: 0 
    ## Date: 2023-06-25 - Theta: -10.00006 - Convergence: 0 
    ## Date: 2023-07-02 - Theta: -11.58128 - Convergence: 0 
    ## Date: 2023-07-09 - Theta: -11.58108 - Convergence: 0 
    ## Date: 2023-07-16 - Theta: -11.58093 - Convergence: 0 
    ## Date: 2023-07-23 - Theta: -11.58293 - Convergence: 0 
    ## Date: 2023-07-30 - Theta: -11.58534 - Convergence: 0 
    ## Date: 2023-08-06 - Theta: -13.16825 - Convergence: 0 
    ## Date: 2023-08-13 - Theta: -13.16863 - Convergence: 0

``` r
preds_modified |>
    left_join(hosps, by = join_by(target_end_date)) |>
    ggplot(aes(x = target_end_date)) +
    geom_point(aes(y = value)) +
    geom_line(aes(y = epimodulated_hosps, color = as.factor(model_date)), show.legend = F) +
    theme_bw() +
    labs(x = "Date of Hospital Visit", y = "Predicted Number of Hospital Visits") +
    scale_y_continuous(trans = "log")
```

    ## Warning in scale_y_continuous(trans = "log"): log-2.718282 transformation
    ## introduced infinite values.

![](epimodulation_files/figure-gfm/epimodulation-1.png)<!-- -->

``` r
preds_modified |>
    select(model_date, theta) |>
    distinct() |>
    ggplot(aes(x = model_date, y = theta)) +
    geom_line() +
    theme_bw() +
    labs(x = "Date of Hospital Visit", y = "Theta")
```

![](epimodulation_files/figure-gfm/epimodulation-2.png)<!-- -->

``` r
preds_modified |>
    ggplot(aes(x = target_end_date, group = model_date, y = exp(cumsum_preds * theta))) +
    geom_line() +
    theme_bw() +
    labs(x = "Date of Hospital Visit", y = "Theta")
```

![](epimodulation_files/figure-gfm/epimodulation-3.png)<!-- -->

Visually these look better, which is confirmed by the scores. These
results roughly match those reported in the paper. But I do think it’s
noticeable that the linear scale improvement is larger than on the log
scale. If I were doing this more seriously, I would do the above
analysis on posterior draws.

``` r
preds_modified |>
    left_join(hosps, by = join_by(target_end_date)) |>
    select(original_spline = predicted_hosps, observed = value, epimodulated = epimodulated_hosps, target_end_date, model_date) |>
    pivot_longer(c("original_spline", "epimodulated"),
        names_to = "model",
        values_to = "predicted"
    ) |>
    scoringutils::as_forecast_point() |>
    score() |>
    summarize_scores()
```

    ##              model ae_point se_point   ape
    ##             <char>    <num>    <num> <num>
    ## 1: original_spline 8.715915 425.3233   Inf
    ## 2:    epimodulated 7.133268 318.1548   Inf

``` r
preds_modified |>
    left_join(hosps, by = join_by(target_end_date)) |>
    select(original_spline = predicted_hosps, observed = value, epimodulated = epimodulated_hosps, target_end_date, model_date) |>
    pivot_longer(c("original_spline", "epimodulated"),
        names_to = "model",
        values_to = "predicted"
    ) |>
    mutate(
        predicted = log(predicted + 1e-6),
        observed = log(observed + 1e-6)
    ) |>
    scoringutils::as_forecast_point() |>
    score() |>
    summarize_scores()
```

    ##              model  ae_point se_point      ape
    ##             <char>     <num>    <num>    <num>
    ## 1: original_spline 0.7373110 3.811069 30405.44
    ## 2:    epimodulated 0.7124554 3.738363 28326.18

### A couple of notes

- It took me a while to figure out that the method is very sensitive to
  the scale. I was initially testing on the US overall data where
  hospitalizations are much larger and the cumsum values blew up,
  leading to thetas of ~0 and no effect. I switched to Delaware data
  where hospitalizations are smaller and the method worked as expected.
  In hindsight this was maybe obvious because all the paper’s analyses
  are on 1000s of admits.
- I think the method would benefit from some form of regularization or
  smoothing of theta over time. I’m not quite sure how to do it, but
  from some quick testing I was getting better results moving the theta
  calculation over a window than over all history (this is different
  that the paper).
- I do think this needs some more care in implementing than I did here.
  I imagine scoring on the log scale could be important if we care about
  catching the trough in a timely way.
- Using absolute error inside the optim loss function seems reasonable
  but maybe other options could be better? Not sure if they’ve tested?
