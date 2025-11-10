library(scoringutils) # v2.1.2.9000
library(isodisregSD)
library(dplyr)
library(purrr)
library(ggplot2)
library(ggrepel)
library(geomtextpath)

forecast_sample <- example_sample_continuous |>
    filter(!is.na(model), !is.na(predicted), !is.na(observed), observed >= 0) |>
    #mutate(predicted = log1p(predicted), observed = log1p(observed)) |>
    as_forecast_sample(
        forecast_unit = c(
            "location",
            "forecast_date",
            "target_end_date",
            "target_type",
            "model",
            "horizon"
        )
    ) |>
    filter(target_type == "Deaths")

df_scores <- forecast_sample |>
    group_by(model, horizon) |>
    tidyr::nest() |>
    mutate(
        decomp = map(data, \(df) {
            q_matrix <- df |>
                select(
                    forecast_date,
                    target_end_date,
                    observed,
                    sample_id,
                    predicted
                ) |>
                tidyr::pivot_wider(
                    names_from = sample_id,
                    values_from = predicted
                ) |>
                select(-forecast_date, -target_end_date) |>
                as.data.frame()

            decomp_result <- isodeco_crps(
                y = as.vector(q_matrix[[1]]),
                X = data.frame(q_matrix[2:ncol(q_matrix)])
            )

            tibble(
                CRPS = decomp_result$CRPS,
                DSC = decomp_result$DSC,
                MCB = decomp_result$MCB,
                UNC = decomp_result$UNC
            )
        })
    ) |>
    select(-data) |>
    tidyr::unnest(decomp) |>
    ungroup() |>
    mutate(`R*` = (DSC - MCB) / UNC)

# Create CRPS isolines
unc_val <- mean(df_scores$UNC)
unc_str <- round(unc_val, 2)

crps_range <- range(df_scores$CRPS)
crps_iso <- seq(
    crps_range[1] - diff(crps_range) * 0.2,
    crps_range[2] + diff(crps_range) * 0.2,
    length.out = 15
)

iso <- data.frame(
    intercept = unc_val - crps_iso,
    slope = 1,
    crps_iso = round(crps_iso, 2)
)


p <- ggplot(df_scores) +
    geom_abline(
        data = iso,
        aes(intercept = intercept, slope = slope),
        color = "lightgray",
        alpha = 0.5,
        size = 0.5
    ) +
    geom_labelabline(
        data = iso,
        aes(intercept = intercept, slope = slope, label = crps_iso),
        color = "gray50",
        hjust = 0.5,
        size = 7 * 0.36,
        text_only = TRUE,
        boxcolour = NA,
        straight = TRUE
    ) +
    geom_point(aes(x = MCB, y = DSC, color = factor(horizon)), size = 2) +
    geom_text_repel(
        aes(x = MCB, y = DSC, label = model, color = factor(horizon)),
        show.legend = FALSE,
        max.overlaps = NA,
        size = 8 * 0.36,
        seed = 4
    ) +
    scale_color_discrete(name = "Horizon") +
    xlab("MCB") +
    ylab("DSC") +
    theme_bw(base_size = 11) +
    theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        aspect.ratio = 1,
        legend.position = "right",
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        plot.margin = grid::unit(c(1, 0, 1, 0), "mm"),
        legend.location = "top"
    ) +
    geom_label(
        data = NULL,
        x = -Inf,
        y = Inf,
        vjust = 1,
        hjust = 0,
        label = paste("UNC =", unc_str)
    ) +
    ggtitle(glue::glue(
        "Isotonic CRPS decomposition for {unique(forecast_sample$target_type)} Forecasts"
    ))
