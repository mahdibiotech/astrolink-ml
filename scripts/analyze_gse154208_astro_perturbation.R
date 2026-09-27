#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
})

input_file <-
    "results/tables/GSE154208/astro_ucell_sample_summary_primary.tsv"

output_table <-
    "results/tables/GSE154208/astro_ucell_cno_vs_control_summary.tsv"

figure_dir <-
    "results/figures/GSE154208"

dir.create(
    figure_dir,
    recursive = TRUE,
    showWarnings = FALSE
)


# ============================================================
# Load sample-level scores
# ============================================================

x <- read.delim(
    input_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
)


# ============================================================
# Condition-level descriptive contrasts
#
# IMPORTANT:
# Experimental unit = biological sample/mouse.
# n = 2 CNO versus n = 2 control.
#
# We therefore report descriptive effect sizes and
# cross-gate robustness, NOT cell-level significance tests.
# ============================================================

summary <- x %>%
    group_by(
        gate,
        pathway
    ) %>%
    summarise(

        cno_mean =
            mean(
                mean_score[
                    condition == "CNO"
                ]
            ),

        control_mean =
            mean(
                mean_score[
                    condition == "Saccharin"
                ]
            ),

        delta =
            cno_mean -
            control_mean,

        relative_delta_pct =
            100 *
            delta /
            control_mean,

        cno_min =
            min(
                mean_score[
                    condition == "CNO"
                ]
            ),

        cno_max =
            max(
                mean_score[
                    condition == "CNO"
                ]
            ),

        control_min =
            min(
                mean_score[
                    condition == "Saccharin"
                ]
            ),

        control_max =
            max(
                mean_score[
                    condition == "Saccharin"
                ]
            ),

        .groups = "drop"
    )


# ============================================================
# Direction robustness across gates
# ============================================================

direction_summary <- summary %>%
    mutate(
        direction = case_when(
            delta > 0 ~ "higher_in_CNO",
            delta < 0 ~ "lower_in_CNO",
            TRUE ~ "no_change"
        )
    ) %>%
    group_by(pathway) %>%
    summarise(

        n_gates_positive =
            sum(delta > 0),

        n_gates_negative =
            sum(delta < 0),

        same_direction_all_gates =
            (
                n_gates_positive == 3 |
                n_gates_negative == 3
            ),

        median_delta =
            median(delta),

        median_relative_delta_pct =
            median(relative_delta_pct),

        .groups = "drop"
    )


summary <- summary %>%
    left_join(
        direction_summary,
        by = "pathway"
    )


write.table(
    summary,
    output_table,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# Figure 1 — sample-level values for balanced gate
# ============================================================

balanced <- x %>%
    filter(
        gate == "astro_balanced"
    )


p1 <- ggplot(
    balanced,
    aes(
        x = condition,
        y = mean_score,
        group = sample_id
    )
) +
    geom_point(
        size = 3
    ) +
    facet_wrap(
        ~ pathway,
        scales = "free_y",
        ncol = 3
    ) +
    labs(
        title =
            "GSE154208 astrocytes — sample-level metabolic states",
        subtitle =
            "Primary balanced astrocyte gate; each point is one mouse",
        x = NULL,
        y = "Mean UCell score"
    ) +
    theme_bw()


ggsave(
    file.path(
        figure_dir,
        "astro_balanced_sample_level_pathways.png"
    ),
    p1,
    width = 11,
    height = 7,
    dpi = 300
)

ggsave(
    file.path(
        figure_dir,
        "astro_balanced_sample_level_pathways.pdf"
    ),
    p1,
    width = 11,
    height = 7
)


# ============================================================
# Figure 2 — sensitivity across gates
# ============================================================

p2 <- ggplot(
    summary,
    aes(
        x = pathway,
        y = delta,
        group = gate
    )
) +
    geom_hline(
        yintercept = 0,
        linetype = "dashed"
    ) +
    geom_point(
        aes(shape = gate),
        size = 3
    ) +
    coord_flip() +
    labs(
        title =
            "CNO − control metabolic score difference",
        subtitle =
            "Sensitivity across astrocyte gating definitions",
        x = NULL,
        y = "Δ mean UCell score"
    ) +
    theme_bw()


ggsave(
    file.path(
        figure_dir,
        "astro_cno_control_gate_sensitivity.png"
    ),
    p2,
    width = 9,
    height = 6,
    dpi = 300
)

ggsave(
    file.path(
        figure_dir,
        "astro_cno_control_gate_sensitivity.pdf"
    ),
    p2,
    width = 9,
    height = 6
)


# ============================================================
# Console report
# ============================================================

cat("\n========================================\n")
cat("CNO VS CONTROL — ALL GATES\n")
cat("========================================\n\n")

print(
    summary[
        ,
        c(
            "gate",
            "pathway",
            "cno_mean",
            "control_mean",
            "delta",
            "relative_delta_pct"
        )
    ],
    row.names = FALSE,
    digits = 5
)


cat("\n========================================\n")
cat("ROBUSTNESS ACROSS GATES\n")
cat("========================================\n\n")

print(
    direction_summary,
    row.names = FALSE,
    digits = 5
)


cat("\nSaved:\n")
cat(output_table, "\n")
cat(
    file.path(
        figure_dir,
        "astro_balanced_sample_level_pathways.png"
    ),
    "\n"
)
cat(
    file.path(
        figure_dir,
        "astro_cno_control_gate_sensitivity.png"
    ),
    "\n"
)
