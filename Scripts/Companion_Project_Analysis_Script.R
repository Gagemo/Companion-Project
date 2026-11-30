# ========================================================================
# COMPANION PROJECT - BLOCK-ADJUSTED RCBD REANALYSIS
# Sites fixed; blocks nested in sites; plots are experimental units.
# Plug observations are nested within plots for secondary analyses.
# Logit GLMMs, beta-binomial seed fill, DHARMa diagnostics and sensitivity.
# DO NOT cite results until this script is executed on the final Excel data,
# model fits/convergence checked, and model-specific outputs inspected.
# ========================================================================

required_packages <- c(
  "tidyverse",
  "readxl",
  "glmmTMB",
  "emmeans",
  "performance",
  "broom",
  "broom.mixed",
  "writexl",
  "scales",
  "patchwork"
)

invisible(
  lapply(required_packages, library, character.only = TRUE)
)

options(
  contrasts = c("contr.sum", "contr.poly"),
  na.action = "na.exclude",
  dplyr.summarise.inform = FALSE
)

set.seed(20261120)

# Example:
# Rscript Companion_Project_Analysis_RCBD_Updated.R "Companion Project(20261120-154847).xlsx"
# Output is anchored to the folder containing this R script, NOT to getwd().
# To explicitly choose another output location, set COMPANION_OUTPUT_DIR.
# DHARMa is strongly recommended; missing/failed diagnostics are explicitly
# flagged but will not suppress the manuscript figures.
# Check output/session_info.txt before stating the exact R version used.

# Manual clean_names() replacement (janitor unavailable offline)
clean_names <- function(df) {
  nm <- names(df)
  nm <- gsub("[^A-Za-z0-9]+", "_", nm)
  nm <- gsub("([a-z])([A-Z])", "\\1_\\2", nm)
  nm <- tolower(nm)
  nm <- gsub("_+", "_", nm)
  nm <- gsub("^_|_$", "", nm)
  names(df) <- nm
  df
}

# Locate this script consistently when executed with Rscript or sourced in RStudio.
# If neither location can be detected, use getwd() with an explicit message.
script_directory <- function() {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_arg)) {
    script_path <- sub("^--file=", "", script_arg[1])
    return(dirname(normalizePath(script_path, mustWork = TRUE)))
  }
  source_files <- lapply(sys.frames(), function(fr) fr$ofile)
  source_files <- Filter(function(x) !is.null(x) && length(x) == 1 &&
                           nzchar(x) && file.exists(x), source_files)
  if (length(source_files)) {
    return(dirname(normalizePath(tail(source_files, 1)[[1]], mustWork = TRUE)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    editor_path <- tryCatch(rstudioapi::getActiveDocumentContext()$path,
                            error = function(e) "")
    if (length(editor_path) == 1 && nzchar(editor_path) && file.exists(editor_path)) {
      return(dirname(normalizePath(editor_path, mustWork = TRUE)))
    }
  }
  warning("Could not determine the script location. Using working directory: ", getwd())
  getwd()
}

project_dir <- script_directory()
output_override <- Sys.getenv("COMPANION_OUTPUT_DIR", unset = "")
output_dir <- if (nzchar(output_override)) {
  path.expand(output_override)
} else {
  file.path(project_dir, "output")
}
# Fully qualify output paths so they cannot change with setwd().
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
figures_dir <- file.path(output_dir, "figures")
tables_dir <- file.path(output_dir, "tables")
models_dir <- file.path(output_dir, "models")
for (d in c(figures_dir, tables_dir, models_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(d)) stop("Unable to create output directory: ", d)
}
message("Working directory: ", normalizePath(getwd(), winslash = "/"))
message("Script/project directory: ", project_dir)
message("ALL FIGURES WILL BE SAVED TO: ", normalizePath(figures_dir, winslash = "/"))

# Test folder write access before running lengthy statistical models.
probe_file <- file.path(figures_dir, ".figure_write_test")
if (!file.create(probe_file)) {
  stop("Cannot write to figure output folder: ", figures_dir)
}
unlink(probe_file)

save_plot <- function(filename, plot, width = 8, height = 6, dpi = 300) {
  # basename avoids accidentally creating output/figures/output/figures/.
  target <- file.path(figures_dir, basename(filename))
  ggplot2::ggsave(filename = target, plot = plot, width = width,
                  height = height, dpi = dpi, bg = "white", device = "png")
  if (!file.exists(target) || is.na(file.info(target)$size) ||
      file.info(target)$size <= 0) {
    stop("Figure could not be verified after save: ", target)
  }
  message("FIGURE SAVED: ", normalizePath(target, winslash = "/"))
  invisible(target)
}

write_table <- function(x, filename) {
  readr::write_excel_csv(x, file.path(tables_dir, filename), na = "")
}

format_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 0.001) return("p < 0.001")
  if (p < 0.01) return(paste0("p = ", formatC(p, format = "f", digits = 4)))
  paste0("p = ", formatC(p, format = "f", digits = 3))
}

format_p_cell <- function(p) {
  vapply(p, function(val) {
    if (is.na(val)) return("NA")
    if (val < 0.001) return("<0.001")
    if (val < 0.01) return(formatC(val, format = "f", digits = 4))
    formatC(val, format = "f", digits = 3)
  }, character(1))
}

# Build compact significance-letter displays from Tukey-adjusted pairwise
# comparisons. Treatments sharing a letter are not significantly different
# at alpha = 0.05.
make_cld_three <- function(pair_obj, emm_obj,
                           treatment_levels = c("N", "F", "P"),
                           alpha = 0.05) {
  pair_df <- as.data.frame(pair_obj)
  emm_df <- as.data.frame(emm_obj)
  
  if (!"site" %in% names(pair_df) || !"site" %in% names(emm_df)) {
    stop("Pairwise comparisons and EMMs must both contain a 'site' column.")
  }
  
  estimate_col <- intersect(c("emmean", "prob", "response", "rate"), names(emm_df))[1]
  if (is.na(estimate_col)) {
    stop("Could not identify the estimated-mean column in emmeans output.")
  }
  
  site_levels <- levels(emm_df$site)
  if (is.null(site_levels)) site_levels <- unique(as.character(emm_df$site))
  
  map_dfr(site_levels, function(site_name) {
    pd <- pair_df |> filter(as.character(site) == site_name)
    ed <- emm_df |> filter(as.character(site) == site_name)
    
    sig <- matrix(
      FALSE,
      nrow = length(treatment_levels),
      ncol = length(treatment_levels),
      dimnames = list(treatment_levels, treatment_levels)
    )
    
    if (nrow(pd) > 0) {
      for (i in seq_len(nrow(pd))) {
        parts <- strsplit(as.character(pd$contrast[i]), "\\s[-/]\\s")[[1]]
        if (length(parts) == 2 && all(parts %in% treatment_levels)) {
          sig[parts[1], parts[2]] <- !is.na(pd$p.value[i]) && pd$p.value[i] < alpha
          sig[parts[2], parts[1]] <- sig[parts[1], parts[2]]
        }
      }
    }
    
    all_subsets <- unlist(
      lapply(seq_along(treatment_levels), function(k) {
        combn(treatment_levels, k, simplify = FALSE)
      }),
      recursive = FALSE
    )
    
    valid_subsets <- Filter(function(z) {
      if (length(z) == 1) return(TRUE)
      all(combn(z, 2, function(pair) !sig[pair[1], pair[2]]))
    }, all_subsets)
    
    maximal_subsets <- Filter(function(z) {
      !any(vapply(valid_subsets, function(other) {
        length(other) > length(z) && all(z %in% other)
      }, logical(1)))
    }, valid_subsets)
    
    # Order letters so the clique containing the largest estimated mean is "a".
    est_lookup <- setNames(ed[[estimate_col]], as.character(ed$treatment))
    clique_score <- vapply(maximal_subsets, function(z) {
      max(est_lookup[z], na.rm = TRUE)
    }, numeric(1))
    maximal_subsets <- maximal_subsets[order(clique_score, decreasing = TRUE)]
    
    letter_names <- letters[seq_along(maximal_subsets)]
    group_letters <- setNames(rep("", length(treatment_levels)), treatment_levels)
    
    for (j in seq_along(maximal_subsets)) {
      for (trt in maximal_subsets[[j]]) {
        group_letters[trt] <- paste0(group_letters[trt], letter_names[j])
      }
    }
    
    out <- tibble(
      site = factor(site_name, levels = site_levels),
      treatment = factor(treatment_levels, levels = treatment_levels),
      significance_group = unname(group_letters[treatment_levels])
    )
    
    # Suppress redundant "a" labels on figures when all treatments in a site share one group.
    out |>
      mutate(
        display_letter = if (dplyr::n_distinct(significance_group) <= 1L) "" else significance_group
      )
  })
}

args <- commandArgs(trailingOnly = TRUE)
file_from_env <- Sys.getenv("COMPANION_DATA_FILE", unset = "")
if (length(args)) {
  # An explicitly supplied file must exist: never fall back to another version.
  data_file <- args[1]
  if (!file.exists(data_file) && file.exists(file.path(project_dir, data_file))) {
    data_file <- file.path(project_dir, data_file)
  }
  if (!file.exists(data_file)) stop("Supplied workbook not found: ", data_file)
} else if (nzchar(file_from_env)) {
  data_file <- file_from_env
  if (!file.exists(data_file) && file.exists(file.path(project_dir, data_file))) {
    data_file <- file.path(project_dir, data_file)
  }
  if (!file.exists(data_file)) stop("COMPANION_DATA_FILE not found: ", data_file)
} else {
  candidates <- c(
    "Companion Project(20261120-154847).xlsx",  # verified final workbook
    "Data/Companion Project(20261120-154847).xlsx",
    "Data/Companion Project.xlsx"  # legacy path, use only if final workbook absent
  )
  found_files <- candidates[file.exists(candidates)]
  if (!length(found_files)) {
    found_files <- file.path(project_dir, candidates)
    found_files <- found_files[file.exists(found_files)]
  }
  if (!length(found_files)) {
    stop("Final verified workbook not found. Pass its path as the first Rscript argument. ",
         "Do not silently substitute an older workbook.")
  }
  data_file <- found_files[1]
}
message("Reading: ", normalizePath(data_file))
raw <- read_excel(data_file, sheet = "Complete Data") |> clean_names()

needed_columns <- c("site", "block", "plot", "treatment", "plant", "mortality",
                    "produced_seed", "filled", "empty", "weight_g",
                    "filled_proportion", "seed_total")
missing_columns <- setdiff(needed_columns, names(raw))
if (length(missing_columns)) {
  stop("Workbook is missing required columns: ", paste(missing_columns, collapse = ", "))
}

# Rename field sites for publication-facing outputs.
# Raw data labels are retained only at import; all downstream tables, models,
# and figures use Panhandle and Peninsula.
raw <- raw |>
  mutate(
    site = recode(
      as.character(site),
      "Joe" = "Panhandle",
      "Terry" = "Peninsula",
      .default = as.character(site)
    )
  )

dat <- raw |>
  transmute(
    site = factor(site, levels = c("Panhandle", "Peninsula")),
    block = factor(as.character(block)),
    plot = as.integer(plot),
    treatment = factor(treatment, levels = c("N", "F", "P")),
    plant = as.integer(plant),
    seed_total = as.numeric(seed_total),
    empty = as.numeric(empty),
    filled = as.numeric(filled),
    mortality = as.integer(mortality),
    produced_seed = as.integer(produced_seed),
    filled_proportion = as.numeric(filled_proportion),
    weight_g = as.numeric(weight_g),
    plot_id = interaction(site, plot, drop = TRUE, sep = "_"),
    site_block = interaction(site, block, drop = TRUE, sep = "_"),
    survived = 1L - mortality,
    set_seed = produced_seed,
    positive_weight_g = weight_g,
    # Structural zero only when the plug did not produce seed. If a plug is
    # recorded as producing seed but its seed mass is missing, retain NA rather
    # than incorrectly converting the missing measurement to 0 g.
    yield_g = case_when(
      produced_seed == 0 ~ 0,
      produced_seed == 1 & !is.na(weight_g) ~ weight_g,
      TRUE ~ NA_real_
    )
  )

unique_plants <- dat |> distinct(site, plot, plant) |> nrow()

validation <- tibble(
  check = c(
    "Total plug records", "Unique plug IDs", "Sites", "Plots",
    "Treatments", "Plugs per plot", "Mortality coded 0/1",
    "Produced seed coded 0/1", "Dead plugs did not produce seed",
    "Non-seed producers lack seed mass", "Seed producers missing seed mass"
  ),
  result = as.character(c(
    nrow(dat), unique_plants, n_distinct(dat$site), n_distinct(dat$plot_id),
    n_distinct(dat$treatment), min(count(dat, plot_id)$n),
    all(dat$mortality %in% c(0, 1)),
    all(dat$produced_seed %in% c(0, 1)),
    all(dat$produced_seed[dat$mortality == 1] == 0),
    all(is.na(dat$weight_g[dat$produced_seed == 0])),
    sum(dat$produced_seed == 1 & is.na(dat$weight_g))
  ))
)
print(validation)
write_table(validation, "00_validation.csv")

data_issues <- dat |>
  filter(
    (produced_seed == 1 & is.na(weight_g)) |
      (mortality == 1 & produced_seed == 1) |
      (produced_seed == 0 & !is.na(weight_g))
  ) |>
  select(site, block, plot, treatment, plant, mortality, produced_seed,
         seed_total, empty, filled, filled_proportion, weight_g)

write_table(data_issues, "00_data_issues.csv")
if (nrow(data_issues) > 0) {
  warning(
    "Data consistency issues detected. Review output/tables/00_data_issues.csv. ",
    "Plots containing a seed-producing plug with missing seed mass are ",
    "excluded from the primary seed-mass model until the missing mass is resolved."
  )
}

# ---- STRICT RANDOMIZED COMPLETE BLOCK VALIDATION ----
design_check <- dat |>
  distinct(site, block, site_block, plot, plot_id, treatment) |>
  count(site, block, treatment, name = "n_plots") |>
  tidyr::complete(site, block, treatment, fill = list(n_plots = 0L)) |>
  arrange(site, block, treatment)

plot_check <- dat |>
  group_by(site, plot_id) |>
  summarise(n_records = n(), n_blocks = n_distinct(site_block),
            n_treatments = n_distinct(treatment), .groups = "drop")

block_check <- dat |>
  distinct(site, site_block, plot_id, treatment) |>
  group_by(site, site_block) |>
  summarise(n_plots = n(), n_treatments = n_distinct(treatment),
            n_n = sum(treatment == "N"), n_f = sum(treatment == "F"),
            n_p = sum(treatment == "P"), .groups = "drop")

write_table(design_check, "00_design_check.csv")
write_table(plot_check, "00_plot_consistency_check.csv")
write_table(block_check, "00_block_completeness.csv")
print(block_check)

assertion <- c(
  nrow(dat) == 360,
  n_distinct(dat$site) == 2,
  n_distinct(dat$plot_id) == 36,
  n_distinct(dat$site_block) == 12,
  nrow(block_check) == 12,
  all(block_check$n_plots == 3L & block_check$n_treatments == 3L &
        block_check$n_n == 1L & block_check$n_f == 1L & block_check$n_p == 1L),
  all(plot_check$n_records == 10L & plot_check$n_blocks == 1L &
        plot_check$n_treatments == 1L),
  nrow(dat |> distinct(site, plot, plant)) == 360L,
  !anyNA(dat$site) && !anyNA(dat$block) && !anyNA(dat$treatment),
  !anyNA(dat$mortality) && !anyNA(dat$produced_seed),
  all(dat$mortality %in% c(0L, 1L)),
  all(dat$produced_seed %in% c(0L, 1L)),
  all(dat$produced_seed[dat$mortality == 1L] == 0L),
  sum(dat$produced_seed == 1L & is.na(dat$weight_g)) == 0L
)
if (!all(assertion)) {
  stop("Final data / RCBD validation FAILED. Inspect output/tables/00_block_completeness.csv ",
       "and output/tables/00_plot_consistency_check.csv. Do not run inferential models.")
}
message("PASS: 360 plug records, 36 plots, 12 complete RCBD blocks, ",
        "N/F/P each represented once per block.")

# Track the exact validated input used to reproduce these results.
writeLines(c(paste("Input:", normalizePath(data_file)),
             paste("MD5:", unname(tools::md5sum(data_file))),
             paste("Analysis timestamp:", Sys.time())),
           file.path(output_dir, "input_manifest.txt"))

plant_treatment_summary <- dat |>
  group_by(treatment) |>
  summarise(
    planted = n(),
    n_survived = sum(survived),
    n_mortality = sum(mortality),
    n_seed_producers = sum(produced_seed),
    n_survived_no_seed = sum(survived == 1 & produced_seed == 0),
    survival_rate = mean(survived),
    mortality_rate = mean(mortality),
    produced_seed_rate = mean(produced_seed),
    total_measured_weight_g = sum(weight_g, na.rm = TRUE),
    n_seed_producers_missing_weight = sum(produced_seed == 1 & is.na(weight_g)),
    mean_weight_per_planted_g = mean(yield_g, na.rm = TRUE),
    median_weight_per_planted_g = median(yield_g, na.rm = TRUE),
    mean_weight_producers_g = mean(weight_g[produced_seed == 1], na.rm = TRUE),
    median_weight_producers_g = median(weight_g[produced_seed == 1], na.rm = TRUE),
    sd_weight_producers_g = sd(weight_g[produced_seed == 1], na.rm = TRUE),
    mean_filled_proportion = mean(filled_proportion[produced_seed == 1], na.rm = TRUE),
    sd_filled_proportion = sd(filled_proportion[produced_seed == 1], na.rm = TRUE)
  )

print(plant_treatment_summary)
write_table(plant_treatment_summary, "01_treatment_descriptive_statistics.csv")

site_treatment_summary <- dat |>
  group_by(site, treatment) |>
  summarise(
    planted = n(),
    n_survived = sum(survived),
    n_mortality = sum(mortality),
    n_seed_producers = sum(produced_seed),
    n_survived_no_seed = sum(survived == 1 & produced_seed == 0),
    mortality_rate = mean(mortality),
    survival_rate = mean(survived),
    produced_seed_rate = mean(produced_seed),
    total_measured_weight_g = sum(weight_g, na.rm = TRUE),
    n_seed_producers_missing_weight = sum(produced_seed == 1 & is.na(weight_g)),
    mean_weight_per_planted_g = mean(yield_g, na.rm = TRUE),
    mean_weight_producers_g = mean(weight_g[produced_seed == 1], na.rm = TRUE),
    mean_filled_proportion = mean(filled_proportion[produced_seed == 1], na.rm = TRUE)
  )

print(site_treatment_summary)
write_table(site_treatment_summary, "02_site_treatment_descriptive_statistics.csv")

plot_dat <- dat |>
  group_by(site, block, site_block, plot, plot_id, treatment) |>
  summarise(
    planted = n(),
    n_survived = sum(survived),
    n_mortality = sum(mortality),
    n_seed_producers = sum(produced_seed),
    n_survived_no_seed = sum(survived == 1 & produced_seed == 0),
    mortality_rate = mean(mortality),
    survival_rate = mean(survived),
    produced_seed_rate = mean(produced_seed),
    weight_complete = !any(produced_seed == 1 & is.na(weight_g)),
    total_weight_g = if_else(
      weight_complete,
      sum(if_else(produced_seed == 0, 0, weight_g), na.rm = TRUE),
      NA_real_
    ),
    mean_weight_per_planted_g = if_else(
      weight_complete,
      total_weight_g / planted,
      NA_real_
    ),
    mean_weight_producers_g = if_else(
      sum(produced_seed == 1 & !is.na(weight_g)) > 0,
      mean(weight_g[produced_seed == 1], na.rm = TRUE),
      NA_real_
    ),
    total_filled = sum(filled, na.rm = TRUE),
    total_empty = sum(empty, na.rm = TRUE),
    total_seed_examined = total_filled + total_empty,
    pooled_filled_proportion = if_else(
      total_seed_examined > 0, total_filled / total_seed_examined, NA_real_
    )
  )

write_table(plot_dat, "03_plot_level_dataset.csv")

plot_summary <- plot_dat |>
  group_by(site, treatment) |>
  summarise(
    n_plots = n(),
    n_plots_weight_complete = sum(weight_complete),
    mean_total_weight = mean(total_weight_g, na.rm = TRUE),
    sd_total_weight = sd(total_weight_g, na.rm = TRUE),
    se_total_weight = sd_total_weight / sqrt(n_plots_weight_complete),
    mean_mortality = mean(mortality_rate),
    sd_mortality = sd(mortality_rate),
    se_mortality = sd_mortality / sqrt(n_plots),
    mean_produced_seed = mean(produced_seed_rate),
    sd_produced_seed = sd(produced_seed_rate),
    se_produced_seed = sd_produced_seed / sqrt(n_plots),
    mean_filled = mean(pooled_filled_proportion, na.rm = TRUE),
    sd_filled = sd(pooled_filled_proportion, na.rm = TRUE),
    n_plots_with_seed = sum(!is.na(pooled_filled_proportion)),
    se_filled = sd_filled / sqrt(n_plots_with_seed)
  )
write_table(plot_summary, "04_plot_level_summary_statistics.csv")

# ---- COMMON STATISTICAL FUNCTIONS ----
save_lrt <- function(reduced, full, filename) {
  res <- anova(reduced, full)
  print(res)
  write_table(as.data.frame(res), filename)
  res
}

model_fit_status <- function(fit, label) {
  tibble(model = label,
         converged = isTRUE(fit$fit$convergence == 0),
         positive_definite_hessian = isTRUE(fit$sdr$pdHess),
         AIC = AIC(fit), logLik = as.numeric(logLik(fit)))
}

initial_binomial_dispersion <- function(response) {
  f <- reformulate(c("treatment * site", "site:block"), response = response)
  g <- glm(f, data = dat, family = binomial(link = "logit"))
  chisq <- sum(residuals(g, type = "pearson")^2)
  df <- df.residual(g)
  tibble(response = response, initial_model = "fixed-block binomial GLM",
         pearson_chisq = chisq, residual_df = df,
         pearson_dispersion = chisq / df,
         approximate_upper_tail_p = pchisq(chisq, df, lower.tail = FALSE))
}

run_dharma <- function(fit, label, nsim = 1000L) {
  placeholder <- function(reason) {
    warning("DHARMa diagnostics incomplete for ", label, ": ", reason,
            ". Figures will still be saved; do NOT finalize model inference.")
    result <- tibble(model = label, check = "diagnostics_incomplete",
                     statistic = NA_real_, p_value = NA_real_, method = reason)
    write_table(result, paste0("diagnostics_", label, ".csv"))
    result
  }
  if (!requireNamespace("DHARMa", quietly = TRUE)) {
    return(placeholder("DHARMa package not installed"))
  }
  tryCatch({
    sim <- DHARMa::simulateResiduals(fittedModel = fit, n = nsim, refit = FALSE)
    diag_file <- file.path(figures_dir, paste0("DHARMa_", label, ".png"))
    grDevices::png(diag_file, width = 2000, height = 1500, res = 220)
    tryCatch(plot(sim), finally = grDevices::dev.off())
    message("DIAGNOSTIC FIGURE SAVED: ", diag_file)
    tests <- list(
      dispersion = DHARMa::testDispersion(sim, plot = FALSE),
      uniformity = DHARMa::testUniformity(sim, plot = FALSE),
      outliers = DHARMa::testOutliers(sim, plot = FALSE),
      zero_inflation = DHARMa::testZeroInflation(sim, plot = FALSE)
    )
    out <- purrr::imap_dfr(tests, function(z, nm) {
      tibble(model = label, check = nm,
             statistic = if (length(z$statistic)) as.numeric(z$statistic[[1]]) else NA_real_,
             p_value = z$p.value, method = as.character(z$method))
    })
    write_table(out, paste0("diagnostics_", label, ".csv"))
    out
  }, error = function(e) placeholder(conditionMessage(e)))
}

# Hierarchical random effects: site_block (six blocks in each site),
# and plot_id (36 experimental plots), with 10 plug outcomes per plot.
rcbd_random <- "(1 | site_block) + (1 | plot_id)"

# ---- 1. PRIMARY SEED-MASS MODEL (FIXED-BLOCK RCBD, PLOT AS UNIT) ----
weight_model_dat <- plot_dat |> filter(weight_complete, !is.na(total_weight_g))
if (nrow(weight_model_dat) != 36L) {
  stop("Primary model must include all 36 plots; missing seed mass must be resolved.")
}
weight_model_site_only <- lm(log1p(total_weight_g) ~ site + site:block,
                             data = weight_model_dat)
weight_model_additive <- lm(log1p(total_weight_g) ~ treatment + site + site:block,
                            data = weight_model_dat)
weight_model_interaction <- lm(log1p(total_weight_g) ~ treatment * site + site:block,
                               data = weight_model_dat)

weight_treatment_test <- anova(weight_model_site_only, weight_model_additive)
weight_interaction_test <- anova(weight_model_additive, weight_model_interaction)
weight_anova <- anova(weight_model_interaction)
print(weight_treatment_test)
print(weight_interaction_test)
print(weight_anova)
write_table(as.data.frame(weight_treatment_test), "15c_weight_overall_treatment_test.csv")
write_table(as.data.frame(weight_interaction_test), "15a_weight_interaction_test.csv")
write_table(as.data.frame(weight_anova), "15b_weight_anova.csv")

weight_emm_site <- emmeans(weight_model_interaction, ~ treatment | site, type = "link")
weight_pairs_site <- pairs(weight_emm_site, adjust = "tukey")
weight_emm_overall <- emmeans(weight_model_additive, ~ treatment, type = "link")
weight_pairs_overall <- pairs(weight_emm_overall, adjust = "tukey")
write_table(as.data.frame(confint(weight_emm_site)), "15_weight_emmeans_by_site_log_scale.csv")
write_table(as.data.frame(weight_pairs_site), "16_weight_pairwise_by_site.csv")
write_table(as.data.frame(confint(weight_emm_overall)), "17_weight_emmeans_overall_log_scale.csv")
write_table(as.data.frame(weight_pairs_overall), "18_weight_pairwise_overall.csv")
write_table(broom::tidy(weight_model_interaction), "19_weight_model_coefficients.csv")

weight_diag_file <- file.path(figures_dir, "Supplement_Weight_Model_Diagnostics.png")
grDevices::png(weight_diag_file, width = 2000, height = 1600, res = 250)
tryCatch({
  par(mfrow = c(2, 2))
  plot(weight_model_interaction)
}, finally = grDevices::dev.off())
message("DIAGNOSTIC FIGURE SAVED: ", weight_diag_file)
weight_shapiro <- shapiro.test(residuals(weight_model_interaction))
weight_diagnostics <- tibble(test = "Shapiro-Wilk residual normality",
                             statistic = unname(weight_shapiro$statistic),
                             p_value = weight_shapiro$p.value)
write_table(weight_diagnostics, "20_weight_model_diagnostics.csv")

# ---- 2. MORTALITY (PLUG LEVEL) ----
mortality_model_site_only <- glmmTMB(
  mortality ~ site + (1 | site_block) + (1 | plot_id),
  family = binomial(link = "logit"), data = dat)
mortality_model_additive <- glmmTMB(
  mortality ~ treatment + site + (1 | site_block) + (1 | plot_id),
  family = binomial(link = "logit"), data = dat)
mortality_model_interaction <- glmmTMB(
  mortality ~ treatment * site + (1 | site_block) + (1 | plot_id),
  family = binomial(link = "logit"), data = dat)

mortality_treatment_test <- save_lrt(mortality_model_site_only, mortality_model_additive,
                                     "08b_mortality_overall_treatment_test.csv")
mortality_interaction_test <- save_lrt(mortality_model_additive, mortality_model_interaction,
                                       "05a_mortality_interaction_test.csv")
mortality_emm_site <- emmeans(mortality_model_interaction, ~ treatment | site, type = "response")
mortality_emm_site_link <- emmeans(mortality_model_interaction, ~ treatment | site, type = "link")
mortality_pairs_site <- pairs(mortality_emm_site_link, adjust = "tukey")
mortality_emm_overall <- emmeans(mortality_model_additive, ~ treatment, type = "response")
mortality_pairs_overall <- pairs(emmeans(mortality_model_additive, ~ treatment, type = "link"), adjust = "tukey")
write_table(as.data.frame(confint(mortality_emm_site)), "05_mortality_emmeans_by_site.csv")
write_table(as.data.frame(mortality_pairs_site), "06_mortality_pairwise_by_site.csv")
write_table(as.data.frame(confint(mortality_emm_overall)), "07_mortality_emmeans_overall.csv")
write_table(as.data.frame(mortality_pairs_overall), "08_mortality_pairwise_overall.csv")

# ---- 3. SEED-PRODUCTION SUCCESS (PLUG LEVEL; DISTINCT FROM MORTALITY) ----
produced_seed_model_site_only <- glmmTMB(
  produced_seed ~ site + (1 | site_block) + (1 | plot_id),
  family = binomial(link = "logit"), data = dat)
produced_seed_model_additive <- glmmTMB(
  produced_seed ~ treatment + site + (1 | site_block) + (1 | plot_id),
  family = binomial(link = "logit"), data = dat)
produced_seed_model_interaction <- glmmTMB(
  produced_seed ~ treatment * site + (1 | site_block) + (1 | plot_id),
  family = binomial(link = "logit"), data = dat)

produced_seed_treatment_test <- save_lrt(produced_seed_model_site_only,
                                         produced_seed_model_additive,
                                         "09e_produced_seed_overall_treatment_test.csv")
produced_seed_interaction_test <- save_lrt(produced_seed_model_additive,
                                           produced_seed_model_interaction,
                                           "09f_produced_seed_interaction_test.csv")
produced_seed_emm_site <- emmeans(produced_seed_model_interaction, ~ treatment | site,
                                  type = "response")
produced_seed_emm_site_link <- emmeans(produced_seed_model_interaction, ~ treatment | site,
                                       type = "link")
produced_seed_pairs_site <- pairs(produced_seed_emm_site_link, adjust = "tukey")
produced_seed_emm_overall <- emmeans(produced_seed_model_additive, ~ treatment,
                                     type = "response")
produced_seed_pairs_overall <- pairs(emmeans(produced_seed_model_additive, ~ treatment, type = "link"),
                                     adjust = "tukey")
write_table(as.data.frame(confint(produced_seed_emm_site)), "09a_produced_seed_emmeans_by_site.csv")
write_table(as.data.frame(produced_seed_pairs_site), "09b_produced_seed_pairwise_by_site.csv")
write_table(as.data.frame(confint(produced_seed_emm_overall)), "09c_produced_seed_emmeans_overall.csv")
write_table(as.data.frame(produced_seed_pairs_overall), "09d_produced_seed_pairwise_overall.csv")

# ---- 4. FILLED-SEED PROPORTION (ONLY PLUGS THAT PRODUCED SEED) ----
seed_dat <- dat |>
  filter(produced_seed == 1L, !is.na(filled), !is.na(empty), filled + empty > 0) |>
  droplevels()
if (!nrow(seed_dat)) stop("No eligible seed-fill observations available.")
if (any(seed_dat$filled < 0 | seed_dat$empty < 0)) {
  stop("Filled and empty seed counts must be nonnegative.")
}

quality_model_site_only <- glmmTMB(
  cbind(filled, empty) ~ site + (1 | site_block) + (1 | plot_id),
  family = betabinomial(link = "logit"), data = seed_dat)
quality_model_additive <- glmmTMB(
  cbind(filled, empty) ~ treatment + site + (1 | site_block) + (1 | plot_id),
  family = betabinomial(link = "logit"), data = seed_dat)
quality_model_interaction <- glmmTMB(
  cbind(filled, empty) ~ treatment * site + (1 | site_block) + (1 | plot_id),
  family = betabinomial(link = "logit"), data = seed_dat)

quality_treatment_test <- save_lrt(quality_model_site_only, quality_model_additive,
                                   "10b_filled_seed_overall_treatment_test.csv")
quality_interaction_test <- save_lrt(quality_model_additive, quality_model_interaction,
                                     "10a_filled_seed_interaction_test.csv")
quality_emm_site <- emmeans(quality_model_interaction, ~ treatment | site,
                            type = "response")
quality_emm_site_link <- emmeans(quality_model_interaction, ~ treatment | site,
                                 type = "link")
quality_pairs_site <- pairs(quality_emm_site_link, adjust = "tukey")
quality_emm_overall <- emmeans(quality_model_additive, ~ treatment,
                               type = "response")
quality_pairs_overall <- pairs(emmeans(quality_model_additive, ~ treatment, type = "link"),
                               adjust = "tukey")
write_table(as.data.frame(confint(quality_emm_site)), "10_filled_seed_emmeans_by_site.csv")
write_table(as.data.frame(quality_pairs_site), "11_filled_seed_pairwise_by_site.csv")
write_table(as.data.frame(confint(quality_emm_overall)), "12_filled_seed_emmeans_overall.csv")
write_table(as.data.frame(quality_pairs_overall), "13_filled_seed_pairwise_overall.csv")

# ---- MODEL DIAGNOSTICS, DISPERSION, AND FIT STATUS ----
initial_dispersion <- bind_rows(
  initial_binomial_dispersion("mortality"),
  initial_binomial_dispersion("produced_seed"))
write_table(initial_dispersion, "09_initial_binomial_overdispersion.csv")

mortality_diagnostics <- run_dharma(mortality_model_interaction, "mortality")
produced_seed_diagnostics <- run_dharma(produced_seed_model_interaction, "seed_production")
quality_diagnostics <- run_dharma(quality_model_interaction, "filled_seed")
secondary_model_status <- bind_rows(
  model_fit_status(mortality_model_site_only, "mortality_site_only"),
  model_fit_status(mortality_model_additive, "mortality_additive"),
  model_fit_status(mortality_model_interaction, "mortality_interaction"),
  model_fit_status(produced_seed_model_site_only, "produced_seed_site_only"),
  model_fit_status(produced_seed_model_additive, "produced_seed_additive"),
  model_fit_status(produced_seed_model_interaction, "produced_seed_interaction"),
  model_fit_status(quality_model_site_only, "filled_seed_site_only"),
  model_fit_status(quality_model_additive, "filled_seed_additive"),
  model_fit_status(quality_model_interaction, "filled_seed_interaction"))
write_table(secondary_model_status, "09_model_fit_status.csv")
residual_alerts <- bind_rows(mortality_diagnostics,
                             produced_seed_diagnostics,
                             quality_diagnostics) |>
  mutate(needs_review = check == "diagnostics_incomplete" |
           (!is.na(p_value) & p_value < 0.05))
write_table(residual_alerts, "09_residual_alerts.csv")
if (any(residual_alerts$needs_review)) {
  warning("DHARMa diagnostics are missing or detected at least one potential model violation. ",
          "Inspect output/tables/09_residual_alerts.csv before reporting results.")
}
if (!all(secondary_model_status$converged & secondary_model_status$positive_definite_hessian)) {
  warning("At least one mixed model has convergence or Hessian concerns; inspect 09_model_fit_status.csv.")
}

# ---- BETA-BINOMIAL SENSITIVITY ANALYSIS FOR BINARY OUTCOMES ----
fit_betabinomial_sensitivity <- function(success, failure, label) {
  response <- paste0("cbind(", success, ", ", failure, ")")
  formula_add <- as.formula(paste(response, "~ treatment + site + site:block"))
  formula_int <- as.formula(paste(response, "~ treatment * site + site:block"))
  tryCatch({
    m0 <- glmmTMB(formula_add, family = betabinomial(link = "logit"), data = plot_dat)
    m1 <- glmmTMB(formula_int, family = betabinomial(link = "logit"), data = plot_dat)
    res <- save_lrt(m0, m1, paste0("sensitivity_", label, "_LRT.csv"))
    write_table(bind_rows(model_fit_status(m0, paste0(label, "_additive")),
                          model_fit_status(m1, paste0(label, "_interaction"))),
                paste0("sensitivity_", label, "_fit_status.csv"))
    run_dharma(m1, paste0("sensitivity_", label))
    invisible(list(additive = m0, interaction = m1, test = res))
  }, error = function(e) {
    warning("Beta-binomial sensitivity fit failed for ", label, ": ", conditionMessage(e))
    NULL
  })
}
plot_dat <- plot_dat |>
  mutate(n_alive = planted - n_mortality,
         n_no_seed = planted - n_seed_producers)
mortality_sensitivity <- fit_betabinomial_sensitivity("n_mortality", "n_alive", "mortality")
produced_seed_sensitivity <- fit_betabinomial_sensitivity("n_seed_producers", "n_no_seed",
                                                          "seed_production")

# ---- CONDITIONAL SEED MASS AMONG SEED-PRODUCING PLUGS ----
positive_dat <- dat |>
  filter(produced_seed == 1L, !is.na(weight_g), weight_g > 0) |>
  droplevels()
positive_weight_model_additive <- glmmTMB(
  log(weight_g) ~ treatment + site + site:block + (1 | plot_id),
  family = gaussian(), data = positive_dat)
positive_weight_model_interaction <- glmmTMB(
  log(weight_g) ~ treatment * site + site:block + (1 | plot_id),
  family = gaussian(), data = positive_dat)
positive_weight_interaction_test <- save_lrt(
  positive_weight_model_additive, positive_weight_model_interaction,
  "21a_positive_weight_interaction_test.csv")
positive_weight_emm <- emmeans(positive_weight_model_interaction, ~ treatment | site, type = "link")
positive_weight_pairs <- pairs(positive_weight_emm, adjust = "tukey")
write_table(as.data.frame(confint(positive_weight_emm)), "21_positive_weight_emmeans.csv")
write_table(as.data.frame(positive_weight_pairs), "22_positive_weight_pairwise.csv")
positive_weight_diagnostics <- run_dharma(positive_weight_model_interaction,
                                          "positive_seed_mass")
positive_weight_fit_status <- bind_rows(
  model_fit_status(positive_weight_model_additive, "positive_mass_additive"),
  model_fit_status(positive_weight_model_interaction, "positive_mass_interaction"))
write_table(positive_weight_fit_status, "21b_positive_weight_fit_status.csv")
if (!all(positive_weight_fit_status$converged & positive_weight_fit_status$positive_definite_hessian)) {
  warning("Conditional positive-mass model needs fit review.")
}

# Sensitivity comparison: simpler fixed-block linear model without (1 | plot_id)
# to document robustness given near-zero plot random-effect variance.
positive_weight_simple_additive <- lm(
  log(weight_g) ~ treatment + site + site:block,
  data = positive_dat
)
positive_weight_simple_interaction <- lm(
  log(weight_g) ~ treatment * site + site:block,
  data = positive_dat
)
positive_weight_simple_interaction_test <- anova(
  positive_weight_simple_additive,
  positive_weight_simple_interaction
)
positive_weight_simple_emm <- emmeans(
  positive_weight_simple_interaction,
  ~ treatment | site,
  type = "link"
)
positive_weight_simple_pairs <- pairs(positive_weight_simple_emm, adjust = "tukey")

plot_re_var <- as.numeric(VarCorr(positive_weight_model_interaction)$cond$plot_id)[1]
plot_re_sd <- sqrt(plot_re_var)

positive_weight_sensitivity_summary <- tibble(
  model = c(
    "Mixed model: glmmTMB with (1 | plot_id)",
    "Simpler fixed-block LM without (1 | plot_id)"
  ),
  n_producing_plugs = c(nrow(positive_dat), nrow(positive_dat)),
  plot_random_variance = c(plot_re_var, 0),
  plot_random_sd = c(plot_re_sd, 0),
  interaction_test_type = c("Likelihood-ratio test (chi-sq)", "F-test"),
  df_num = c(
    as.numeric(positive_weight_interaction_test$`Chi Df`[2]),
    as.numeric(positive_weight_simple_interaction_test$Df[2])
  ),
  df_den = c(
    NA_real_,
    as.numeric(positive_weight_simple_interaction_test$Res.Df[2])
  ),
  interaction_statistic = c(
    as.numeric(positive_weight_interaction_test$Chisq[2]),
    as.numeric(positive_weight_simple_interaction_test$F[2])
  ),
  interaction_p_value = c(
    as.numeric(positive_weight_interaction_test$`Pr(>Chisq)`[2]),
    as.numeric(positive_weight_simple_interaction_test$`Pr(>F)`[2])
  ),
  aic_interaction = c(
    AIC(positive_weight_model_interaction),
    AIC(positive_weight_simple_interaction)
  ),
  loglik_interaction = c(
    as.numeric(logLik(positive_weight_model_interaction)),
    as.numeric(logLik(positive_weight_simple_interaction))
  )
)

positive_weight_sensitivity_contrasts <- bind_rows(
  as.data.frame(positive_weight_pairs) |>
    transmute(
      model = "Mixed model: glmmTMB with (1 | plot_id)",
      site = as.character(site),
      contrast = as.character(contrast),
      estimate = as.numeric(estimate),
      SE = as.numeric(SE),
      p_value_tukey = as.numeric(p.value)
    ),
  as.data.frame(positive_weight_simple_pairs) |>
    transmute(
      model = "Simpler fixed-block LM without (1 | plot_id)",
      site = as.character(site),
      contrast = as.character(contrast),
      estimate = as.numeric(estimate),
      SE = as.numeric(SE),
      p_value_tukey = as.numeric(p.value)
    )
)

write_table(positive_weight_sensitivity_summary, "22b_positive_weight_random_effect_sensitivity.csv")
write_table(positive_weight_sensitivity_contrasts, "22c_positive_weight_sensitivity_contrasts.csv")

# ---- SIGNIFICANCE LETTERS FOR FIGURES & TABLES ----
weight_letters <- make_cld_three(weight_pairs_site, weight_emm_site)
mortality_letters <- make_cld_three(mortality_pairs_site, mortality_emm_site)
produced_seed_letters <- make_cld_three(produced_seed_pairs_site, produced_seed_emm_site)
quality_letters <- make_cld_three(quality_pairs_site, quality_emm_site)
positive_weight_letters <- make_cld_three(positive_weight_pairs, positive_weight_emm)

write_table(weight_letters, "25_weight_significance_letters.csv")
write_table(mortality_letters, "26_mortality_significance_letters.csv")
write_table(produced_seed_letters, "26b_produced_seed_significance_letters.csv")
write_table(quality_letters, "27_filled_seed_significance_letters.csv")
write_table(positive_weight_letters, "28_positive_weight_significance_letters.csv")

# ========================================================================
# SUPPLEMENTAL TABLES (PUBLICATION & EXACT VERSIONS)
# ========================================================================

extract_lcl <- function(dat_df) {
  col <- intersect(c("lower.CL", "asymp.LCL", "LCL", "conf.low"), names(dat_df))[1]
  if (is.null(col) || length(col) == 0L || is.na(col)) {
    col <- grep("lcl|lower", names(dat_df), ignore.case = TRUE, value = TRUE)[1]
  }
  if (is.null(col) || length(col) == 0L || is.na(col)) {
    stop("Could not find lower 95% CI column in summary output. Available columns: ",
         paste(names(dat_df), collapse = ", "))
  }
  as.numeric(dat_df[[col]])
}

extract_ucl <- function(dat_df) {
  col <- intersect(c("upper.CL", "asymp.UCL", "UCL", "conf.high"), names(dat_df))[1]
  if (is.null(col) || length(col) == 0L || is.na(col)) {
    col <- grep("ucl|upper", names(dat_df), ignore.case = TRUE, value = TRUE)[1]
  }
  if (is.null(col) || length(col) == 0L || is.na(col)) {
    stop("Could not find upper 95% CI column in summary output. Available columns: ",
         paste(names(dat_df), collapse = ", "))
  }
  as.numeric(dat_df[[col]])
}

# ---- TABLE S1: Model-estimated marginal means, 95% CIs, and Tukey groups ----
build_s1_linear <- function(emm_link_obj, letters_df, outcome_label) {
  emm_df <- as.data.frame(confint(emm_link_obj, level = 0.95))
  tibble(
    outcome = outcome_label,
    model_family = "Linear model (log1p)",
    site = factor(emm_df$site, levels = c("Panhandle", "Peninsula")),
    treatment = factor(emm_df$treatment, levels = c("N", "F", "P")),
    fitted_scale = "log1p(g plot^-1)",
    fitted_estimate = as.numeric(emm_df$emmean),
    fitted_se = as.numeric(emm_df$SE),
    df = if ("df" %in% names(emm_df)) as.numeric(emm_df$df) else NA_real_,
    fitted_lower_95ci = extract_lcl(emm_df),
    fitted_upper_95ci = extract_ucl(emm_df),
    response_scale = "g plot^-1 (expm1 back-transformed)",
    response_estimate = expm1(fitted_estimate),
    response_lower_95ci = pmax(expm1(fitted_lower_95ci), 0),
    response_upper_95ci = expm1(fitted_upper_95ci)
  ) |>
    left_join(letters_df |> select(site, treatment, tukey_group = significance_group),
              by = c("site", "treatment"))
}

build_s1_logistic <- function(emm_resp_obj, emm_link_obj, letters_df, outcome_label, family_label) {
  dfr <- as.data.frame(confint(emm_resp_obj, level = 0.95))
  dfl <- as.data.frame(confint(emm_link_obj, level = 0.95))
  tibble(
    outcome = outcome_label,
    model_family = family_label,
    site = factor(dfr$site, levels = c("Panhandle", "Peninsula")),
    treatment = factor(dfr$treatment, levels = c("N", "F", "P")),
    fitted_scale = "logit (log-odds)",
    fitted_estimate = as.numeric(dfl$emmean),
    fitted_se = as.numeric(dfl$SE),
    df = if ("df" %in% names(dfl)) as.numeric(dfl$df) else NA_real_,
    fitted_lower_95ci = extract_lcl(dfl),
    fitted_upper_95ci = extract_ucl(dfl),
    response_scale = "probability",
    response_estimate = as.numeric(dfr$prob),
    response_lower_95ci = extract_lcl(dfr),
    response_upper_95ci = extract_ucl(dfr)
  ) |>
    left_join(letters_df |> select(site, treatment, tukey_group = significance_group),
              by = c("site", "treatment"))
}

table_s1_exact <- bind_rows(
  build_s1_linear(weight_emm_site, weight_letters, "Total harvested seed mass (g plot^-1)"),
  build_s1_logistic(mortality_emm_site, mortality_emm_site_link, mortality_letters,
                    "Plug mortality (%)", "Binomial GLMM (logit)"),
  build_s1_logistic(produced_seed_emm_site, produced_seed_emm_site_link, produced_seed_letters,
                    "Seed-production success (%)", "Binomial GLMM (logit)"),
  build_s1_logistic(quality_emm_site, quality_emm_site_link, quality_letters,
                    "Filled-seed proportion (%)", "Beta-binomial GLMM (logit)")
) |>
  arrange(
    factor(outcome, levels = c(
      "Total harvested seed mass (g plot^-1)",
      "Plug mortality (%)",
      "Seed-production success (%)",
      "Filled-seed proportion (%)"
    )),
    site,
    treatment
  )

table_s1_pub <- table_s1_exact |>
  mutate(
    is_seed_mass = grepl("seed mass", outcome, ignore.case = TRUE),
    Estimated_Mean = if_else(
      is_seed_mass,
      formatC(response_estimate, format = "f", digits = 2),
      paste0(formatC(response_estimate * 100, format = "f", digits = 1), "%")
    ),
    CI_95 = if_else(
      is_seed_mass,
      paste0(
        formatC(response_lower_95ci, format = "f", digits = 2), "–",
        formatC(response_upper_95ci, format = "f", digits = 2)
      ),
      paste0(
        formatC(response_lower_95ci * 100, format = "f", digits = 1), "%–",
        formatC(response_upper_95ci * 100, format = "f", digits = 1), "%"
      )
    ),
    Estimate_with_95CI_and_Group = paste0(Estimated_Mean, " (", CI_95, ") ", tukey_group)
  ) |>
  select(
    Outcome = outcome,
    Site = site,
    Treatment = treatment,
    Estimated_Mean,
    CI_95,
    Tukey_Group = tukey_group,
    Estimate_with_95CI_and_Group
  )

write_table(table_s1_exact, "Table_S1_Exact_EMMs_95CI.csv")
write_table(table_s1_pub, "Table_S1_Publication.csv")

# ---- TABLE S2: Tukey-adjusted pairwise contrasts within site ----
build_s2_contrasts <- function(pairs_link_obj, outcome_label, is_logistic = TRUE,
                               fitted_scale_label = NULL) {
  contr_df <- as.data.frame(summary(pairs_link_obj, infer = c(TRUE, TRUE)))
  stat_col <- intersect(c("t.ratio", "z.ratio"), names(contr_df))[1]
  stat_type <- if (!is.na(stat_col) && stat_col == "t.ratio") "t" else "z"
  est <- as.numeric(contr_df$estimate)
  lcl <- extract_lcl(contr_df)
  ucl <- extract_ucl(contr_df)
  scale_str <- if (!is.null(fitted_scale_label)) {
    fitted_scale_label
  } else if (is_logistic) {
    "logit (log-odds)"
  } else {
    "log1p(g plot^-1)"
  }
  
  tibble(
    outcome = outcome_label,
    site = factor(contr_df$site, levels = c("Panhandle", "Peninsula")),
    contrast = as.character(contr_df$contrast),
    fitted_scale = scale_str,
    fitted_contrast_estimate = est,
    fitted_se = as.numeric(contr_df$SE),
    df = if ("df" %in% names(contr_df)) as.numeric(contr_df$df) else NA_real_,
    fitted_lower_95ci = lcl,
    fitted_upper_95ci = ucl,
    odds_ratio = if (is_logistic) exp(est) else NA_real_,
    or_lower_95ci = if (is_logistic) exp(lcl) else NA_real_,
    or_upper_95ci = if (is_logistic) exp(ucl) else NA_real_,
    test_statistic_type = stat_type,
    test_statistic = as.numeric(contr_df[[stat_col]]),
    p_value_tukey = as.numeric(contr_df$p.value),
    significant_0_05 = !is.na(contr_df$p.value) & contr_df$p.value < 0.05
  )
}

table_s2_exact <- bind_rows(
  build_s2_contrasts(weight_pairs_site, "Total harvested seed mass (g plot^-1)", is_logistic = FALSE),
  build_s2_contrasts(mortality_pairs_site, "Plug mortality (%)", is_logistic = TRUE),
  build_s2_contrasts(produced_seed_pairs_site, "Seed-production success (%)", is_logistic = TRUE),
  build_s2_contrasts(quality_pairs_site, "Filled-seed proportion (%)", is_logistic = TRUE),
  build_s2_contrasts(
    positive_weight_pairs,
    "Conditional seed mass (g plug^-1; seed-producing plugs only)",
    is_logistic = FALSE,
    fitted_scale_label = "log(g plug^-1)"
  )
) |>
  arrange(
    factor(outcome, levels = c(
      "Total harvested seed mass (g plot^-1)",
      "Plug mortality (%)",
      "Seed-production success (%)",
      "Filled-seed proportion (%)",
      "Conditional seed mass (g plug^-1; seed-producing plugs only)"
    )),
    site,
    factor(contrast, levels = c("N - F", "N - P", "F - P"))
  )

table_s2_pub <- table_s2_exact |>
  mutate(
    Fitted_Contrast_95CI = paste0(
      formatC(fitted_contrast_estimate, format = "f", digits = 2), " (",
      formatC(fitted_lower_95ci, format = "f", digits = 2), " to ",
      formatC(fitted_upper_95ci, format = "f", digits = 2), ")"
    ),
    Odds_Ratio_95CI = if_else(
      is.na(odds_ratio),
      "—",
      paste0(
        formatC(odds_ratio, format = "f", digits = 2), " (",
        formatC(or_lower_95ci, format = "f", digits = 2), " to ",
        formatC(or_upper_95ci, format = "f", digits = 2), ")"
      )
    ),
    Test_Statistic = if_else(
      test_statistic_type == "t",
      paste0("t(", round(df), ") = ", formatC(test_statistic, format = "f", digits = 2)),
      paste0("z = ", formatC(test_statistic, format = "f", digits = 2))
    ),
    Tukey_P_Value = format_p_cell(p_value_tukey)
  ) |>
  select(
    Outcome = outcome,
    Site = site,
    Contrast = contrast,
    Fitted_Contrast_95CI,
    Odds_Ratio_95CI,
    Test_Statistic,
    Tukey_P_Value
  )

write_table(table_s2_exact, "Table_S2_Exact_Tukey_Contrasts_OR_95CI.csv")
write_table(table_s2_pub, "Table_S2_Publication.csv")

# ---- TABLE S3: Global treatment & treatment x site nested model tests ----
extract_lm_nested <- function(aov_obj, m_red, m_full, outcome_label, effect_label, comp_label) {
  df <- as.data.frame(aov_obj)
  tibble(
    outcome = outcome_label,
    effect_tested = effect_label,
    model_comparison = comp_label,
    blocking_random_structure = "Fixed site:block",
    n_observations = stats::nobs(m_full),
    test_method = "F-test",
    df_num = as.numeric(df$Df[2]),
    df_den = as.numeric(df$Res.Df[2]),
    statistic = as.numeric(df$F[2]),
    p_value = as.numeric(df$`Pr(>F)`[2]),
    aic_reduced = AIC(m_red),
    aic_full = AIC(m_full),
    loglik_reduced = as.numeric(logLik(m_red)),
    loglik_full = as.numeric(logLik(m_full)),
    significant_0_05 = !is.na(df$`Pr(>F)`[2]) && df$`Pr(>F)`[2] < 0.05
  )
}

extract_glmm_nested <- function(lrt_obj, m_red, m_full, outcome_label, effect_label, comp_label,
                                blocking_structure = "(1 | site_block) + (1 | plot_id)") {
  df <- as.data.frame(lrt_obj)
  tibble(
    outcome = outcome_label,
    effect_tested = effect_label,
    model_comparison = comp_label,
    blocking_random_structure = blocking_structure,
    n_observations = stats::nobs(m_full),
    test_method = "Likelihood-ratio test",
    df_num = as.numeric(df$`Chi Df`[2]),
    df_den = NA_real_,
    statistic = as.numeric(df$Chisq[2]),
    p_value = as.numeric(df$`Pr(>Chisq)`[2]),
    aic_reduced = as.numeric(df$AIC[1]),
    aic_full = as.numeric(df$AIC[2]),
    loglik_reduced = as.numeric(df$logLik[1]),
    loglik_full = as.numeric(df$logLik[2]),
    significant_0_05 = !is.na(df$`Pr(>Chisq)`[2]) && df$`Pr(>Chisq)`[2] < 0.05
  )
}

table_s3_exact <- bind_rows(
  extract_lm_nested(weight_treatment_test, weight_model_site_only, weight_model_additive,
                    "Total harvested seed mass (g plot^-1)", "Global treatment", "Site-only vs. Additive"),
  extract_lm_nested(weight_interaction_test, weight_model_additive, weight_model_interaction,
                    "Total harvested seed mass (g plot^-1)", "Treatment × site interaction", "Additive vs. Interaction"),
  extract_glmm_nested(mortality_treatment_test, mortality_model_site_only, mortality_model_additive,
                      "Plug mortality (%)", "Global treatment", "Site-only vs. Additive"),
  extract_glmm_nested(mortality_interaction_test, mortality_model_additive, mortality_model_interaction,
                      "Plug mortality (%)", "Treatment × site interaction", "Additive vs. Interaction"),
  extract_glmm_nested(produced_seed_treatment_test, produced_seed_model_site_only, produced_seed_model_additive,
                      "Seed-production success (%)", "Global treatment", "Site-only vs. Additive"),
  extract_glmm_nested(produced_seed_interaction_test, produced_seed_model_additive, produced_seed_model_interaction,
                      "Seed-production success (%)", "Treatment × site interaction", "Additive vs. Interaction"),
  extract_glmm_nested(quality_treatment_test, quality_model_site_only, quality_model_additive,
                      "Filled-seed proportion (%)", "Global treatment", "Site-only vs. Additive"),
  extract_glmm_nested(quality_interaction_test, quality_model_additive, quality_model_interaction,
                      "Filled-seed proportion (%)", "Treatment × site interaction", "Additive vs. Interaction"),
  extract_glmm_nested(
    positive_weight_interaction_test,
    positive_weight_model_additive,
    positive_weight_model_interaction,
    "Conditional seed mass (g plug^-1; seed-producing plugs only)",
    "Treatment × site interaction",
    "Additive vs. Interaction",
    blocking_structure = "Fixed site:block + (1 | plot_id)"
  )
)

table_s3_pub <- table_s3_exact |>
  mutate(
    Test_Statistic = if_else(
      test_method == "F-test",
      paste0("F(", as.integer(df_num), ", ", as.integer(df_den), ") = ",
             formatC(statistic, format = "f", digits = 2)),
      paste0("χ²(", as.integer(df_num), ") = ",
             formatC(statistic, format = "f", digits = 2))
    ),
    P_Value = format_p_cell(p_value)
  ) |>
  select(
    Outcome = outcome,
    Effect_Tested = effect_tested,
    Model_Comparison = model_comparison,
    Test_Statistic,
    P_Value
  )

write_table(table_s3_exact, "Table_S3_Exact_Nested_Model_Tests.csv")
write_table(table_s3_pub, "Table_S3_Publication.csv")

# ========================================================================
# PUBLICATION & SUPPLEMENTAL FIGURES
# ========================================================================

weight_interaction_p <- weight_interaction_test$`Pr(>F)`[2]
mortality_interaction_p <- mortality_interaction_test$`Pr(>Chisq)`[2]
produced_seed_interaction_p <- produced_seed_interaction_test$`Pr(>Chisq)`[2]
quality_interaction_p <- quality_interaction_test$`Pr(>Chisq)`[2]

# Set to FALSE before final journal submission if subtitles belong only in captions
show_plot_subtitles <- TRUE
wrap_sub <- function(txt, width = 82) {
  if (!show_plot_subtitles || is.null(txt)) return(NULL)
  stringr::str_wrap(txt, width = width)
}

# Consistent colorblind-safe palette across all figures
trt_palette <- c(N = "#56B4E9", F = "#009E73", P = "#E69F00")

theme_manuscript <- function() {
  theme_classic(base_size = 13) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 15),
      axis.title = element_text(face = "bold", size = 14),
      axis.text = element_text(size = 13, color = "black"),
      plot.subtitle = element_text(size = 11.5, margin = margin(b = 8)),
      panel.spacing = unit(1.2, "lines")
    )
}

# ---- FIGURE 2: Total harvested seed mass (shared y-axis) ----
weight_letter_pos <- weight_model_dat |>
  group_by(site, treatment) |>
  summarise(y = max(total_weight_g, na.rm = TRUE), .groups = "drop") |>
  left_join(weight_letters, by = c("site", "treatment")) |>
  mutate(
    global_max = max(y, na.rm = TRUE),
    y = y + pmax(global_max * 0.06, 2)
  )

fig_weight <- ggplot(weight_model_dat, aes(x = treatment, y = total_weight_g, fill = treatment)) +
  geom_boxplot(width = 0.55, alpha = 0.70, outlier.shape = NA) +
  geom_jitter(width = 0.10, size = 2.4, alpha = 0.80, shape = 21, color = "black") +
  geom_text(
    data = weight_letter_pos,
    aes(x = treatment, y = y, label = display_letter),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 5
  ) +
  facet_wrap(~ site, nrow = 1) +
  scale_fill_manual(values = trt_palette) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.14))) +
  labs(
    title = NULL,
    subtitle = wrap_sub(paste0(
      "Letters indicate Tukey-adjusted differences within site (α = 0.05); treatment × site ",
      format_p(weight_interaction_p)
    )),
    x = "Treatment",
    y = "Total harvested seed mass per plot (g)"
  ) +
  theme_manuscript()

print(fig_weight)
save_plot("Figure_2_Total_Seed_Mass.png", fig_weight, width = 8.5, height = 5.2)

# ---- FIGURE 3: Plug mortality ----
mortality_max_pts <- plot_dat |>
  group_by(site, treatment) |>
  summarise(max_pt = max(mortality_rate, na.rm = TRUE), .groups = "drop")

mortality_plot_dat <- plot_summary |>
  left_join(mortality_letters, by = c("site", "treatment")) |>
  left_join(mortality_max_pts, by = c("site", "treatment")) |>
  mutate(label_y = pmax(mean_mortality + se_mortality, max_pt) + 0.06)

fig_mortality <- ggplot(mortality_plot_dat, aes(x = treatment, y = mean_mortality, fill = treatment)) +
  geom_col(width = 0.58, alpha = 0.75, color = "black", linewidth = 0.4) +
  geom_errorbar(
    aes(
      ymin = pmax(mean_mortality - se_mortality, 0),
      ymax = pmin(mean_mortality + se_mortality, 1)
    ),
    width = 0.16,
    linewidth = 0.5
  ) +
  geom_jitter(
    data = plot_dat,
    aes(x = treatment, y = mortality_rate, fill = treatment),
    width = 0.10, height = 0, size = 2.2, alpha = 0.75, shape = 21, color = "black"
  ) +
  geom_text(
    aes(y = label_y, label = display_letter),
    fontface = "bold",
    size = 5,
    vjust = 0
  ) +
  facet_wrap(~ site, nrow = 1) +
  scale_fill_manual(values = trt_palette) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, 1.15),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = NULL,
    subtitle = wrap_sub(paste0(
      "Bars show plot-level means ± SE; letters indicate Tukey-adjusted differences within site (α = 0.05); treatment × site ",
      format_p(mortality_interaction_p)
    )),
    x = "Treatment",
    y = "Mortality (%)"
  ) +
  theme_manuscript()

print(fig_mortality)
save_plot("Figure_3_Plug_Mortality.png", fig_mortality, width = 8.5, height = 5.2)

# ---- FIGURE S2: Site × treatment interaction in seed mass ----
weight_interaction_summary <- weight_model_dat |>
  group_by(site, treatment) |>
  summarise(mean_weight = mean(total_weight_g), se_weight = sd(total_weight_g) / sqrt(n()), .groups = "drop") |>
  left_join(weight_letters, by = c("site", "treatment"))

pd_dodge <- position_dodge(width = 0.18)

fig_interaction <- ggplot(
  weight_interaction_summary,
  aes(x = treatment, y = mean_weight, group = site, shape = site, linetype = site)
) +
  geom_line(position = pd_dodge, linewidth = 0.8) +
  geom_point(position = pd_dodge, size = 3.2) +
  geom_errorbar(
    aes(ymin = pmax(mean_weight - se_weight, 0), ymax = mean_weight + se_weight),
    position = pd_dodge,
    width = 0.08
  ) +
  geom_text(
    aes(y = mean_weight + se_weight + 3.5, label = display_letter),
    position = pd_dodge,
    fontface = "bold",
    size = 4.5,
    show.legend = FALSE
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.16))) +
  labs(
    title = NULL,
    subtitle = wrap_sub(paste0(
      "Mean total harvested seed mass per plot ± SE; letters compare treatments within site (α = 0.05); treatment × site ",
      format_p(weight_interaction_p)
    )),
    x = "Treatment",
    y = "Total harvested seed mass per plot (g)",
    shape = "Site",
    linetype = "Site"
  ) +
  theme_manuscript() +
  theme(legend.position = "top")

print(fig_interaction)
save_plot("Figure_S2_Seed_Mass_Interaction.png", fig_interaction, width = 8.5, height = 5.2)

# ---- FIGURE S3: Seed mass among seed-producing plugs (shared y-axis) ----
positive_weight_letter_pos <- positive_dat |>
  group_by(site, treatment) |>
  summarise(y = max(weight_g, na.rm = TRUE), .groups = "drop") |>
  left_join(positive_weight_letters, by = c("site", "treatment")) |>
  mutate(
    global_max = max(y, na.rm = TRUE),
    y = y + pmax(global_max * 0.06, 0.5)
  )

fig_positive_weight <- positive_dat |>
  ggplot(aes(x = treatment, y = weight_g, fill = treatment)) +
  geom_boxplot(width = 0.55, alpha = 0.70, outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.70, size = 2, shape = 21, color = "black") +
  geom_text(
    data = positive_weight_letter_pos,
    aes(x = treatment, y = y, label = display_letter),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 5
  ) +
  facet_wrap(~ site, nrow = 1) +
  scale_fill_manual(values = trt_palette) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.14))) +
  labs(
    title = NULL,
    subtitle = wrap_sub("Letters indicate Tukey-adjusted differences within site (α = 0.05); nonreproductive plugs excluded"),
    x = "Treatment",
    y = "Harvested seed mass per plug (g)"
  ) +
  theme_manuscript()

print(fig_positive_weight)
save_plot("Figure_S3_Seed_Mass_Producing_Plugs.png", fig_positive_weight, width = 8.5, height = 5.2)

# ---- FIGURE S4: Seed-production success ----
produced_seed_max_pts <- plot_dat |>
  group_by(site, treatment) |>
  summarise(max_pt = max(produced_seed_rate, na.rm = TRUE), .groups = "drop")

produced_seed_plot_dat <- plot_summary |>
  left_join(produced_seed_letters, by = c("site", "treatment")) |>
  left_join(produced_seed_max_pts, by = c("site", "treatment")) |>
  mutate(label_y = pmax(mean_produced_seed + se_produced_seed, max_pt) + 0.06)

fig_produced_seed <- ggplot(
  produced_seed_plot_dat,
  aes(x = treatment, y = mean_produced_seed, fill = treatment)
) +
  geom_col(width = 0.58, alpha = 0.75, color = "black", linewidth = 0.4) +
  geom_errorbar(
    aes(
      ymin = pmax(mean_produced_seed - se_produced_seed, 0),
      ymax = pmin(mean_produced_seed + se_produced_seed, 1)
    ),
    width = 0.16,
    linewidth = 0.5
  ) +
  geom_jitter(
    data = plot_dat,
    aes(x = treatment, y = produced_seed_rate, fill = treatment),
    width = 0.10, height = 0, size = 2.2, alpha = 0.75, shape = 21, color = "black"
  ) +
  geom_text(
    aes(y = label_y, label = display_letter),
    fontface = "bold",
    size = 5,
    vjust = 0
  ) +
  facet_wrap(~ site, nrow = 1) +
  scale_fill_manual(values = trt_palette) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, 1.15),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = NULL,
    subtitle = wrap_sub(paste0(
      "Bars show plot-level means ± SE; letters indicate Tukey-adjusted differences within site (α = 0.05); treatment × site ",
      format_p(produced_seed_interaction_p)
    )),
    x = "Treatment",
    y = "Plugs producing seed (%)"
  ) +
  theme_manuscript()

print(fig_produced_seed)
save_plot("Figure_S4_Seed_Production_Success.png", fig_produced_seed, width = 8.5, height = 5.2)

# ---- FIGURE S5: Filled-seed proportion ----
quality_max_pts <- plot_dat |>
  filter(!is.na(pooled_filled_proportion)) |>
  group_by(site, treatment) |>
  summarise(max_pt = max(pooled_filled_proportion, na.rm = TRUE), .groups = "drop")

quality_plot_dat <- plot_summary |>
  left_join(quality_letters, by = c("site", "treatment")) |>
  left_join(quality_max_pts, by = c("site", "treatment")) |>
  mutate(label_y = pmax(mean_filled + se_filled, max_pt) + 0.06)

fig_filled <- ggplot(quality_plot_dat, aes(x = treatment, y = mean_filled, fill = treatment)) +
  geom_col(width = 0.58, alpha = 0.75, color = "black", linewidth = 0.4) +
  geom_errorbar(
    aes(
      ymin = pmax(mean_filled - se_filled, 0),
      ymax = pmin(mean_filled + se_filled, 1)
    ),
    width = 0.16,
    linewidth = 0.5
  ) +
  geom_jitter(
    data = plot_dat |> filter(!is.na(pooled_filled_proportion)),
    aes(x = treatment, y = pooled_filled_proportion, fill = treatment),
    width = 0.10, height = 0, size = 2.2, alpha = 0.75, shape = 21, color = "black"
  ) +
  geom_text(
    aes(y = label_y, label = display_letter),
    fontface = "bold",
    size = 5,
    vjust = 0
  ) +
  facet_wrap(~ site, nrow = 1) +
  scale_fill_manual(values = trt_palette) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, 1.15),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = NULL,
    subtitle = wrap_sub(paste0(
      "Bars show plot-level means ± SE; no significant pairwise differences within site (α = 0.05); treatment × site ",
      format_p(quality_interaction_p)
    )),
    x = "Treatment",
    y = "Filled seeds (%)"
  ) +
  theme_manuscript()

print(fig_filled)
save_plot("Figure_S5_Filled_Seed_Proportion.png", fig_filled, width = 8.5, height = 5.2)

# ---- FIGURE S6: Seed mass vs. filled-seed proportion ----
cor_dat <- seed_dat |>
  filter(!is.na(weight_g), !is.na(filled_proportion))
weight_quality_cor <- cor.test(cor_dat$weight_g, cor_dat$filled_proportion,
                               method = "spearman", exact = FALSE)
correlation_results <- tibble(
  statistic = unname(weight_quality_cor$statistic),
  rho = unname(weight_quality_cor$estimate),
  p_value = weight_quality_cor$p.value,
  n = nrow(cor_dat)
)
print(correlation_results)
write_table(correlation_results, "23_weight_vs_filled_seed_correlation.csv")

fig_quality_weight <- cor_dat |>
  ggplot(aes(x = weight_g, y = filled_proportion, shape = site)) +
  geom_point(alpha = 0.65, size = 2.2) +
  facet_wrap(~ treatment) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    title = NULL,
    subtitle = wrap_sub("Seed-producing Liatris plugs only"),
    x = "Harvested seed mass per plug (g)",
    y = "Filled-seed proportion",
    shape = "Site"
  ) +
  theme_manuscript() +
  theme(legend.position = "top")

print(fig_quality_weight)
save_plot("Figure_S6_Seed_Mass_vs_Seed_Filling.png", fig_quality_weight, width = 9, height = 5.2)

# ---- ESTIMATED FILLED-SEED MASS (DESCRIPTIVE PROXY, NOT VIABILITY) ----
dat <- dat |>
  mutate(estimated_filled_weight_g = case_when(
    produced_seed == 0 ~ 0,
    !is.na(weight_g) & !is.na(filled_proportion) ~ weight_g * filled_proportion,
    TRUE ~ NA_real_
  ))

estimated_filled_summary <- dat |>
  group_by(site, treatment) |>
  summarise(
    estimated_filled_weight_g = if_else(any(is.na(estimated_filled_weight_g)),
                                        NA_real_, sum(estimated_filled_weight_g)),
    estimated_filled_weight_per_planted_g = if_else(
      any(is.na(estimated_filled_weight_g)), NA_real_,
      mean(estimated_filled_weight_g)),
    n_missing_filled_weight = sum(is.na(estimated_filled_weight_g))
  )
write_table(estimated_filled_summary, "24_estimated_filled_seed_mass.csv")

# ---- CONFIRM ALL R-GENERATED FIGURES ----
# Note: Figure 1 and Figure S1 are external diagrams/photographs not generated by R.
expected_figures <- c(
  "Figure_2_Total_Seed_Mass.png",
  "Figure_3_Plug_Mortality.png",
  "Figure_S2_Seed_Mass_Interaction.png",
  "Figure_S3_Seed_Mass_Producing_Plugs.png",
  "Figure_S4_Seed_Production_Success.png",
  "Figure_S5_Filled_Seed_Proportion.png",
  "Figure_S6_Seed_Mass_vs_Seed_Filling.png"
)
figure_manifest <- tibble(
  figure = expected_figures,
  absolute_path = file.path(figures_dir, expected_figures),
  exists = file.exists(file.path(figures_dir, expected_figures)),
  size_bytes = as.numeric(file.info(file.path(figures_dir, expected_figures))$size)
)
write_table(figure_manifest, "99_figure_manifest.csv")
if (!all(figure_manifest$exists & !is.na(figure_manifest$size_bytes) &
         figure_manifest$size_bytes > 0)) {
  stop("Some figures failed to save. See: ", file.path(tables_dir, "99_figure_manifest.csv"))
}
message("SUCCESS: All ", nrow(figure_manifest),
        " R-generated manuscript/supplemental figures saved to: ", figures_dir)

# ---- SAVE MODELS ----
saveRDS(mortality_model_interaction, file.path(models_dir, "mortality_model.rds"))
saveRDS(produced_seed_model_interaction, file.path(models_dir, "produced_seed_model.rds"))
saveRDS(quality_model_interaction, file.path(models_dir, "filled_seed_model.rds"))
saveRDS(weight_model_interaction, file.path(models_dir, "plot_weight_model.rds"))
saveRDS(positive_weight_model_interaction, file.path(models_dir, "positive_weight_model.rds"))

# ---- CONSOLIDATED EXCEL ----
results_excel <- list(
  Table_S1_Publication = table_s1_pub,
  Table_S1_Exact = table_s1_exact,
  Table_S2_Publication = table_s2_pub,
  Table_S2_Exact = table_s2_exact,
  Table_S3_Publication = table_s3_pub,
  Table_S3_Exact = table_s3_exact,
  Validation = validation,
  Data_Issues = data_issues,
  Design = design_check,
  Block_Completeness = block_check,
  Plot_Validation = plot_check,
  Initial_Overdispersion = initial_dispersion,
  GLMM_Fit_Status = secondary_model_status,
  Positive_Mass_Fit_Status = positive_weight_fit_status,
  Positive_Mass_Sensitivity = positive_weight_sensitivity_summary,
  Positive_Mass_Sens_Contrasts = positive_weight_sensitivity_contrasts,
  DHARMa_Alerts = residual_alerts,
  Mortality_DHARMa = mortality_diagnostics,
  Seed_Success_DHARMa = produced_seed_diagnostics,
  Seed_Fill_DHARMa = quality_diagnostics,
  Positive_Mass_DHARMa = positive_weight_diagnostics,
  Mortality_Treatment_LRT = as.data.frame(mortality_treatment_test),
  Mortality_Interaction_LRT = as.data.frame(mortality_interaction_test),
  Seed_Success_Treatment_LRT = as.data.frame(produced_seed_treatment_test),
  Seed_Success_Interaction_LRT = as.data.frame(produced_seed_interaction_test),
  Seed_Fill_Treatment_LRT = as.data.frame(quality_treatment_test),
  Seed_Fill_Interaction_LRT = as.data.frame(quality_interaction_test),
  Seed_Mass_Treatment_F = as.data.frame(weight_treatment_test),
  Seed_Mass_Interaction_F = as.data.frame(weight_interaction_test),
  Conditional_Mass_Interaction_LRT = as.data.frame(positive_weight_interaction_test),
  Treatment_Summary = plant_treatment_summary,
  Site_Treatment_Summary = site_treatment_summary,
  Plot_Data = plot_dat,
  Plot_Summary = plot_summary,
  Mortality_EMM_Site = as.data.frame(mortality_emm_site),
  Mortality_Pairs_Site = as.data.frame(mortality_pairs_site),
  Produced_Seed_EMM_Site = as.data.frame(produced_seed_emm_site),
  Produced_Seed_Pairs_Site = as.data.frame(produced_seed_pairs_site),
  Filled_EMM_Site = as.data.frame(quality_emm_site),
  Filled_Pairs_Site = as.data.frame(quality_pairs_site),
  Weight_EMM_Site = as.data.frame(weight_emm_site),
  Weight_Pairs_Site = as.data.frame(weight_pairs_site),
  Positive_Weight_EMM = as.data.frame(positive_weight_emm),
  Positive_Weight_Pairs = as.data.frame(positive_weight_pairs),
  Weight_Quality_Correlation = correlation_results,
  Estimated_Filled_Weight = estimated_filled_summary,
  Weight_Significance_Letters = weight_letters,
  Mortality_Significance_Letters = mortality_letters,
  Seed_Success_Letters = produced_seed_letters,
  Filled_Significance_Letters = quality_letters,
  Positive_Mass_Letters = positive_weight_letters
)
write_xlsx(results_excel, file.path(output_dir, "Companion_Project_Final_Analysis.xlsx"))

capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))

cat("\n\nANALYSIS COMPLETE\n")
cat("Plug records analyzed: ", nrow(dat), "\n")
cat("Plots analyzed: ", nrow(plot_dat), "\n")
cat("Surviving plugs: ", sum(dat$survived), "\n")
cat("Mortality: ", sum(dat$mortality), "\n")
cat("Plugs recorded as producing seed: ", sum(dat$produced_seed), "\n")
cat("Surviving plugs that did not produce seed: ", sum(dat$survived == 1 & dat$produced_seed == 0), "\n")
cat("Seed-producing plugs missing seed mass: ", sum(dat$produced_seed == 1 & is.na(dat$weight_g)), "\n")
# Snapshot the fitted random-effects variance components for interpretation.
capture.output(VarCorr(mortality_model_interaction),
               file = file.path(models_dir, "mortality_random_variances.txt"))
capture.output(VarCorr(produced_seed_model_interaction),
               file = file.path(models_dir, "produced_seed_random_variances.txt"))
capture.output(VarCorr(quality_model_interaction),
               file = file.path(models_dir, "filled_seed_random_variances.txt"))
capture.output(VarCorr(positive_weight_model_interaction),
               file = file.path(models_dir, "conditional_seed_mass_random_variances.txt"))
cat("\nRead output/tables/09_model_fit_status.csv and diagnostics_* files ",
    "before reporting p-values.\n")

message("FIGURES DIRECTORY: ", normalizePath(figures_dir, winslash = "/"))