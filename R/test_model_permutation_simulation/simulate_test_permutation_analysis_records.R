library("ggplot2")
library(openxlsx)
devtools::load_all(".")

# library(devtools)
# install_github("jj-64/Records")
# library(Records)

n_sim <- 1000
T_value <- 100
alpha = 0.05
obs_type = "records"
save = TRUE
save_path ="inst/extdata/test_permutation_simulation/records/"

# ______________________________________
# Excel Writer ---------------
# ______________________________________
export_simulation_results <- function(
    results,
    file = paste0(
      "Simulation_Analysis_",
      format(Sys.time(), "%Y%m%d_%H%M%S"),
      ".xlsx"
    )
) {

  library(openxlsx)

  wb <- createWorkbook()

  # Styles
  title_style <- createStyle(
    fontSize = 16,
    textDecoration = "bold",
    fgFill = "#4F81BD",
    fontColour = "white",
    halign = "center"
  )

  header_style <- createStyle(
    textDecoration = "bold",
    fgFill = "#D9EAD3",
    border = "Bottom",
    halign = "center"
  )

  percent_style <- createStyle(
    numFmt = "0.00%"
  )

  date_style <- createStyle(
    textDecoration = "italic",
    fontColour = "#666666"
  )

  ####################################################################
  # Summary Sheet
  ####################################################################

  addWorksheet(wb, "Summary")

  summary_df <- data.frame(
    Metric = c(
      "True Model",
      "Overall Accuracy",
      "Mean Stability",
      "Median Stability",
      "Mean Entropy",
      "Number of Simulations",
      "Series length",
      "Observation Type"
    ),
    Value = c(
      results$truth,
      results$overall_accuracy,
      results$stability_summary$mean_stability,
      results$stability_summary$median_stability,
      results$stability_summary$mean_entropy,
      n_sim,
      T_value,
      obs_type

    )
  )

  writeData(wb, "Summary",
            paste("Simulation Analysis Report"),
            startRow = 1,
            startCol = 1)

  mergeCells(wb, "Summary",
             rows = 1,
             cols = 1:2)

  addStyle(
    wb,
    "Summary",
    title_style,
    rows = 1,
    cols = 1,
    gridExpand = TRUE
  )

  writeData(
    wb,
    "Summary",
    paste(
      "Generated:",
      format(Sys.time(),
             "%Y-%m-%d %H:%M:%S")
    ),
    startRow = 3,
    startCol = 1
  )

  addStyle(
    wb,
    "Summary",
    date_style,
    rows = 3,
    cols = 1
  )

  writeData(
    wb,
    "Summary",
    summary_df,
    startRow = 5
  )

  addStyle(
    wb,
    "Summary",
    header_style,
    rows = 5,
    cols = 1:2,
    gridExpand = TRUE
  )

  addStyle(
    wb,
    "Summary",
    percent_style,
    rows = 7:8,
    cols = 2,
    gridExpand = TRUE
  )

  ####################################################################
  # Model Frequency
  ####################################################################

  addWorksheet(wb, "Model Frequency")

  mf <- results$model_frequency

  writeData(
    wb,
    "Model Frequency",
    mf,
    withFilter = TRUE
  )

  addStyle(
    wb,
    "Model Frequency",
    header_style,
    rows = 1,
    cols = 1:ncol(mf),
    gridExpand = TRUE
  )

  addStyle(
    wb,
    "Model Frequency",
    percent_style,
    rows = 2:(nrow(mf)+1),
    cols = 3
  )

  ####################################################################
  # Stability Summary
  ####################################################################

  addWorksheet(wb, "Stability Summary")

  writeData(
    wb,
    "Stability Summary",
    results$stability_summary,
    withFilter = TRUE
  )

  addStyle(
    wb,
    "Stability Summary",
    header_style,
    rows = 1,
    cols = 1:ncol(results$stability_summary),
    gridExpand = TRUE
  )

  ####################################################################
  # Confusion Matrix
  ####################################################################

  addWorksheet(wb, "Confusion Matrix")

  cm <- as.data.frame.matrix(
    results$confusion_matrix
  )

  cm <- cbind(
    Truth = rownames(cm),
    cm
  )

  writeData(
    wb,
    "Confusion Matrix",
    cm
  )

  addStyle(
    wb,
    "Confusion Matrix",
    header_style,
    rows = 1,
    cols = 1:ncol(cm),
    gridExpand = TRUE
  )

  ####################################################################
  # Permutation Stability
  ####################################################################

  addWorksheet(wb, "Permutation Stability")

  writeData(
    wb,
    "Permutation Stability",
    results$permutation_stability,
    withFilter = TRUE
  )

  addStyle(
    wb,
    "Permutation Stability",
    header_style,
    rows = 1,
    cols = 1:ncol(results$permutation_stability),
    gridExpand = TRUE
  )

  ####################################################################
  # Simulation Summary
  ####################################################################

  addWorksheet(wb, "Simulation Summary")

  writeData(
    wb,
    "Simulation Summary",
    results$simulation_summary,
    withFilter = TRUE
  )

  addStyle(
    wb,
    "Simulation Summary",
    header_style,
    rows = 1,
    cols = 1:ncol(results$simulation_summary),
    gridExpand = TRUE
  )

  ####################################################################
  # Permutation Results
  ####################################################################

  addWorksheet(wb, "Permutation Results")

  writeData(
    wb,
    "Permutation Results",
    results$permutation_results,
    withFilter = TRUE
  )

  addStyle(
    wb,
    "Permutation Results",
    header_style,
    rows = 1,
    cols = 1:ncol(results$permutation_results),
    gridExpand = TRUE
  )

  ####################################################################
  # Formatting
  ####################################################################

  for (s in names(wb)) {

    freezePane(
      wb,
      s,
      firstRow = TRUE
    )

    setColWidths(
      wb,
      s,
      cols = 1:100,
      widths = "auto"
    )
  }

  saveWorkbook(
    wb,
    file,
    overwrite = TRUE
  )

  message("Results exported to: ", normalizePath(file))
}
# ______________________________________
# Run H0: DTRW -------------------------
# ______________________________________
m_dtrw <- simulation_test_permutation_analysis(n_sim = n_sim,
                                            T_value = T_value,
                                            alpha = alpha,
                                            generator = dtrw_series,
                                            series_args = list(dist="cauchy",location=0, scale=1),
                                            H0 = "dtrw",
                                            obs_type = obs_type,
                                            parallel = TRUE,
                                            n_cores = 6,
                                            seed = 123,
                                            verbose = TRUE)


if(save == TRUE) {
  export_simulation_results(
    m_dtrw,
    file = paste0(save_path,
      "test_permutation_dtrw_t",T_value, sprintf("_%s.xlsx",
      n_sim
    )
    )
  )
}

# ______________________________________
# Run H0: LDM -------------------------
# ______________________________________
m_ldm <- simulation_test_permutation_analysis(n_sim = n_sim,
                                            T_value = T_value,
                                            alpha = alpha,
                                            generator = ldm_series,
                                            series_args = list(dist="gumbel",location=0, scale=1, theta = 0.2),
                                            H0 = "ldm",
                                            obs_type = obs_type,
                                            parallel = TRUE,
                                            n_cores = 6,
                                            seed = 123,
                                            verbose = TRUE)


if(save == TRUE) {
  export_simulation_results(
    m_ldm,
    file = paste0(save_path,
                  "test_permutation_ldm_t",T_value, sprintf("_%s.xlsx",
                                                             n_sim
                  )
    )
  )
}

# ______________________________________
# Run H0: YNM -------------------------
# ______________________________________
m_ynm <- simulation_test_permutation_analysis(n_sim = n_sim,
                                              T_value = T_value,
                                              alpha = alpha,
                                              generator = ynm_series,
                                              series_args = list(dist="frechet",shape=5, scale=5, gamma = 1.2),
                                              H0 = "ynm",
                                              obs_type = obs_type,
                                              parallel = TRUE,
                                              n_cores = 6,
                                              seed = 123,
                                              verbose = TRUE)


if(save == TRUE) {
  export_simulation_results(
    m_ynm,
    file = paste0(save_path,
                  "test_permutation_ynm_t",T_value, sprintf("_%s.xlsx",
                                                            n_sim
                  )
    )
  )
}

# ______________________________________
# Run H0: Classical -------------------------
# ______________________________________
m_iid <- simulation_test_permutation_analysis(n_sim = n_sim,
                                              n_arg = "n",
                                               T_value = 150,
                                               alpha = alpha,
                                               generator = rnorm,
                                               series_args = list(mean = 0, sd = 1),
                                               H0 = "iid",
                                               obs_type = obs_type,
                                              parallel = TRUE,
                                              n_cores = 6,
                                              seed = 123,
                                              verbose = TRUE)


if(save == TRUE) {
  export_simulation_results(
    m_iid,
    file = paste0(save_path,
                  "test_permutation_iid_t",T_value, sprintf("_%s.xlsx",
                                                             n_sim
                  )
    )
  )
}
