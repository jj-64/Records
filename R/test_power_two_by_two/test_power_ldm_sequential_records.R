library("ggplot2")
library(openxlsx)
devtools::load_all(".")

# library(devtools)
# install_github("jj-64/Records")
# library(Records)

n_sim <- 1000
T_value <- seq(40, 100, by = 10)
alpha = 0.05
save = TRUE
save_path ="inst/extdata/test_power_two_by_two/"
# ______________________________________
# Generic Simulation Function ----------
# ______________________________________
simulate_model <- function(param_values,
                           param_name,
                           T,
                           n_sim,
                           generator,
                           series_args = list(),
                           test_fun,
                           test_args = list(),
                           n_arg = "T",
                           parallel = FALSE,
                           workers = NULL,
                           seed = NULL,
                           pkg_name = NULL,          # e.g. "myrecpkg" (installed)
                           pkg_path = NULL) {        # e.g. "." for pkgload::load_all() on workers

  run_one_sim <- function(i, param_val, t_val, test_fun_resolved) {
    args <- series_args
    args[[param_name]] <- param_val
    args[[n_arg]] <- t_val

    x <- do.call(generator, args)

    test_call <- c(
      list(X = rec_values(x), record_times = rec_times(x)),
      test_args
    )
    do.call(test_fun_resolved, test_call)$decision
  }

  if (isTRUE(parallel)) {
    if (!requireNamespace("future", quietly = TRUE) ||
        !requireNamespace("future.apply", quietly = TRUE)) {
      stop("Please install 'future' and 'future.apply' to use parallel = TRUE.")
    }

    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)

    if (!is.null(workers)) {
      future::plan(future::multisession, workers = workers)
    } else if (inherits(old_plan, "sequential")) {
      future::plan(future::multisession)
    }

    # Bootstrap workers so stage1/stage2 helpers exist inside the package/dev env
    if (!is.null(pkg_path)) {
      if (!requireNamespace("pkgload", quietly = TRUE)) {
        stop("Please install 'pkgload' to use pkg_path with parallel = TRUE.")
      }
      future.apply::future_lapply(
        seq_len(future::nbrOfWorkers()),
        function(w) {
          suppressMessages(pkgload::load_all(pkg_path, quiet = TRUE))
          NULL
        },
        future.seed = FALSE
      )
    } else if (!is.null(pkg_name)) {
      future.apply::future_lapply(
        seq_len(future::nbrOfWorkers()),
        function(w) {
          suppressPackageStartupMessages(library(pkg_name, character.only = TRUE))
          NULL
        },
        future.seed = FALSE
      )
    }
  }

  results <- as.data.frame(matrix(0, nrow = length(param_values), ncol = length(T) + 2))
  results[, 1] <- param_values
  colnames(results) <- c(param_name, paste0("T_", T), "average")

  # Resolve once in the caller frame (works for functions, names, or strings)
  test_fun_resolved <- if (is.character(test_fun)) get(test_fun, mode = "function") else test_fun

  for (k in seq_along(T)) {
    t_val <- T[k]
    for (j in seq_along(param_values)) {
      param_val <- param_values[j]
      cell_seed <- if (!is.null(seed)) seed + (k - 1L) * length(param_values) + j else TRUE

      if (isTRUE(parallel)) {
        dec <- future.apply::future_vapply(
          X = seq_len(n_sim),
          FUN = run_one_sim,
          FUN.VALUE = character(1),
          param_val = param_val,
          t_val = t_val,
          test_fun_resolved = test_fun_resolved,
          future.seed = cell_seed
        )
      } else {
        if (!is.null(seed)) set.seed(cell_seed)
        dec <- vapply(
          X = seq_len(n_sim),
          FUN = run_one_sim,
          FUN.VALUE = character(1),
          param_val = param_val,
          t_val = t_val,
          test_fun_resolved = test_fun_resolved
        )
      }

      valid <- stats::na.omit(dec)
      results[j, k + 1] <- mean(valid == "no") * 100
    }
  }

  if (length(T) > 1) {
    results[, "average"] <- rowMeans(results[, 2:(length(T) + 1), drop = FALSE])
  } else {
    results[, "average"] <- results[, 2]
  }

  results <- dplyr::mutate(
    results,
    se_average = sqrt(average * (100 - average) / n_sim),
    average_LCL = pmax(0, average - 1.96 * se_average),
    average_UCL = pmin(100, average + 1.96 * se_average)
  )

  return(results)
}
# simulate_model <- function(param_values,          # vector of parameter values
#                            param_name,            # string: parameter name ("gamma", "theta", "scale", ...)
#                            T,                     # integer vector: sample sizes / series lengths
#                            n_sim,                 # integer: number of simulations per (T, param) cell
#                            generator,             # function generating the series
#                            series_args = list(),  # extra args for generator
#                            test_fun,              # test function
#                            test_args = list(),    # extra args for test_fun
#                            n_arg = "T",           # "T" or "n"
#                            parallel = FALSE,      # FALSE = sequential, TRUE = parallel sessions
#                            workers = NULL,        # optional number of workers (NULL = use current plan)
#                            seed = NULL) {         # optional seed for reproducibility
#
#   # Outside run_one_sim(), inside simulate_model() when parallel = TRUE:
#   pkg_ns <- asNamespace("Records") # replace with your package name
#
#   # Capture local copies from the parent session (load_all)
#   stage1_fun <- test_ldm_sequential_linearity_stage1
#   stage2_fun <- test_ldm_sequential_drift_detection_stage2
#   rec_vals_fun <- rec_values
#   rec_times_fun <- rec_times
#
#   # Helper for a single Monte Carlo replicate
#   run_one_sim <- function(i, param_val, t_val,
#                           #stage1_fun, stage2_fun,
#                           rec_vals_fun, rec_times_fun,
#                           test_fun_resolved, test_fun_resolved2
#                           ) {
#     # If stage2 calls stage1 by unqualified name from the global/caller frame:
#     if (!exists("test_ldm_sequential_linearity_stage1", mode = "function", inherits = FALSE)) {
#       assign("test_ldm_sequential_linearity_stage1", stage1_fun, envir = environment(test_fun_resolved))
#     }
#
#     if (!exists("test_ldm_sequential_drift_detection_stage2", mode = "function", inherits = FALSE)) {
#       assign("test_ldm_sequential_drift_detection_stage2", stage2_fun, envir = environment(test_fun_resolved2))
#     }
#
#     args <- series_args
#     args[[param_name]] <- param_val
#     args[[n_arg]] <- t_val
#
#     x <- do.call(generator, args)
#
#     test_call <- c(
#       list(X = rec_vals_fun(x), record_times = rec_times_fun(x)),
#       test_args
#     )
#     do.call(test_fun, test_call)$decision
#   }
#
#   # Configure backend if parallel is requested
#   if (isTRUE(parallel)) {
#     if (!requireNamespace("future", quietly = TRUE) ||
#         !requireNamespace("future.apply", quietly = TRUE)) {
#       stop("Please install 'future' and 'future.apply' to use parallel = TRUE.")
#     }
#
#     old_plan <- future::plan()
#     on.exit(future::plan(old_plan), add = TRUE)
#
#     if (!is.null(workers)) {
#       future::plan(future::multisession, workers = workers)
#     } else if (inherits(old_plan, "sequential")) {
#       future::plan(future::multisession)
#     }
#   }
#
#   results <- as.data.frame(matrix(0, nrow = length(param_values), ncol = length(T) + 2))
#   results[, 1] <- param_values
#   colnames(results) <- c(param_name, paste0("T_", T), "average")
#
#   for (k in seq_along(T)) {
#     t_val <- T[k]
#
#     for (j in seq_along(param_values)) {
#       param_val <- param_values[j]
#
#       # Offset seed deterministically per (k, j) cell so parallel & sequential stay distinct
#       cell_seed <- if (!is.null(seed)) seed + (k - 1L) * length(param_values) + j else TRUE
#
#       if (isTRUE(parallel)) {
#         dec <- future.apply::future_vapply(
#           X = seq_len(n_sim),
#           FUN = run_one_sim,
#           FUN.VALUE = character(1),
#           param_val = param_val,
#           t_val = t_val,
#           future.seed = cell_seed
#         )
#       } else {
#         if (!is.null(seed)) set.seed(cell_seed)
#         dec <- vapply(
#           X = seq_len(n_sim),
#           FUN = run_one_sim,
#           FUN.VALUE = character(1),
#           param_val = param_val,
#           t_val = t_val
#         )
#       }
#
#       valid <- stats::na.omit(dec)
#       results[j, k + 1] <- mean(valid == "no") * 100
#     }
#   }
#
#   if (length(T) > 1) {
#     results[, "average"] <- rowMeans(results[, 2:(length(T) + 1), drop = FALSE])
#   } else {
#     results[, "average"] <- results[, 2]
#   }
#
#   results <- dplyr::mutate(
#     results,
#     se_average = sqrt(average * (100 - average) / n_sim),
#     average_LCL = pmax(0, average - 1.96 * se_average),
#     average_UCL = pmin(100, average + 1.96 * se_average)
#   )
#
#   return(results)
# }
# ______________________________________
# Plotting Function ------------
# ______________________________________

plot_results <- function(
    df,
    param_name,
    title = NULL,
    ylab_name = "Power of test (%)",
    xlab_name = NULL,
    ymin = 0,
    ymax = 100
) {

  if (is.null(xlab_name))
    xlab_name <- param_name

  ## _____________________________________________________
  ## Detect sample-size columns
  ## _____________________________________________________

  T_cols <- grep(
    "^T_[0-9]+$",
    names(df),
    value = TRUE
  )

  ## _____________________________________________________
  ## Long format
  ## _____________________________________________________

  df_long <- reshape2::melt(
    df,
    id.vars = c(param_name, "average"),
    measure.vars = T_cols,
    variable.name = "T",
    value.name = "Power"
  )

  df_long$T <- factor(
    gsub("^T_", "", df_long$T),
    levels = sort(
      unique(
        as.numeric(
          gsub("^T_", "", df_long$T)
        )
      )
    )
  )

  ## _____________________________________________________
  ## Labels at right endpoint
  ## _____________________________________________________

  label_df <- df_long |>
    dplyr::group_by(T) |>
    dplyr::slice(round(seq(
      0.2 * dplyr::n(),
      0.5 * dplyr::n(),
      length.out = 1
    ))) |>
    dplyr::ungroup()

  ## _____________________________________________________
  ## Linetypes
  ## _____________________________________________________

  linetypes <- c(
    "solid",
    "longdash",
    "dashed",
    "dotdash",
    "twodash",
    "dotted"
  )

  linetypes <- rep(
    linetypes,
    length.out = length(levels(df_long$T))
  )

  names(linetypes) <- levels(df_long$T)

  ## _____________________________________________________
  ## Base plot
  ## _____________________________________________________

  p <- ggplot2::ggplot(
    df_long,
    ggplot2::aes(
      x = .data[[param_name]],
      y = Power,
      group = T,
      linetype = T
    )
  )

  ## _____________________________________________________
  ## Average confidence band
  ## _____________________________________________________

  if (all(c(
    "average_LCL",
    "average_UCL"
  ) %in% names(df))) {

    p <- p +
      ggplot2::geom_ribbon(
        data = df,
        ggplot2::aes(
          x = .data[[param_name]],
          ymin = average_LCL,
          ymax = average_UCL
        ),
        inherit.aes = FALSE,
        fill = "grey80",
        alpha = 0.4
      )
  }

  ## _____________________________________________________
  ## Curves
  ## _____________________________________________________

  p <- p +

    ggplot2::geom_line(
      colour = "grey35",
      linewidth = 0.8
    ) +

    ## Average curve
    ggplot2::geom_line(
      ggplot2::aes(y = average),
      colour = "black",
      linewidth = 1.6
    ) +

    ## Direct labels
    ggrepel::geom_text_repel(
      data = label_df,
      ggplot2::aes(
        label = T
      ),
      direction = "y",
      hjust = 0,
      nudge_x =
        0.03 *
        diff(
          range(df_long[[param_name]])
        ),
      size = 3,
      segment.color = "grey60",
      segment.size = 0.25,
      box.padding = 0.15,
      point.padding = 0,
      min.segment.length = 0,
      show.legend = FALSE
    ) +

    ggplot2::scale_linetype_manual(
      values = linetypes
    ) +

    ggplot2::scale_x_continuous(
      n.breaks = 8,
      expand = ggplot2::expansion(
        mult = c(0.02, 0.15)
      )
    ) +

    ggplot2::scale_y_continuous(
      limits = c(ymin, ymax),
      breaks = seq(
        ymin,
        ymax,
        by = 10
      )
    ) +

    ggplot2::labs(
      title = title,
      x = xlab_name,
      y = ylab_name
    ) +

    ggplot2::theme_classic(
      base_size = 13
    ) +

    ggplot2::theme(

      legend.position = "none",

      plot.title =
        ggplot2::element_text(
          hjust = 0.5,
          face = "bold",
          size = 14
        ),

      axis.title =
        ggplot2::element_text(
          face = "bold",
          size = 13
        ),

      axis.text =
        ggplot2::element_text(
          colour = "black",
          size = 11
        ),

      panel.border =
        ggplot2::element_rect(
          colour = "black",
          fill = NA,
          linewidth = 0.5
        )
    )

  return(p)
}

save_plot <- function(path, filename, plot){
  ggsave(path = path, filename = filename, plot=plot, width = 7, height = 5, dpi = 600)
}

# ______________________________________
# Excel Writer ---------------
# ______________________________________
# save_results <- function(df, file, sheet) {
#   openxlsx::write.xlsx(df, file, sheetName=sheet, append=TRUE, row.names=FALSE)
# }

save_results <- function(
    df,
    file,
    sheet,
    overwrite_sheet = TRUE
) {

  if (file.exists(file)) {

    wb <- openxlsx::loadWorkbook(file)

  } else {

    wb <- openxlsx::createWorkbook()

  }

  ## Remove sheet if already exists

  if (overwrite_sheet &&
      sheet %in% names(wb)) {

    openxlsx::removeWorksheet(
      wb,
      sheet
    )

  }

  openxlsx::addWorksheet(
    wb,
    sheet
  )

  openxlsx::writeData(
    wb,
    sheet,
    df,
    withFilter = TRUE
  )

  ## Header style

  header_style <- openxlsx::createStyle(
    textDecoration = "bold",
    fgFill = "#D9EAD3",
    halign = "center",
    border = "Bottom"
  )

  openxlsx::addStyle(
    wb,
    sheet,
    style = header_style,
    rows = 1,
    cols = 1:ncol(df),
    gridExpand = TRUE
  )

  openxlsx::freezePane(
    wb,
    sheet,
    firstRow = TRUE
  )

  openxlsx::setColWidths(
    wb,
    sheet,
    cols = 1:ncol(df),
    widths = "auto"
  )

  openxlsx::saveWorkbook(
    wb,
    file,
    overwrite = TRUE
  )

}

save_results_with_plot <- function(
    df,
    file = "results.xlsx",
    sheet,
    p,
    figure_width = 7,
    figure_height = 5,
    dpi = 600
) {

  ## ---------------------------
  ## Workbook
  ## ---------------------------

  if (file.exists(file)) {

    wb <- openxlsx::loadWorkbook(file)

  } else {

    wb <- openxlsx::createWorkbook()

  }

  ## Remove sheet if exists

  if (sheet %in% names(wb)) {

    openxlsx::removeWorksheet(
      wb,
      sheet
    )

  }

  openxlsx::addWorksheet(
    wb,
    sheet
  )

  ## ---------------------------
  ## Metadata
  ## ---------------------------

  title_style <- openxlsx::createStyle(
    textDecoration = "bold",
    fontSize = 14
  )

  openxlsx::writeData(
    wb,
    sheet,
    paste(
      "Generated:",
      Sys.time()
    ),
    startRow = 1,
    startCol = 1
  )

  ## ---------------------------
  ## Data table
  ## ---------------------------

  openxlsx::writeData(
    wb,
    sheet,
    df,
    startRow = 3,
    startCol = 1,
    withFilter = TRUE
  )

  header_style <- openxlsx::createStyle(
    textDecoration = "bold",
    fgFill = "#D9EAD3",
    border = "Bottom"
  )

  openxlsx::addStyle(
    wb,
    sheet,
    style = header_style,
    rows = 3,
    cols = 1:ncol(df),
    gridExpand = TRUE
  )

  openxlsx::freezePane(
    wb,
    sheet,
    firstActiveRow = 4
  )

  openxlsx::setColWidths(
    wb,
    sheet,
    cols = 1:ncol(df),
    widths = "auto"
  )

  ## ---------------------------
  ## Save plot
  ## ---------------------------

  img_file <- tempfile(
    fileext = ".png"
  )

  ggplot2::ggsave(
    filename = img_file,
    plot = p,
    width = figure_width,
    height = figure_height,
    dpi = dpi,
    bg = "white"
  )

  ## Position plot below data

  plot_row <-
    nrow(df) + 8

  openxlsx::insertImage(
    wb,
    sheet,
    file = img_file,
    startRow = plot_row,
    startCol = 1,
    width = figure_width,
    height = figure_height,
    units = "in"
  )

  ## ---------------------------
  ## Save workbook
  ## ---------------------------

  openxlsx::saveWorkbook(
    wb,
    file,
    overwrite = TRUE
  )

}


# ______________________________________
# Run: H0: ldm vs H1: Yang ------------
# ______________________________________
gamma <- c(1.05,seq(1.05, 1.3, by=0.05))
m_L_y <- simulate_model(
  param_values = gamma,
  T = T_value,
  n_sim = n_sim,
  generator = ynm_series,
  param_name = "gamma",
  n_arg = "T",
  test_fun = test_ldm_sequential,
  series_args = list(dist = "norm", mean = 0, sd = 1),
  test_args = list(obs_type = "records"),
  parallel = TRUE,
  workers = 4,
  pkg_path = "."
)
p = plot_results(m_L_y, "gamma", "ldm vs ynm - Weibull", xlab_name="Gamma (γ)", ymax=100)
p
if(save == TRUE) {
  #save_results(m_c_y, paste0(save_path,"/test_iid_serial_independence.xlsx"), "ynm_gumbel_0_1")
  save_results_with_plot( m_L_y, file = paste0(save_path,"/test_ldm_sequential_plot_records.xlsx"),
                          sheet = "ynm_norm_0_1",
                          p = p,
                          figure_width = 7,
                          figure_height = 5,
                          dpi = 600
  )
}

m_L_y <- simulate_model(
  param_values = gamma,
  T = T_value,
  n_sim = n_sim,
  generator = ynm_series,
  param_name = "gamma",
  n_arg = "T",
  test_fun = test_ldm_sequential,
  series_args = list(dist = "frechet", shape = 3, scale = 1),
  test_args = list(obs_type = "records"),
  parallel = TRUE,
  workers = 4,
  pkg_path = "."
)
p = plot_results(m_L_y, "gamma", "ldm vs ynm - Frechet", xlab_name="Gamma (γ)", ymax=100)
p
if(save == TRUE) {
  #save_results(m_c_y, paste0(save_path,"/test_iid_serial_independence.xlsx"), "ynm_gumbel_0_1")
  save_results_with_plot( m_L_y, file = paste0(save_path,"/test_ldm_sequential_plot_records.xlsx"),
                          sheet = "ynm_frechet_3_1",
                          p = p,
                          figure_width = 7,
                          figure_height = 5,
                          dpi = 600
  )
}
# ______________________________________
# Run H0: ldm vs H1: Classical ---------
# ______________________________________
b <- sqrt(seq(1, 2,1))
m_L_c <- simulate_model(
  param_values = b,
  T = T_value,
  n_sim = n_sim,
  generator = rnorm, #VGAM::rgumbel,
  param_name = "sd",   # param goes into scale=
  n_arg = "n",           # rgumbel expects n=
  test_fun =  test_ldm_sequential,
  series_args = list(mean=0),
  test_args = list( obs_type = "records"),
  parallel = TRUE,
  workers = 4,
  pkg_path = "."
)
p = plot_results(m_L_c, "sd", title="ldm vs Classical", xlab_name="scale parameter for normal")
p
if(save == TRUE) {
  #save_results(m_c_y, paste0(save_path,"/test_iid_serial_independence.xlsx"), "ynm_gumbel_0_1")
  save_results_with_plot( m_L_c, file = paste0(save_path,"/test_ldm_sequential_plot_records.xlsx"),
                          sheet = "iid_norm_0",
                          p = p,
                          figure_width = 7,
                          figure_height = 5,
                          dpi = 600
  )
}
# ______________________________________
# H0: ldm vs H1: dtrw ------------
# ______________________________________
scale_vals <- seq(1, 2, 1)
m_L_R <- simulate_model(
  param_values = scale_vals,
  T = T_value,
  n_sim = n_sim,
  generator = dtrw_series,
  param_name =  "scale",      # sd for dtrw and scale for Cauchy
  n_arg = "T",
  test_fun =  test_ldm_sequential,
  series_args = list(dist="cauchy",location=0),
  test_args = list( obs_type = "records"),
  parallel = TRUE,
  workers = 4,
  pkg_path = "."
)

p = plot_results(m_L_R, "scale", title= "ldm vs dtrw - Cauchy", xlab_name="Scale (σ²)")
p
if(save == TRUE) {
  #save_results(m_c_y, paste0(save_path,"/test_iid_serial_independence.xlsx"), "ynm_gumbel_0_1")
  save_results_with_plot( m_L_R, file = paste0(save_path,"/test_ldm_sequential_plot_records.xlsx"),
                          sheet = "dtrw_cauchy_0",
                          p = p,
                          figure_width = 7,
                          figure_height = 5,
                          dpi = 600
  )
}
# ______________________________________
# H0: ldm vs H1: ldm (should be Low) -------------
# ______________________________________
theta_vals <- seq(0.2,0.5,0.1)
m_L_L <- simulate_model(
  param_values = theta_vals,
  T = T_value,
  n_sim = n_sim,
  generator =ldm_series,
  param_name = "theta",      # sd for dtrw and scale for Cauchy
  n_arg = "T",
  test_fun = test_ldm_sequential,
  series_args = list(dist = "gumbel", loc=0, scale=1), #list(dist= "norm", mean = 0, sd = 1),
  test_args = list(obs_type = "records"),
  parallel = TRUE,
  workers = 4,
  pkg_path = "."
)

p = plot_results(m_L_L, "theta", "ldm vs ldm", xlab_name=" Theta (Θ) ", ymax= 100)
p
if(save == TRUE) {
  #save_results(m_c_y, paste0(save_path,"/test_iid_serial_independence.xlsx"), "ynm_gumbel_0_1")
  save_results_with_plot( m_L_L, file = paste0(save_path,"/test_ldm_sequential_plot_records.xlsx"),
                          sheet = "detection",
                          p = p,
                          figure_width = 7,
                          figure_height = 5,
                          dpi = 600
  )
}

benchmark_ldm_type1 <- function(
    n_sim = 500,
    T_values = c(50, 100, 200),
    drift = 0.2,
    sd = 1.0,
    alpha = 0.05,
    seed = 42
) {
  set.seed(seed)

  # Helper: LDM generator X_t = drift * t + eps_t
  gen_ldm <- function(T_len, drift, sd) {
    drift * seq_len(T_len) + stats::rnorm(T_len, mean = 0, sd = sd)
  }

  rows <- list()
  idx <- 1L

  for (T_len in T_values) {
    for (ot in c("all", "records")) {
      decisions <- character(n_sim)
      stage1_fail <- logical(n_sim)
      stage2_fail <- logical(n_sim)
      n_used <- integer(n_sim)

      for (i in seq_len(n_sim)) {
        X <- gen_ldm(T_len, drift = drift, sd = sd)

        if (ot == "all") {
          rt <- seq_along(X)
          x_in <- X
        } else {
          rt <- rec_times(X)
          x_in <- rec_values(X)
        }

        n_used[i] <- length(x_in)

        res <- test_ldm_sequential(
          X = x_in,
          record_times = rt,
          alpha = alpha,
          obs_type = ot
        )

        decisions[i] <- as.character(res$decision)
        stage1_fail[i] <- !is.null(res$stage1_decision) && res$stage1_decision != "Sameslope"
        stage2_fail[i] <- !stage1_fail[i] && decisions[i] != "ldm"
      }

      rows[[idx]] <- data.frame(
        T_value = T_len,
        obs_type = ot,
        mean_n = round(mean(n_used), 1),
        type1_error = round(mean(decisions != "ldm"), 4),
        stage1_rej_rate = round(mean(stage1_fail), 4),
        stage2_rej_rate = round(mean(stage2_fail), 4),
        ldm_detect_rate = round(mean(decisions == "ldm"), 4),
        stringsAsFactors = FALSE
      )
      idx <- idx + 1L
    }
  }

  do.call(rbind, rows)
}

# Run benchmark
bm <- benchmark_ldm_type1(
  n_sim = 500,
  T_values = c(50, 100, 200),
  drift = 0.2,
  sd = 1.0,
  alpha = 0.05,
  seed = 123
)

print(bm)
