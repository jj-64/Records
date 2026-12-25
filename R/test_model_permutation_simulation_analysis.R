#########------------------Monte Carlo Simulation ---------------######################
#' Monte Carlo Simulation of Record Model Identification via Test Permutations
#'
#' Runs multiple simulations of time series generated under a specified null model (e.g. DTRW, LDM, iid, YNM),
#' applies all 24 possible permutations of four record-based tests (DTRW, LDM, Classical, YNM),
#' and records which test (if any) is accepted by each permutation.
#'
#' @param n_sim Number of simulated series (default = 1000)
#' @param T_value Length of each time series (default = 50)
#' @param generator String. The name of series generator
#' @param series_args List. Arguments of the generator of the series, the
#' argument "T" is not included
#' @param n_arg Character. default is "T" as some generator functions take "n"
#' @param H0 Character. The true generating process: "dtrw", "ldm",
#' "iid", or "ynm"
#' @param alpha Numeric. Significance level for all tests (default = 0.05)
#' @param lag Integer. Lag parameter for Box-Jenkins test (default = 10)
#' @param warmup Integer. Warm-up parameter for YNM test (default = 2)
#' @param K Integer. minimum number of observation in bin for ynm test (default is NULL)
#' @param print logical default is FALSE, summary is not printed
#' @param obs_type String. "all" if data provided is the whole series \eqn{X_t} or
#' "records" if the underlying series is \eqn{R_n}. In this case, the parameter
#' record_times must be provided.
#' Forced in case "obs_type" = "records"
#' @param approximate Logical, if \code{TRUE} use the asymptotic normal approximation
#'   (default = \code{FALSE} for the exact quantile test).
#' @param one.sided Logical, if \code{TRUE} perform a one-sided test for DTRW \eqn{N_T}-test
#'   (default = \code{FALSE} for two-sided).
#' @param method Character, p-value combination method: one of
#'   \code{"Bonf"}, \code{"Holm"}, \code{"Sidak"}, or \code{"Chisq"} (default = "Bonf").
#' @param record_times Numeric vector of the occurence times of records. (Default is NA).
#' @param gamma Numeric. Optional. Force if estimated_gamma = FALSE.
#' @param min_rsq Numeric. The minimum R-square accepted for a good linear fit (Default = 0.8)
#' @param iid_test_type Character string specifying the portmanteau statistic.
#' @param verbose logical default is FALSE, summary is not printed
#' @param parallel logical default is FALSE, if to perform parallel sessions
#' @param n_cores numerical default is NULL, number of cores to be used in case parallel=TRUE
#' @param seed numerical, default is NULL, number of seed to be used in case parallel = TRUE
#' @param keep_permutations Logical, default is TRUE. whether to keep all permutations.
#'
#'
#' @return A list containing:
#' \describe{
#'   \item{results_all}{Data frame of all simulation × permutation outcomes}
#'   \item{summary_total}{Frequency of accepted decisions across all runs}
#'   \item{perm_dec_table}{Contingency Table of waht each permutation returns}
#'   \item{accuracy_by_perm}{How often each permutation recovered the true H0}
#' }
#' @examples
#' \dontrun{
#' simulation_test_permutation_analysis(n_sim = 1000, T_value = 50, generator = dtrw_series,
#' series_args = list(dist="cauchy",location=0, scale=1),
#' H0 = "dtrw",
#' obs_type = "all")
#' }
#' ===== Overall Accuracy =====
#' #' #' # [1] 0.957
#' #' #' #
#' # ===== Model Frequencies =====
#' #   majority_decision count proportion
#' # 1              dtrw   957      0.957
#' # 2               ldm     1      0.001
#' # 3                no    33      0.033
#' # 4               ynm     9      0.009
#' #
#' # ===== Stability Summary =====
#' #   mean_stability median_stability mean_entropy
#' # 1      0.9044998                1    0.1334375
#' @export
simulation_test_permutation_analysis <- function(
    n_sim = 1000,
    T_value = 50,
    generator,
    series_args = list(),
    n_arg = "T",
    H0 = c("dtrw", "ldm", "iid", "ynm"),
    alpha = 0.05,
    lag = 10,
    warmup = 2,
    obs_type = c("all", "records"),
    approximate = FALSE,
    one.sided = FALSE,
    K = NULL,
    gamma = NULL,
    min_rsq = 0.8,
    iid_test_type = "Ljung-Box",
    method = "Holm",
    verbose = TRUE,
    parallel = FALSE,
    n_cores = NULL,
    seed = NULL,
    keep_permutations = TRUE
) {

  # ============================================================
  # 1. Input validation
  # ============================================================

  H0 <- match.arg(H0)
  obs_type <- match.arg(obs_type)

  if (!is.numeric(n_sim) ||
      length(n_sim) != 1L ||
      !is.finite(n_sim) ||
      n_sim < 1 ||
      n_sim != floor(n_sim)) {
    stop("n_sim must be a positive integer.")
  }

  n_sim <- as.integer(n_sim)

  if (!is.function(generator)) {
    stop("generator must be a function.")
  }

  if (!is.list(series_args)) {
    stop("series_args must be a list.")
  }

  args <- series_args
  args[[n_arg]] <- T_value

  # ============================================================
  # 2. Capture functions and configuration
  # ============================================================

  test_fun <- test_model_permutations
  rec_fun <- rec_times

  config <- list(
    H0 = H0,
    obs_type = obs_type,
    alpha = alpha,
    lag = lag,
    warmup = warmup,
    approximate = approximate,
    one.sided = one.sided,
    K = K,
    gamma = gamma,
    min_rsq = min_rsq,
    iid_test_type = iid_test_type,
    method = method,
    keep_permutations = keep_permutations
  )

  # ============================================================
  # 3. Restore caller RNG state on exit
  # ============================================================

  old_rng <- RNGkind()
  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
  }
  on.exit(
    RNGkind(kind = old_rng[1L], normal.kind = old_rng[2L], sample.kind = old_rng[3L]),
    add = TRUE
  )

  # ============================================================
  # 4. Single simulation worker
  # ============================================================

  run_one <- function(i, generator, args, test_fun, rec_fun, config) {
    X <- do.call(generator, args)
    record_times <- rec_fun(X)

    # In run_one(), wrap test_fun() temporarily:
    result <- tryCatch(
      test_fun(
        X = X,
        record_times = record_times,
        obs_type = config$obs_type,
        T_value = length(X),
        alpha = config$alpha,
        H0 = config$H0,
        lag = config$lag,
        warmup = config$warmup,
        approximate = config$approximate,
        one.sided = config$one.sided,
        K = config$K,
        gamma = config$gamma,
        min_rsq = config$min_rsq,
        iid_test_type = config$iid_test_type,
        method = config$method,
        verbose = FALSE,
        collect_errors = FALSE

      ),
      error = function(e) stop(sprintf("[sim %d] %s", i, conditionMessage(e)), call. = FALSE)
    )

    decision <- as.character(result$majority_decision)

    perm <- if (config$keep_permutations && !is.null(result$permutation_results)) {
      df <- result$permutation_results
      df$sim_id <- i
      df
    } else {
      NULL
    }

    list(
      sim_id = i,
      majority_decision = decision,
      stability = as.numeric(result$stability),
      entropy = as.numeric(result$entropy),
      correct = !is.na(decision) && decision == config$H0,
      permutations = perm,
      ties = result$ties,
      tied_models = result$tied_models,
      other_tied_models = result$other_tied_models

    )
  }

  # ============================================================
  # 5. Execute simulations
  # ============================================================

  if (parallel) {
    if (is.null(n_cores)) {
      detected <- parallel::detectCores(logical = FALSE)
      if (is.na(detected)) detected <- 2L
      n_cores <- max(1L, detected - 1L)
    }
    n_cores <- max(1L, min(as.integer(n_cores), n_sim))

    if (verbose) {
      message("Running ", n_sim, " simulations using ", n_cores, " cores.")
    }


    pkg_dir <- normalizePath(".", mustWork = TRUE)

    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    parallel::clusterCall(cl, function(path) {
      suppressPackageStartupMessages(pkgload::load_all(path, quiet = TRUE))
    }, path = pkg_dir)

    # Assign independent, reproducible L'Ecuyer-CMRG streams per worker
    if (!is.null(seed)) {
      parallel::clusterSetRNGStream(cl, iseed = as.integer(seed))
    }

    # If your package/helpers need attached namespaces on workers, do it here:
    # parallel::clusterCall(cl, function() {
    #   suppressPackageStartupMessages(library(YOUR_PACKAGE_NAME))
    # })

    results <- parallel::parLapply(
      cl,
      seq_len(n_sim),
      fun = run_one,
      generator = generator,
      args = args,
      test_fun = test_fun,
      rec_fun = rec_fun,
      config = config
    )
  } else {
    RNGkind(kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
    if (!is.null(seed)) {
      set.seed(as.integer(seed))
    }

    results <- vector("list", n_sim)
    if (verbose) {
      pb <- txtProgressBar(min = 0, max = n_sim, style = 3)
    }

    for (i in seq_len(n_sim)) {
      results[[i]] <- run_one(
        i = i,
        generator = generator,
        args = args,
        test_fun = test_fun,
        rec_fun = rec_fun,
        config = config
      )
      if (verbose) setTxtProgressBar(pb, i)
    }

    if (verbose) close(pb)
  }

  # ============================================================
  # 6. Simulation summary
  # ============================================================

  simulation_summary <- data.frame(

    sim_id = seq_len(n_sim),

    majority_decision = vapply(
      results,
      function(x) x$majority_decision,
      character(1)
    ),

    stability = vapply(
      results,
      function(x) x$stability,
      numeric(1)
    ),

    entropy = vapply(
      results,
      function(x) x$entropy,
      numeric(1)
    ),

    correct = vapply(
      results,
      function(x) x$correct,
      logical(1)
    ),

    stringsAsFactors = FALSE
  )

  # ============================================================
  # 7. Global performance
  # ============================================================

  model_frequency <- simulation_summary |>
    dplyr::count(
      majority_decision,
      name = "count"
    ) |>
    dplyr::mutate(
      proportion = count / n_sim
    )

  overall_accuracy <- mean(
    simulation_summary$correct,
    na.rm = TRUE
  )

  # ============================================================
  # 8. Confusion matrix
  # ============================================================

  confusion_matrix <- table(
    Truth = rep(H0, n_sim),
    Predicted = simulation_summary$majority_decision
  )

  # ============================================================
  # 9. Permutation results
  # ============================================================

  if (keep_permutations) {

    all_perm_results <- dplyr::bind_rows(
      lapply(
        results,
        `[[`,
        "permutations"
      )
    )

    permutation_stability <- all_perm_results |>
      dplyr::count(
        permutation,
        model
      ) |>
      tidyr::pivot_wider(
        names_from = model,
        values_from = n,
        values_fill = 0
      )

  } else {

    all_perm_results <- NULL
    permutation_stability <- NULL

  }

  # ============================================================
  # 10. Stability metrics
  # ============================================================

  stability_summary <- data.frame(

    mean_stability = mean(
      simulation_summary$stability,
      na.rm = TRUE
    ),

    median_stability = median(
      simulation_summary$stability,
      na.rm = TRUE
    ),

    mean_entropy = mean(
      simulation_summary$entropy,
      na.rm = TRUE
    )
  )

  # ============================================================
  # 11. Display results
  # ============================================================

  if (verbose) {

    cat("\n===== Overall Accuracy =====\n")
    print(round(overall_accuracy, 4))

    cat("\n===== Model Frequencies =====\n")
    print(model_frequency)

    cat("\n===== Stability Summary =====\n")
    print(stability_summary)
  }

  # ============================================================
  # 12. Return results
  # ============================================================

  return(list(
    truth = H0,
    overall_accuracy = overall_accuracy,
    model_frequency = model_frequency,
    stability_summary = stability_summary,
    confusion_matrix = confusion_matrix,
    simulation_summary = simulation_summary,
    permutation_stability = permutation_stability,
    permutation_results = all_perm_results
  ))
}
# simulation_test_permutation_analysis <- function(
#     n_sim = 1000,
#     T_value = 50,
#     generator,
#     series_args = list(),
#     n_arg = "T",
#     H0 = c("dtrw", "ldm", "iid", "ynm"),
#     alpha = 0.05,
#     lag = 10,
#     warmup = 2,
#     obs_type = c("all", "records"),
#     approximate = FALSE,
#     one.sided = FALSE,
#     K = NULL,
#     gamma = NULL,
#     min_rsq = 0.8,
#     iid_test_type = "Ljung-Box",
#     method = "Holm",
#     verbose = TRUE
# ) {
#
#   H0 <- match.arg(H0)
#   obs_type <- match.arg(obs_type)
#
#   args <- series_args
#   args[[n_arg]] <- T_value
#
#   all_perm_results <- list()
#
#   simulation_summary <- data.frame(
#     sim_id = seq_len(n_sim),
#     majority_decision = NA_character_,
#     stability = NA_real_,
#     #confidence = NA_real_,
#     entropy = NA_real_,
#     correct = NA,
#     stringsAsFactors = FALSE
#   )
#
#   pb <- txtProgressBar(
#     min = 0,
#     max = n_sim,
#     style = 3
#   )
#
#   for(i in seq_len(n_sim)) {
#
#     X <- do.call(generator, args)
#
    # result <- test_model_permutations(
    #   X = X,
    #   record_times = rec_times(X),
    #   obs_type = obs_type,
    #   T_value = length(X),
    #   alpha = alpha,
    #   lag = lag,
    #   warmup = warmup,
    #   approximate = approximate,
    #   one.sided = one.sided,
    #   verbose = FALSE
    # )
#
#     sim_res <- result$permutation_results
#
#     sim_res$sim_id <- i
#
#     all_perm_results[[i]] <- sim_res
#
#     simulation_summary$majority_decision[i] <-
#       as.character(result$majority_decision)
#
#     simulation_summary$stability[i] <-
#       result$stability
#
#     simulation_summary$entropy[i] <-
#       result$entropy
#
#     simulation_summary$correct[i] <-
#       result$majority_decision == H0
#
#     setTxtProgressBar(pb, i)
#
#   }
#
#   close(pb)
#
#   all_perm_results <-
#     dplyr::bind_rows(all_perm_results)
#
#   ## --------------------------
#   ## GLOBAL PERFORMANCE
#   ## --------------------------
#
#   model_frequency <-
#     simulation_summary |>
#     dplyr::count(
#       majority_decision,
#       name = "count"
#     )
#
#   model_frequency$proportion <-
#     model_frequency$count / n_sim
#
#   overall_accuracy <-
#     mean(
#       simulation_summary$correct,
#       na.rm = TRUE
#     )
#
#   ## --------------------------
#   ## CONFUSION MATRIX
#   ## --------------------------
#
#   confusion_matrix <-
#     table(
#       Truth = rep(H0, n_sim),
#       Predicted =
#         simulation_summary$majority_decision
#     )
#
#   ## --------------------------
#   ## PERMUTATION STABILITY
#   ## --------------------------
#
#   permutation_stability <-
#     all_perm_results |>
#     dplyr::count(
#       permutation,
#       model
#     ) |>
#     tidyr::pivot_wider(
#       names_from = model,
#       values_from = n,
#       values_fill = 0
#     )
#
#   ## --------------------------
#   ## STABILITY METRICS
#   ## --------------------------
#
#   stability_summary <- data.frame(
#
#     mean_stability =
#       mean(
#         simulation_summary$stability,
#         na.rm = TRUE
#       ),
#
#     median_stability =
#       median(
#         simulation_summary$stability,
#         na.rm = TRUE
#       ),
#
#     # mean_confidence =
#     #   mean(
#     #     simulation_summary$confidence,
#     #     na.rm = TRUE
#     #   ),
#
#     mean_entropy =
#       mean(
#         simulation_summary$entropy,
#         na.rm = TRUE
#       )
#   )
#
#   if(verbose) {
#
#     cat("\n===== Overall Accuracy =====\n")
#     print(round(overall_accuracy,4))
#
#     cat("\n===== Model Frequencies =====\n")
#     print(model_frequency)
#
#     cat("\n===== Stability Summary =====\n")
#     print(stability_summary)
#
#   }
#
#   list(
#
#     truth = H0,
#
#     overall_accuracy =
#       overall_accuracy,
#
#     model_frequency =
#       model_frequency,
#
#     stability_summary =
#       stability_summary,
#
#     confusion_matrix =
#       confusion_matrix,
#
#     simulation_summary =
#       simulation_summary,
#
#     permutation_stability =
#       permutation_stability,
#
#     permutation_results =
#       all_perm_results
#   )
# }

## Older Version -----------
#
# # sim_results <- Simulation_Permutation_Analysis(n_sim=2,
# # T=50,generator = DTRW_series, series_args =list(dist="cauchy",
# #  location=0, scale=1),H0 = "dtrw", obs_type = "all)
#
# ### 75% of the permutations trees return "dtrw" and 25% return "ynm".
# ### On average, one simulation will return the following:
# #  summary_total
# #  decision Freq
# #  1     DTRW 0.75
# #  2      YNM 0.25
#
#
#  ### Contingency Table of what each permutation returns
# #  perm_dec_table
# #  Permutation DTRW YNM
# #  1         CDLY  1.0 0.0
# #  2         CDYL  1.0 0.0
# #  3         CLDY  1.0 0.0
# #  4         CLYD  0.5 0.5
# #  5         CYDL  0.5 0.5
# #  6         CYLD  1.0 0.0
# #  7         DCLY  1.0 0.0
# #  8         DCYL  1.0 0.0
# #  9         DLCY  1.0 0.0
# #  10        DLYC  1.0 0.0
# #  11        DYCL  0.5 0.5
# #  12        DYLC  0.5 0.5
# #  13        LCDY  0.5 0.5
# #  14        LCYD  0.5 0.5
# #  15        LDCY  0.5 0.5
# #  16        LDYC  1.0 0.0
# #  17        LYCD  1.0 0.0
# #  18        LYDC  0.5 0.5
# #  19        YCDL  0.5 0.5
# #  20        YCLD  0.5 0.5
# #  21        YDCL  0.5 0.5
# #  22        YDLC  0.5 0.5
# #  23        YLCD  1.0 0.0
# #  24        YLDC  1.0 0.0
#
#  ## Under HO: "dtrw", those permutations having accuracy 1.0 returned
#  # "dtrw" across all simulations
# #     Permutation Success_Rate
# #     1         CDLY          1.0
# #     2         CDYL          1.0
# #     3         CLDY          1.0
# #     4         CLYD          0.5
# #     5         CYDL          0.5
# #     6         CYLD          1.0
# #     7         DCLY          1.0
# #     8         DCYL          1.0
# #     9         DLCY          1.0
# #     10        DLYC          1.0
# #     11        DYCL          0.5
# #     12        DYLC          0.5
# #     13        LCDY          0.5
# #     14        LCYD          0.5
# #     15        LDCY          0.5
# #     16        LDYC          1.0
# #     17        LYCD          1.0
# #     18        LYDC          0.5
# #     19        YCDL          0.5
# #     20        YCLD          0.5
# #     21        YDCL          0.5
# #     22        YDLC          0.5
# #     23        YLCD          1.0
# #     24        YLDC          1.0
# Simulation_Permutation_Analysis <- function(
#     n_sim = 1000,
#     T = 50,
#     generator, ## function:the function generating the series
#     series_args=list(), ## arguments of the generator function other than "T" and the "param_name" we are simulating
#     n_arg="T",
#     H0 = c("dtrw", "ldm", "iid", "ynm"),
#     alpha = 0.05,
#     lag = 10,
#     warmup = 2,
#     print = FALSE,
#     obs_type="all",
#     approximate = FALSE,
#     one.sided = FALSE
# ) {
#   H0 <- match.arg(H0)
#   if (!requireNamespace("combinat", quietly = TRUE)) {
#     stop("Please install 'combinat' package first.")
#   }
#
#   ## --- Helper: Generate series under true model H0
#   args <- series_args
#   args[[n_arg]] <- T   # could be "T" or "n"
#
#   ## --- Get all 24 permutations
#   test_ids <- c("D", "L", "C", "Y")
#   perms <- sapply(combinat::permn(test_ids), paste, collapse = "")
#
#   ## --- Storage
#   all_results <- expand.grid(
#     sim_id = 1:n_sim,
#     Permutation = perms,
#     stringsAsFactors = FALSE
#   )
#   all_results$decision <- NA_character_
#
#   ## --- Simulation loop
#   pb <- txtProgressBar(min = 0, max = n_sim, style = 3)
#   for (i in seq_len(n_sim)) {
#     X <- do.call(generator, args)
#     record_times = rec_times(X)
#     perm_result <-  test_model_permutations(X, alpha = alpha, lag = lag, warmup = warmup, K=K,
#                                             print= print, obs_type = obs_type, record_times = record_times,
#                                             approximate = approxiamte, one.sided = one.sided)
#
#     # store results for this simulation
#     all_results$decision[all_results$sim_id == i] <- (perm_result$decision)$decision
#     summary_per_sim =  perm_result$summary
#     setTxtProgressBar(pb, i)
#   }
#   close(pb)
#
#   ############## ------------------------ SUMARIES --------------------
#   # 1) global counts of Decisions (exclude NA)
#   summary_total <- all_results %>%
#     filter(!is.na(decision)) %>%
#     count(decision, name = "Freq") %>%
#     arrange(desc(Freq))
#   summary_total = as.data.frame(summary_total)
#   summary_total$Freq = summary_total$Freq/(n_sim*length(perms))
#
#
#   # 2) contingency table: how many times each permutation returned each decision
#   perm_dec_table <- all_results %>%
#     count(Permutation, decision) %>%
#     pivot_wider(names_from = decision, values_from = n, values_fill = 0)
#   perm_dec_table = as.data.frame( perm_dec_table)
#   perm_dec_table[,-1] =  perm_dec_table[,-1]/(n_sim)
#
#   ## 3) --- Accuracy by permutation (fraction of runs where decision matches true H0)
#   accuracy_by_perm <- aggregate(
#     I(all_results$decision == H0) ~ Permutation, data = all_results, FUN = mean
#   )
#   names(accuracy_by_perm)[2] <- "Success_Rate"
#
#
#   if(print){
#     message("\n===== Overall Summary =====")
#     print(summary_total)
#     message("\n===== Contingency Table =====")
#     print( perm_dec_table)
#     message("\n===== Accuracy by Permutation =====")
#     print(accuracy_by_perm[order(-accuracy_by_perm$Success_Rate), ])
#
#   }
#
#   return(list(
#     results_all = all_results,
#     global_accuracy = summary_total,
#     perm_stability =  perm_dec_table,
#     accuracy_by_perm = accuracy_by_perm
#   ))
# }



#########------------------Monte Carlo Simulation Limited ---------------######################
# Monte Carlo Simulation of Record Model Identification via Test Permutations
#
# Runs multiple simulations of time series generated under a specified null
# model (e.g. DTRW, LDM, iid, YNM),
# applies all 24 possible permutations of four record-based tests (DTRW, LDM,
# Classical, YNM),
# and records which test (if any) is accepted by each permutation.
#
# @param n_sim Number of simulated series (default = 1000)
# @param T Length of each time series (default = 50)
# @param generator String. The name of series generator
# @param series_args List. Arguments of the generator of the series, the
# argument "T" is not included
# @param n_arg Character. default is "T" as some generator functions take "n"
# @param H0 Character. The true generating process: "dtrw", "ldm",
# "iid", or "ynm"
# @param alpha Numeric. Significance level for all tests (default = 0.05)
# @param print logical default is FALSE, summary is not printed
# @return A list containing:
# \describe{
#   \item{results_all}{Data frame of all simulation × permutation outcomes}
#   \item{summary_total}{Frequency of accepted decisions across all runs}
#   \item{perm_dec_table}{Contingency Table of waht each permutation returns}
#   \item{accuracy_by_perm}{How often each permutation recovered the true H0}
# }
# @examples
# \dontrun{
# sim_results <- Simulation_Permutation_Analysis(n_sim=2, T=50,
# generator = DTRW_series, series_args = list(dist="cauchy",location=0, scale=1),
# H0 = "dtrw")
#
#
# ### 75% of the permutations trees return "dtrw" and 25% return "ynm".
# ### On average, one simulation will return the following:
# #  summary_total
# #  decision Freq
# #  1     DTRW 0.75
# #  2      YNM 0.25
#
#
#  ### Contingency Table of what each permutation returns
# #  perm_dec_table
# #  Permutation DTRW YNM
# #  1         CDLY  1.0 0.0
# #  2         CDYL  1.0 0.0
# #  3         CLDY  1.0 0.0
# #  4         CLYD  0.5 0.5
# #  5         CYDL  0.5 0.5
# #  6         CYLD  1.0 0.0
# #  7         DCLY  1.0 0.0
# #  8         DCYL  1.0 0.0
# #  9         DLCY  1.0 0.0
# #  10        DLYC  1.0 0.0
# #  11        DYCL  0.5 0.5
# #  12        DYLC  0.5 0.5
# #  13        LCDY  0.5 0.5
# #  14        LCYD  0.5 0.5
# #  15        LDCY  0.5 0.5
# #  16        LDYC  1.0 0.0
# #  17        LYCD  1.0 0.0
# #  18        LYDC  0.5 0.5
# #  19        YCDL  0.5 0.5
# #  20        YCLD  0.5 0.5
# #  21        YDCL  0.5 0.5
# #  22        YDLC  0.5 0.5
# #  23        YLCD  1.0 0.0
# #  24        YLDC  1.0 0.0
#
#
#  ## Under HO: "dtrw", those permutations having accuracy 1.0 returned "dtrw"
#  ##  across all simulations
# #     Permutation Success_Rate
# #     1         CDLY          1.0
# #     2         CDYL          1.0
# #     3         CLDY          1.0
# #     4         CLYD          0.5
# #     5         CYDL          0.5
# #     6         CYLD          1.0
# #     7         DCLY          1.0
# #     8         DCYL          1.0
# #     9         DLCY          1.0
# #     10        DLYC          1.0
# #     11        DYCL          0.5
# #     12        DYLC          0.5
# #     13        LCDY          0.5
# #     14        LCYD          0.5
# #     15        LDCY          0.5
# #     16        LDYC          1.0
# #     17        LYCD          1.0
# #     18        LYDC          0.5
# #     19        YCDL          0.5
# #     20        YCLD          0.5
# #     21        YDCL          0.5
# #     22        YDLC          0.5
# #     23        YLCD          1.0
# #     24        YLDC          1.0
# }
# Simulation_Permutation_Analysis_limited <- function(
#     n_sim = 1000,
#     T = 50,
#     generator, ## function:the function generating the series
#     series_args=list(), ## arguments of the generator function other than "T" and the "param_name" we are simulating
#     n_arg="T",
#     H0 = c("dtrw", "ldm", "iid", "ynm"),
#     alpha = 0.05,
#     print = FALSE
# ) {
#   H0 <- match.arg(H0)
#   if (!requireNamespace("combinat", quietly = TRUE)) {
#     stop("Please install 'combinat' package first.")
#   }
#
#   ## --- Helper: Generate series under true model H0
#   args <- series_args
#   args[[n_arg]] <- T   # could be "T" or "n"
#
#   ## --- Get all 24 permutations
#   test_ids <- c("D", "L", "C", "Y")
#   perms <- sapply(combinat::permn(test_ids), paste, collapse = "")
#
#   ## --- Storage
#   all_results <- expand.grid(
#     sim_id = 1:n_sim,
#     Permutation = perms,
#     stringsAsFactors = FALSE
#   )
#   all_results$decision <- NA_character_
#
#   ## --- Simulation loop
#   pb <- txtProgressBar(min = 0, max = n_sim, style = 3)
#   for (i in seq_len(n_sim)) {
#     X <- do.call(generator, args)
#     perm_result <-  Test_Permutation_limited(X, alpha = alpha, print= print)
#
#     # store results for this simulation
#     all_results$decision[all_results$sim_id == i] <- (perm_result$decision)$decision
#     summary_per_sim =  perm_result$summary
#     setTxtProgressBar(pb, i)
#   }
#   close(pb)
#
#   ############## ------------------------ SUMARIES --------------------
#   # 1) global counts of Decisions (exclude NA)
#   summary_total <- all_results %>%
#     filter(!is.na(decision)) %>%
#     count(decision, name = "Freq") %>%
#     arrange(desc(Freq))
#   summary_total = as.data.frame(summary_total)
#   summary_total$Freq = summary_total$Freq/(n_sim*length(perms))
#
#
#   # 2) contingency table: how many times each permutation returned each decision
#   perm_dec_table <- all_results %>%
#     count(Permutation, decision) %>%
#     pivot_wider(names_from = decision, values_from = n, values_fill = 0)
#   perm_dec_table = as.data.frame( perm_dec_table)
#   perm_dec_table[,-1] =  perm_dec_table[,-1]/(n_sim)
#
#   ## 3) --- Accuracy by permutation (fraction of runs where decision matches true H0)
#   accuracy_by_perm <- aggregate(
#     I(all_results$decision == H0) ~ Permutation, data = all_results, FUN = mean
#   )
#   names(accuracy_by_perm)[2] <- "Success_Rate"
#
#
#   if(print){
#     message("\n===== Overall Summary =====")
#     print(summary_total)
#     message("\n===== Contingency Table =====")
#     print( perm_dec_table)
#     message("\n===== Accuracy by Permutation =====")
#     print(accuracy_by_perm[order(-accuracy_by_perm$Success_Rate), ])
#
#   }
#
#   return(list(
#     results_all = all_results,
#     global_accuracy = summary_total,
#     perm_stability =  perm_dec_table,
#     accuracy_by_perm = accuracy_by_perm
#   ))
# }
#
