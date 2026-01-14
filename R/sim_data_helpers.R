# R/sim_data_helpers.R
# -------------------------------------------------------------------
# Two tiny helpers that reproduce your current simulation datasets
# without changing column names, formulas, or distributions.
# -------------------------------------------------------------------


#' Staggered-adoption dataset: PR & MB (OLS/IV)
#' Same DGP style as simulate_fat_mb_panel(), but:
#'  * per-unit lengths: at least 10 pre and 5 post
#'  * staggered adoption (adopt_year differs across units)
#'  * two exogenous covariates (X1, X2)
#'  optional outcome lags (Y_lag1, Y_lag2)
#' Columns (unchanged): state, Year, adopt_year, timeToTreat, covariate1,
#' covariate2, instrument, ln_age_mort_rate.
#'
#' @param pre_min Number of years before adoption (min/max per unit). Default 10/14.
#' @param pre_max Number of years before adoption (min/max per unit). Default 10/14.
#' @param post_min Number of years after adoption (min/max per unit). Default 5/9.
#' @param post_max Number of years after adoption (min/max per unit). Default 5/9.
#' @param add_lags Adds lags to introduce staggering
#' @return A tibble with the simulated panel.
#' @export
simulate_fat_mb_panel_staggered <- function(
    n = 50,
    pre_min = 10, pre_max = 14, # at least 10 pre per unit
    post_min = 5, post_max = 9, # at least 5 post per unit
    rho = 0.9,
    att = 0, # constant ATT after adoption (0 = pure counterfactual)
    stationary = TRUE,
    seed = 1L,
    add_lags = TRUE
) {
  stopifnot(pre_min >= 1, pre_max >= pre_min, post_min >= 1, post_max >= post_min)
  stopifnot(rho > -1, rho < 1)
  set.seed(seed)

  units <- paste0("i", seq_len(n))

  # Draw per-unit pre/post lengths (stagger comes naturally from different adoption indices)
  pre_len <- sample(pre_min:pre_max, size = n, replace = TRUE)
  post_len <- sample(post_min:post_max, size = n, replace = TRUE)

  # For each unit, the time index runs t = 1, ..., T_i with T_i = pre_len[i] + post_len[i]
  # Adoption happens at index adopt_year_i = pre_len[i] + 1 (first treated period),
  # so timeToTreat = t - adopt_year_i.
  # This mirrors your previous design where tau is the shared adoption index,
  # but now it is unit-specific.

  # Unit FE and linear trend slope (kept simple)
  mu_i <- runif(n, -1, 1)
  delta_i <- rep(1, n)

  # Covariate effects (homogeneous by design for clarity)
  gamma <- c(0.4, -0.3)

  make_unit <- function(j) {
    Tj <- pre_len[j] + post_len[j]
    tgrid <- seq_len(Tj)
    adopt_idx <- pre_len[j] + 1L # first treated period

    # Shocks
    U <- rnorm(Tj)

    # Initial condition
    if (stationary) {
      burn <- 100
      y_prev <- 0
      for (b in seq_len(burn)) y_prev <- mu_i[j] + rho * y_prev + rnorm(1)
    } else {
      y_prev <- rnorm(1, mean = 1, sd = sqrt(2))
    }

    # AR(1) backbone
    Y1 <- numeric(Tj)
    Y1[1] <- mu_i[j] + rho * y_prev + U[1]
    for (tt in 2:Tj) Y1[tt] <- mu_i[j] + rho * Y1[tt - 1] + U[tt]

    # Deterministic trend + exogenous covariates
    X1 <- rnorm(Tj)
    X2 <- rnorm(Tj)
    trend <- delta_i[j] * tgrid
    Y0 <- Y1 + trend + gamma[1] * X1 + gamma[2] * X2

    # Constant ATT after adoption (if att != 0)
    TE <- numeric(Tj)
    if (post_len[j] > 0 && att != 0) {
      TE[adopt_idx:Tj] <- att
    }
    Y <- Y0 + TE

    df <- data.frame(
      unit = units[j],
      t = tgrid,
      adopt_year = adopt_idx, # unit-specific adoption index
      timeToTreat = tgrid - adopt_idx, # centered time index
      Y = Y,
      X1 = X1,
      X2 = X2
    )

    if (add_lags) {
      df <- df |>
        dplyr::arrange(t) |>
        dplyr::mutate(
          Y_lag1 = dplyr::lag(Y, 1),
          Y_lag2 = dplyr::lag(Y, 2)
        )
    }

    df
  }

  out <- lapply(seq_len(n), make_unit) |>
    dplyr::bind_rows() |>
    dplyr::arrange(unit, t)

  # (Optional) quick sanity checks:
  # out |>
  #   dplyr::group_by(unit) |>
  #   dplyr::summarise(pre = sum(timeToTreat < 0), post = sum(timeToTreat >= 0), .groups = "drop") |>
  #   summary()

  out
}



# R/sim_data_helpers.R
# -------------------------------------------------------------------
# Simulators for vignette examples with unified naming:
#   Common columns: unit, t, adopt_year, timeToTreat, Y, X1, X2
#   DFAT adds: treated (logical)
# -------------------------------------------------------------------

# # ---- No-control dataset: PR & MB (OLS/IV) ----
# # AR(1) + deterministic trend + exogenous covariates (X1, X2)
# # Optional ATT post-τ (default 0). Optional lags Y_{t-1}, Y_{t-2}.
# simulate_fat_mb_panel <- function(n = 50,
#                                   T_val = 8,
#                                   tau = 5,
#                                   rho = 0.9,
#                                   att = 0,
#                                   stationary = TRUE,
#                                   seed = 1L,
#                                   add_lags = TRUE) {
#   stopifnot(T_val >= 3, tau >= 2, tau <= T_val, rho > -1, rho < 1)
#   set.seed(seed)
#
#   units <- paste0("i", seq_len(n))
#   tgrid <- seq_len(T_val)
#
#   # unit effects & trend slopes
#   mu_i    <- runif(n, -1, 1)
#   delta_i <- rep(1, n)  # keep simple & clean for vignette
#
#   # shocks
#   U <- matrix(rnorm(n * T_val), nrow = n, ncol = T_val)
#
#   # initial condition
#   if (stationary) {
#     burn <- 100; y_prev <- numeric(n)
#     for (b in seq_len(burn)) y_prev <- mu_i + rho * y_prev + rnorm(n)
#   } else {
#     y_prev <- rnorm(n, mean = 1, sd = sqrt(2))
#   }
#
#   # AR(1)
#   Y1 <- matrix(NA_real_, nrow = n, ncol = T_val)
#   Y1[, 1] <- mu_i + rho * y_prev + U[, 1]
#   for (tt in 2:T_val) Y1[, tt] <- mu_i + rho * Y1[, tt - 1] + U[, tt]
#
#   # deterministic trend + exogenous covariates
#   trend <- outer(delta_i, tgrid, "*")
#   X1 <- matrix(rnorm(n * T_val), nrow = n)
#   X2 <- matrix(rnorm(n * T_val), nrow = n)
#   gamma <- c(0.4, -0.3)
#   Y0 <- Y1 + trend + gamma[1] * X1 + gamma[2] * X2
#
#   # constant treatment effect after tau
#   TE <- matrix(0, nrow = n, ncol = T_val)
#   if (tau < T_val && att != 0) TE[, (tau + 1):T_val] <- att
#   Y <- Y0 + TE
#
#   df <- data.frame(
#     unit        = rep(units, each = T_val),
#     t           = rep(tgrid, times = n),
#     adopt_year  = tau,
#     timeToTreat = rep(tgrid - tau, times = n),
#     Y           = as.vector(t(Y)),
#     X1          = as.vector(t(X1)),
#     X2          = as.vector(t(X2))
#   )
#
#   if (add_lags) {
#     df <- df |>
#       dplyr::arrange(unit, t) |>
#       dplyr::group_by(unit) |>
#       dplyr::mutate(
#         Y_lag1 = dplyr::lag(Y, 1),
#         Y_lag2 = dplyr::lag(Y, 2)
#       ) |>
#       dplyr::ungroup()
#   }
#
#   df
# }

# ---- DFAT dataset: treated + control ----
# Same columns + 'treated'. Treated have staggered adoption; controls have NA adopt_year.
# Optional common calendar-year shock that affects both groups (DFAT should difference it out).
#' @export
simulate_dfat_panel <- function(n = 40,
                                T_val = 20,
                                share_treated = 0.5,
                                rho = 0.9,
                                att = 0.25,
                                stationary = TRUE,
                                start_year = 2000,
                                common_shock_year = NULL,
                                shock_size = 0,
                                seed = 42L,
                                add_lags = TRUE) {
  stopifnot(T_val >= 3, share_treated > 0, share_treated < 1, rho > -1, rho < 1)
  set.seed(seed)

  units <- paste0("i", seq_len(n))
  years <- start_year + seq_len(T_val) - 1L

  # treated vs control
  n_treated <- max(1L, round(n * share_treated))
  treated_units <- sample(units, n_treated)
  is_treated <- units %in% treated_units

  # adoption years for treated (narrow band for clean visuals)
  adopt_band <- if (T_val >= 8) c(years[4], years[6]) else c(years[3], years[5])
  adopt_year_by_unit <- rep(NA_integer_, n)
  adopt_year_by_unit[is_treated] <- sample(adopt_band[1]:adopt_band[2], sum(is_treated), replace = TRUE)

  # DGP parts
  mu_i    <- runif(n, -1, 1)
  delta_i <- rep(1, n)
  U <- matrix(rnorm(n * T_val), nrow = n, ncol = T_val)

  if (stationary) {
    burn <- 100; y_prev <- numeric(n)
    for (b in seq_len(burn)) y_prev <- mu_i + rho * y_prev + rnorm(n)
  } else {
    y_prev <- rnorm(n, mean = 1, sd = sqrt(2))
  }

  Y1 <- matrix(NA_real_, nrow = n, ncol = T_val)
  Y1[, 1] <- mu_i + rho * y_prev + U[, 1]
  for (tt in 2:T_val) Y1[, tt] <- mu_i + rho * Y1[, tt - 1] + U[, tt]

  trend <- outer(delta_i, seq_len(T_val), "*")
  X1 <- matrix(rnorm(n * T_val), nrow = n)
  X2 <- matrix(rnorm(n * T_val), nrow = n)
  gamma <- c(0.4, -0.3)
  Y0 <- Y1 + trend + gamma[1] * X1 + gamma[2] * X2

  # treatment effect only for treated units, strictly after adopt_year
  TE <- matrix(0, nrow = n, ncol = T_val)
  if (att != 0) {
    for (i in seq_len(n)) {
      ay <- adopt_year_by_unit[i]
      if (!is.na(ay)) {
        t_idx <- which(years > ay)
        if (length(t_idx) > 0) TE[i, t_idx] <- att
      }
    }
  }
  Y <- Y0 + TE

  # optional common shock from a calendar year onward
  if (!is.null(common_shock_year)) {
    stopifnot(common_shock_year %in% years)
    t0 <- which(years >= common_shock_year)
    if (length(t0) > 0 && shock_size != 0) Y[, t0] <- Y[, t0] + shock_size
  }

  # build df with unified names
  df <- data.frame(
    unit        = rep(units, each = T_val),
    t           = rep(seq_len(T_val), times = n),
    adopt_year  = rep(adopt_year_by_unit, each = T_val),
    timeToTreat = NA_real_,  # NA for controls; filled for treated just below
    Y           = as.vector(t(Y)),
    X1          = as.vector(t(X1)),
    X2          = as.vector(t(X2)),
    treated     = rep(is_treated, each = T_val),
    Year        = rep(years, times = n) # keep Year only for plotting; not used by the package
  )

  # fill timeToTreat for treated units (controls remain NA here; the package redefines internally)
  df$timeToTreat[!is.na(df$adopt_year)] <- df$t - (df$adopt_year - start_year + 1L)

  # simple lags if desired
  if (add_lags) {
    df <- df |>
      dplyr::arrange(unit, t) |>
      dplyr::group_by(unit) |>
      dplyr::mutate(
        Y_lag1 = dplyr::lag(Y, 1),
        Y_lag2 = dplyr::lag(Y, 2)
      ) |>
      dplyr::ungroup()
  }

  # Drop the extra calendar column if you want *only* unified names:
  df$Year <- NULL

  df
}


#' #' Simulate FAT test data (no explicit control group)
#' #'
#' #' Reproduces the dataset created by dev/simulate_fat_testdata.R (first part).
#' #' Columns (unchanged): state, Year, adopt_year, timeToTreat, covariate1,
#' #' covariate2, instrument, ln_age_mort_rate.
#' #'
#' #' @param seed RNG seed. Default 123 to reproduce your script exactly.
#' #' @param n_units Number of units. Default 20.
#' #' @param n_years Number of years per unit. Default 10.
#' #' @param min_year First year. Default 2000.
#' #' @return A tibble with the simulated panel.
#' #' @export
#' simulate_fat_testdata <- function(seed = 123,
#'                                   n_units = 20,
#'                                   n_years = 10,
#'                                   min_year = 2000) {
#'   set.seed(seed)
#'
#'   unit_names <- paste0("state", 1:n_units)
#'
#'   data_list <- lapply(unit_names, function(unit) {
#'     treat_year <- sample(2004:2007, 1)  # Treatment years between 2004 and 2007
#'     years <- min_year:(min_year + n_years - 1)
#'
#'     tibble::tibble(
#'       state = unit,
#'       Year = years,
#'       adopt_year = treat_year,
#'       timeToTreat = Year - treat_year,
#'       covariate1 = stats::rnorm(n_years, mean = 0, sd = 1),
#'       covariate2 = stats::rnorm(n_years, mean = 0, sd = 1),
#'       instrument = dplyr::lag(covariate1, 2),
#'       ln_age_mort_rate = 3 +
#'         0.05 * (years - min_year) -
#'         0.2 * (years >= treat_year) +
#'         0.3 * stats::rnorm(n_years) +
#'         0.5 * stats::rnorm(1) # base trend + noise + unit FE
#'     )
#'   })
#'
#'   sim_data <- dplyr::bind_rows(data_list)
#'
#'   # Clean up instrument column (remove NA due to lag) exactly as in your script
#'   sim_data <- sim_data %>%
#'     dplyr::group_by(state) %>%
#'     dplyr::mutate(instrument = dplyr::lag(covariate1, 2)) %>%
#'     dplyr::ungroup()
#'
#'   sim_data
#' }
#'
#'
#' #' Simulate FAT test data with treated vs. control units
#' #'
#' #' Reproduces the dataset created by dev/simulate_fat_testdata.R (second part).
#' #' Columns (unchanged): state, Year, treated, adopt_year, time_to_treat,
#' #' covariate1, covariate2, y0, ln_age_mort_rate.
#' #'
#' #' @param seed RNG seed. Default 42 to reproduce your script exactly.
#' #' @param n_units Number of units. Default 40.
#' #' @param n_years Number of years per unit. Default 10.
#' #' @param start_year First year. Default 2000.
#' #' @return A data.frame with the simulated panel (column types match your code).
#' #' @export
#' simulate_dfat_testdata <- function(seed = 42,
#'                                    n_units = 40,
#'                                    n_years = 10,
#'                                    start_year = 2000) {
#'   set.seed(seed)
#'
#'   units <- paste0("state", 1:n_units)
#'   years <- start_year + 0:(n_years - 1)
#'
#'   sim_data_with_controls <- expand.grid(state = units, Year = years)
#'   sim_data_with_controls <- sim_data_with_controls[
#'     order(sim_data_with_controls$state, sim_data_with_controls$Year), ]
#'
#'   # Half treated, half control
#'   treated_units <- sample(units, n_units / 2)
#'   sim_data_with_controls$treated <- sim_data_with_controls$state %in% treated_units
#'
#'   # Assign adoption year only to treated units (keep your exact logic)
#'   sim_data_with_controls$adopt_year <- ifelse(
#'     sim_data_with_controls$treated,
#'     sample(2003:2006, length(treated_units), replace = TRUE)[
#'       match(sim_data_with_controls$state[sim_data_with_controls$treated], treated_units)
#'     ],
#'     NA
#'   )
#'
#'   # Time to treatment (note: underscore name kept exactly)
#'   sim_data_with_controls$time_to_treat <-
#'     sim_data_with_controls$Year - sim_data_with_controls$adopt_year
#'
#'   # Covariates
#'   sim_data_with_controls$covariate1 <- stats::rnorm(nrow(sim_data_with_controls))
#'   sim_data_with_controls$covariate2 <- stats::rnorm(nrow(sim_data_with_controls))
#'
#'   # True untreated outcome (y0), unchanged
#'   sim_data_with_controls$y0 <- with(
#'     sim_data_with_controls,
#'     0.5 * covariate1 - 0.3 * covariate2 + 0.05 * (Year - start_year) +
#'       stats::rnorm(nrow(sim_data_with_controls), sd = 0.2)
#'   )
#'
#'   # Add treatment effect after adoption for treated units, unchanged
#'   sim_data_with_controls$ln_age_mort_rate <- sim_data_with_controls$y0 +
#'     ifelse(sim_data_with_controls$treated &
#'              !is.na(sim_data_with_controls$adopt_year) &
#'              sim_data_with_controls$Year > sim_data_with_controls$adopt_year,
#'            0.25, 0)
#'
#'   sim_data_with_controls
#' }



