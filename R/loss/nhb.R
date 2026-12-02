#' Compute QALE (quality-adjusted life expectancy) at a given age
#'
#' @param age          Numeric. Patient age.
#' @param QALE_table   Data frame with columns: age, QALE (or S and u for computation),
#'   and LE (undiscounted life expectancy — required for duration-cap calculation).
#' @param r            Numeric. Discount rate.
#' @param discounted   Logical. TRUE if QALE_table$QALE already incorporates discounting.
#' @return List: QALE (possibly discounted), LE (undiscounted life expectancy at age).
#' @export
qale_compute <- function(age, QALE_table, r = 0.03, discounted = FALSE) {
  stopifnot(
    is.data.frame(QALE_table),
    all(c("age", "LE") %in% names(QALE_table)),
    is.numeric(age), age >= 0,
    is.numeric(r), r >= 0
  )

  ages <- QALE_table$age
  if (age < min(ages) || age > max(ages))
    fwas_warn(paste0("Age ", age, " is outside QALE table range [",
                     min(ages), ", ", max(ages), "]. Extrapolating."),
              level = "qale_extrapolation")

  # Linear interpolation for LE (undiscounted)
  LE <- stats::approx(ages, QALE_table$LE, xout = age, rule = 2)$y

  if (discounted) {
    if (!("QALE" %in% names(QALE_table)))
      stop("QALE_table must have a 'QALE' column when discounted = TRUE.", call. = FALSE)
    QALE <- stats::approx(ages, QALE_table$QALE, xout = age, rule = 2)$y
  } else if (all(c("S", "u") %in% names(QALE_table))) {
    # Compute from survival and utility columns
    sub  <- QALE_table[QALE_table$age >= age, , drop = FALSE]
    dt   <- diff(c(sub$age, sub$age[nrow(sub)] + 1))
    disc <- (1 + r)^(-(sub$age - age))
    QALE <- sum(sub$S * sub$u * disc * dt)
  } else if ("QALE" %in% names(QALE_table)) {
    QALE <- stats::approx(ages, QALE_table$QALE, xout = age, rule = 2)$y
    fwas_warn("QALE column used without discounted=TRUE flag. Verify whether these values incorporate discounting.",
              level = "qale_discount_flag")
  } else {
    stop("QALE_table must contain either 'QALE' or both 'S' and 'u' columns.", call. = FALSE)
  }

  list(QALE = QALE, LE = LE)
}

#' Compute the duration annuity factor Σ_{t=0}^{D-1} (1+r)^{-t}
#' Duration D is capped at the UNDISCOUNTED life expectancy LE (never at QALE).
#' @keywords internal
.annuity_factor <- function(D_input, LE_cap, r) {
  D <- min(D_input, LE_cap)      # cap at undiscounted LE; prevents double-discounting
  if (D <= 0) return(0)
  if (r < 1e-10) return(D)
  ts   <- seq(0, ceiling(D) - 1)
  sum((1 + r)^(-ts))
}

#' Net health benefit b(θ) for a given effect size
#'
#' @param theta         Numeric vector. Standardised effect sizes.
#' @param endpoint_type Character. "continuous" or "survival".
#' @param params List with elements:
#'   For "continuous": SD_scale (SD in population), du_dscale (marginal utility/unit),
#'     duration (expected benefit duration in years), LE_cap (undiscounted LE for capping),
#'     r (discount rate).
#'   For "survival": log_HR_effect (log hazard ratio = theta × scale), baseline_S (survival
#'     function as a step-function data frame with cols t, S), u_fn (utility as function of t),
#'     T_max (time horizon), r (discount rate).
#' @return Numeric vector of b(θ), same length as theta. b(0) = 0 always.
#' @export
net_health_benefit <- function(theta, endpoint_type = "continuous", params) {
  stopifnot(is.numeric(theta), is.list(params))
  b <- switch(endpoint_type,
    continuous = {
      stopifnot(all(c("SD_scale","du_dscale","duration","LE_cap","r") %in% names(params)))
      ann <- .annuity_factor(params$duration, params$LE_cap, params$r)
      theta * params$SD_scale * params$du_dscale * ann
    },
    survival = {
      stopifnot(all(c("log_HR_effect","baseline_S","u_fn","T_max","r") %in% names(params)))
      bs  <- params$baseline_S
      ufn <- params$u_fn
      vapply(theta, function(th) {
        log_HR <- params$log_HR_effect * th
        t_grid <- bs$t
        S_ctrl <- bs$S
        S_trt  <- S_ctrl^exp(log_HR)
        u_vals <- ufn(t_grid)
        disc   <- (1 + params$r)^(-t_grid)
        dt     <- diff(c(t_grid, params$T_max))
        sum((S_trt - S_ctrl) * u_vals * disc * dt)
      }, numeric(1L))
    },
    stop("endpoint_type must be 'continuous' or 'survival'.", call. = FALSE)
  )
  b
}

#' Harm + cost per QALY at null effect: h + c/λ
#' @param harm_rate Numeric ≥ 0. QALYs lost per patient at θ=0 (from safety data).
#' @param cost      Numeric ≥ 0. Monetary cost of intervention.
#' @param lambda    Numeric > 0. Willingness-to-pay threshold (monetary per QALY).
#' @return Numeric. h + c/λ in QALY units.
#' @export
harm_benefit_at_null <- function(harm_rate, cost, lambda) {
  stopifnot(is.numeric(harm_rate), harm_rate >= 0,
            is.numeric(cost),      cost >= 0,
            is.numeric(lambda),    lambda > 0)
  harm_rate + cost / lambda
}
