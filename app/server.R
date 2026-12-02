# FWAS Studio — Server Logic

library(shiny)
library(DT)
library(plotly)

# Null-coalescing operator (may also be defined in package namespace)
if (!exists("%||%", mode = "function")) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
}

server <- function(input, output, session) {

  # =========================================================================
  # Reactive: parse beta_edges from text area
  # =========================================================================
  rv_beta_edges <- shiny::reactive({
    txt <- input$beta_edges_text
    if (is.null(txt) || nchar(trimws(txt)) == 0L) return(NULL)

    lines <- strsplit(txt, "\n")[[1L]]
    lines <- trimws(lines[nchar(trimws(lines)) > 0L])

    parsed <- tryCatch({
      vals <- numeric(length(lines))
      nms  <- character(length(lines))
      for (i in seq_along(lines)) {
        parts <- strsplit(lines[i], "=")[[1L]]
        if (length(parts) != 2L) stop(sprintf("Cannot parse line %d: '%s'", i, lines[i]))
        nms[i]  <- trimws(parts[1L])
        vals[i] <- as.numeric(trimws(parts[2L]))
        if (is.na(vals[i])) stop(sprintf("Non-numeric beta on line %d", i))
      }
      stats::setNames(vals, nms)
    }, error = function(e) {
      list(error = conditionMessage(e))
    })

    parsed
  })

  output$beta_edges_status <- shiny::renderUI({
    be <- rv_beta_edges()
    if (is.null(be)) return(shiny::tags$span(class = "text-muted small", "No edges entered."))
    if (is.list(be) && !is.null(be$error))
      return(shiny::tags$span(class = "text-danger small",
                               shiny::icon("circle-xmark"), " ", be$error))
    shiny::tags$span(class = "text-success small",
                      shiny::icon("circle-check"),
                      sprintf(" %d edge(s) parsed.", length(be)))
  })


  # =========================================================================
  # Reactive: historical effects
  # =========================================================================
  rv_hist_effects <- shiny::reactive({
    if (!is.null(input$hist_effects_file)) {
      df <- tryCatch(
        utils::read.csv(input$hist_effects_file$datapath, stringsAsFactors = FALSE),
        error = function(e) NULL
      )
      if (!is.null(df) && all(c("theta_hat", "se") %in% names(df))) return(df)
    }

    # Fallback: inline text
    txt <- input$hist_effects_inline
    if (is.null(txt) || nchar(trimws(txt)) == 0L) return(NULL)
    lines <- strsplit(txt, "\n")[[1L]]
    lines <- trimws(lines[nchar(trimws(lines)) > 0L])
    if (length(lines) < 2L) return(NULL)
    rows <- tryCatch({
      lapply(lines, function(l) {
        parts <- as.numeric(strsplit(l, ",")[[1L]])
        if (length(parts) != 2L || any(is.na(parts))) stop("parse error")
        list(theta_hat = parts[1L], se = parts[2L])
      })
    }, error = function(e) NULL)
    if (is.null(rows)) return(NULL)
    data.frame(
      theta_hat = sapply(rows, `[[`, "theta_hat"),
      se        = sapply(rows, `[[`, "se"),
      stringsAsFactors = FALSE
    )
  })

  output$hist_effects_status <- shiny::renderUI({
    df <- rv_hist_effects()
    if (is.null(df))
      return(shiny::tags$span(class = "text-muted small",
                               "No data loaded. Use file upload or inline entry."))
    shiny::tags$span(class = "text-success small",
                      shiny::icon("circle-check"),
                      sprintf(" %d studies loaded.", nrow(df)))
  })


  # =========================================================================
  # Reactive: replication data
  # =========================================================================
  rv_replic_data <- shiny::reactive({
    if (is.null(input$replic_data_file)) return(NULL)
    tryCatch(
      utils::read.csv(input$replic_data_file$datapath, stringsAsFactors = FALSE),
      error = function(e) NULL
    )
  })

  output$replic_data_status <- shiny::renderUI({
    rd <- rv_replic_data()
    if (is.null(rd))
      return(shiny::tags$span(class = "text-muted small",
                               "No replication data. Historical z-statistics will be used."))
    shiny::tags$span(class = "text-success small",
                      shiny::icon("circle-check"),
                      sprintf(" %d replication records.", nrow(rd)))
  })


  # =========================================================================
  # Reactive: QALE table
  # =========================================================================
  rv_qale_table <- shiny::reactive({
    if (!is.null(input$qale_file)) {
      df <- tryCatch(
        utils::read.csv(input$qale_file$datapath, stringsAsFactors = FALSE),
        error = function(e) NULL
      )
      if (!is.null(df) && all(c("age", "QALE", "u") %in% names(df))) return(df)
    }
    # Built-in simple QALE table (approximate UK/WHO values, illustrative)
    ages <- seq(0, 90, by = 5)
    data.frame(
      age   = ages,
      QALE  = pmax(0, 75 - ages) * 0.80,
      u     = pmax(0, 1 - ages / 120),
      stringsAsFactors = FALSE
    )
  })

  output$qale_status <- shiny::renderUI({
    if (is.null(input$qale_file))
      return(shiny::tags$span(class = "text-warning small",
                               shiny::icon("triangle-exclamation"),
                               " Using built-in approximate QALE table."))
    shiny::tags$span(class = "text-success small",
                      shiny::icon("circle-check"), " Custom QALE table loaded.")
  })


  # =========================================================================
  # Reactive: evidence dimensions
  # =========================================================================
  rv_evidence <- shiny::reactive({
    if (is.null(input$evidence_file)) return(NULL)
    tryCatch(
      as.matrix(utils::read.csv(input$evidence_file$datapath, stringsAsFactors = FALSE)),
      error = function(e) NULL
    )
  })


  # =========================================================================
  # Derived reactive: build fwas_inputs
  # =========================================================================
  rv_inputs_obj <- shiny::reactive({
    shiny::req(rv_hist_effects())
    shiny::req(!is.null(rv_beta_edges()) && !is.list(rv_beta_edges()))

    hist_df <- rv_hist_effects()
    be      <- rv_beta_edges()
    n_val   <- as.integer(input$n_exact)

    # Build a simple 2-node DAG from source / target names
    source_nm <- trimws(input$source_node)
    target_nm <- trimws(input$target_node)
    if (nchar(source_nm) == 0L) source_nm <- "T_star"
    if (nchar(target_nm) == 0L) target_nm <- "T"

    dag_obj <- igraph::make_directed_graph(c(source_nm, target_nm))
    igraph::V(dag_obj)$name <- c(source_nm, target_nm)

    # Ensure at least the direct edge is in beta_edges
    edge_key <- paste0(source_nm, "|", target_nm)
    if (!(edge_key %in% names(be))) {
      be[edge_key] <- 0.80   # default fidelity if not specified
    }

    # Pilot data
    pilot_df <- NULL
    if (isTRUE(input$use_pilot)) {
      pilot_df <- data.frame(
        theta_hat = input$pilot_theta_hat,
        se        = input$pilot_se,
        stringsAsFactors = FALSE
      )
    }

    B_mc_val <- as.integer(input$B_mc)
    if (is.na(B_mc_val) || B_mc_val <= 0L) B_mc_val <- NULL

    tryCatch(
      fwas_inputs(
        n               = n_val,
        DAG             = dag_obj,
        beta_edges      = be,
        R_M             = input$R_M,
        hist_effects    = hist_df,
        replic_data     = rv_replic_data(),
        X_evidence      = rv_evidence(),
        QALE_table      = rv_qale_table(),
        harm_rate       = input$harm_rate,
        kappa_FP        = input$kappa_FP,
        kappa_FN        = input$kappa_FN,
        r               = input$r_discount,
        pilot           = pilot_df,
        B_mc            = B_mc_val,
        endpoint_type   = input$endpoint_type,
        QALE_discounted = isTRUE(input$qale_discounted),
        sigma_ref       = input$sigma_ref,
        verbose         = isTRUE(input$verbose_mc)
      ),
      error = function(e) {
        shiny::showNotification(
          paste0("Input validation error: ", conditionMessage(e)),
          type = "error", duration = 10
        )
        NULL
      }
    )
  })


  # =========================================================================
  # Main computation reactive: runs on button click
  # =========================================================================
  rv_result <- shiny::eventReactive(input$run_fwas, {
    inp <- rv_inputs_obj()
    shiny::req(!is.null(inp))

    shiny::withProgress(message = "Running FWAS pipeline...", value = 0, {
      shiny::incProgress(0.1, detail = "Fitting MAP prior")
      Sys.sleep(0.05)  # allow UI to update

      result <- tryCatch({
        mode_val <- input$analysis_mode

        shiny::incProgress(0.3, detail = "Fitting EPPM")

        if (mode_val == "gwas") {
          gwas_p <- list(
            pi_gwas        = input$gwas_pi,
            n_snps         = as.integer(input$gwas_n_snps),
            sigma_ref_gwas = input$gwas_sigma_ref,
            ld_r2          = input$gwas_ld_r2
          )
          shiny::incProgress(0.5, detail = "Computing fidelity")
          fwas(inp, mode = "gwas", gwas_params = gwas_p)
        } else {
          shiny::incProgress(0.5, detail = "Computing fidelity")
          fwas(inp, mode = "rct")
        }
      }, error = function(e) {
        shiny::showNotification(
          paste0("FWAS failed: ", conditionMessage(e)),
          type = "error", duration = 15
        )
        NULL
      })

      shiny::incProgress(1.0, detail = "Done")
      result
    })
  })


  # =========================================================================
  # output$has_result: flag for conditional header badge
  # =========================================================================
  output$has_result <- shiny::reactive({
    if (!is.null(rv_result())) "true" else "false"
  })
  shiny::outputOptions(output, "has_result", suspendWhenHidden = FALSE)


  # =========================================================================
  # Header badge
  # =========================================================================
  output$header_alpha_badge <- shiny::renderUI({
    res <- rv_result()
    if (is.null(res)) return(NULL)
    alpha_disp <- if (!is.na(res$alpha_robust)) res$alpha_robust else res$alpha_point
    if (is.na(alpha_disp)) return(NULL)
    cls <- if (alpha_disp < 0.05) "bg-success" else
           if (alpha_disp > 0.05) "bg-warning text-dark" else "bg-info text-dark"
    shiny::tags$span(
      class = paste("badge fw-bold fs-6", cls),
      sprintf("α* = %.5f", alpha_disp)
    )
  })


  # =========================================================================
  # Prior calibration outputs
  # =========================================================================
  output$pi_hat_display <- shiny::renderUI({
    # Try to compute live pi_hat from EPPM without full run
    hist_df <- rv_hist_effects()
    if (is.null(hist_df) || nrow(hist_df) < 2L)
      return(shiny::tags$p(class = "text-muted", "Load historical data to preview π̂."))

    tryCatch({
      map_fit <- fit_map_prior(hist_df$theta_hat, hist_df$se)
      pow_v   <- compute_pow(hist_df$theta_hat, hist_df$se)
      z_hist  <- hist_df$theta_hat / hist_df$se
      R_v     <- as.integer(abs(z_hist) > stats::qnorm(0.975))
      ep      <- fit_eppm(R_v, pow_v)
      pi_disp <- ep$pi_mean %||% mean(ep$pi_fitted)

      shiny::div(
        class = "text-center py-2",
        shiny::tags$h2(class = "text-primary fw-bold mb-0",
                        sprintf("%.4f", pi_disp)),
        shiny::tags$p(class = "text-muted small mb-1",
                       "(Approx field-mean π̂; 95% CI from beta SE)"),
        shiny::tags$p(class = "text-muted small",
                       sprintf("n = %d  |  replicated = %d",
                               ep$n_studies, ep$n_replicated))
      )
    }, error = function(e) {
      shiny::tags$p(class = "text-warning small",
                     "Cannot compute π̂: ", conditionMessage(e))
    })
  })

  output$eppm_plot <- plotly::renderPlotly({
    hist_df <- rv_hist_effects()
    if (is.null(hist_df) || nrow(hist_df) < 2L)
      return(plotly::plot_ly() |> plotly::layout(title = "No data"))

    tryCatch({
      map_fit <- fit_map_prior(hist_df$theta_hat, hist_df$se)
      pow_v   <- compute_pow(hist_df$theta_hat, hist_df$se)
      z_hist  <- hist_df$theta_hat / hist_df$se
      R_v     <- as.integer(abs(z_hist) > stats::qnorm(0.975))

      pi_grid <- seq(0.001, 0.999, length.out = 200)
      neg_ll  <- function(pi) {
        p_rep <- pi * pow_v + (1 - pi) * 0.05
        p_rep <- pmax(pmin(p_rep, 1 - 1e-10), 1e-10)
        -sum(R_v * log(p_rep) + (1L - R_v) * log(1 - p_rep))
      }
      ll_grid <- -vapply(pi_grid, neg_ll, numeric(1L))
      ll_grid <- ll_grid - max(ll_grid)

      plotly::plot_ly(
        x = pi_grid, y = exp(ll_grid),
        type = "scatter", mode = "lines",
        line = list(color = "#6366f1", width = 2),
        name = "Profile likelihood"
      ) |>
      plotly::layout(
        title  = list(text = "EPPM Profile Likelihood (Relative)", font = list(size = 13)),
        xaxis  = list(title = "π (prior plausibility)"),
        yaxis  = list(title = "Relative likelihood"),
        paper_bgcolor = "#0f1117", plot_bgcolor = "#1e293b",
        font   = list(color = "#e2e8f0"),
        xaxis  = list(gridcolor = "#334155"),
        yaxis  = list(gridcolor = "#334155")
      )
    }, error = function(e) {
      plotly::plot_ly() |>
        plotly::layout(title = paste("Error:", conditionMessage(e)))
    })
  })

  output$map_prior_summary <- shiny::renderUI({
    hist_df <- rv_hist_effects()
    if (is.null(hist_df) || nrow(hist_df) < 2L) return(shiny::tags$p(""))
    tryCatch({
      mp <- fit_map_prior(hist_df$theta_hat, hist_df$se)
      shiny::div(
        class = "row g-2 mt-1",
        shiny::div(class = "col-4",
          shiny::tags$div(class = "text-center",
            shiny::tags$div(class = "text-primary fw-bold", sprintf("%.3f", mp$mu_h)),
            shiny::tags$div(class = "text-muted small", "μ_h (mean)"))),
        shiny::div(class = "col-4",
          shiny::tags$div(class = "text-center",
            shiny::tags$div(class = "text-primary fw-bold", sprintf("%.3f", mp$tau_h)),
            shiny::tags$div(class = "text-muted small", "τ_h (between-study SD)"))),
        shiny::div(class = "col-4",
          shiny::tags$div(class = "text-center",
            shiny::tags$div(class = "text-primary fw-bold", as.character(mp$n_studies)),
            shiny::tags$div(class = "text-muted small", "k (studies)")))
      )
    }, error = function(e) shiny::tags$p(class = "text-danger small", conditionMessage(e)))
  })


  # =========================================================================
  # Effect distribution panel outputs
  # =========================================================================
  output$g_density_plot <- plotly::renderPlotly({
    hist_df <- rv_hist_effects()
    if (is.null(hist_df) || nrow(hist_df) < 2L)
      return(plotly::plot_ly() |> plotly::layout(title = "No data"))

    tryCatch({
      map_fit  <- fit_map_prior(hist_df$theta_hat, hist_df$se)
      gref_fit <- fit_gref(input$sigma_ref)
      pow_v    <- compute_pow(hist_df$theta_hat, hist_df$se)
      z_hist   <- hist_df$theta_hat / hist_df$se
      R_v      <- as.integer(abs(z_hist) > stats::qnorm(0.975))
      ep       <- fit_eppm(R_v, pow_v)

      n_new    <- max(1L, ceiling(0.20 * nrow(hist_df)))
      idx_new  <- seq(nrow(hist_df) - n_new + 1L, nrow(hist_df))
      mix_fit  <- fit_mixture_weights(
        hist_df$theta_hat[idx_new], hist_df$se[idx_new], map_fit, input$sigma_ref
      )
      eta_val <- if (input$eta_manual > 0) input$eta_manual else mix_fit$eta

      g_params <- list(
        eta = eta_val, mu_map = map_fit$mu_h, tau_map = map_fit$tau_h,
        sigma_ref = input$sigma_ref
      )

      theta_grid <- seq(-0.1, max(1.5, map_fit$mu_h + 3 * map_fit$tau_h), length.out = 400)
      dens       <- dg_mixture(theta_grid, g_params)
      dens_map   <- stats::dnorm(theta_grid, map_fit$mu_h, map_fit$tau_h)
      dens_ref   <- dgref(theta_grid, input$sigma_ref)

      plotly::plot_ly() |>
        plotly::add_lines(x = theta_grid, y = dens,
                           name = "g(θ) mixture",
                           line = list(color = "#6366f1", width = 2.5)) |>
        plotly::add_lines(x = theta_grid, y = eta_val * dens_map,
                           name = "η · g_MAP",
                           line = list(color = "#10b981", width = 1.5, dash = "dash")) |>
        plotly::add_lines(x = theta_grid, y = (1 - eta_val) * dens_ref,
                           name = "(1-η) · g_ref",
                           line = list(color = "#f59e0b", width = 1.5, dash = "dot")) |>
        plotly::layout(
          title      = list(text = "Effect Prior g(θ)", font = list(size = 13)),
          xaxis      = list(title = "θ (effect size)", gridcolor = "#334155"),
          yaxis      = list(title = "Density",              gridcolor = "#334155"),
          legend     = list(orientation = "h", y = -0.2),
          paper_bgcolor = "#0f1117", plot_bgcolor = "#1e293b",
          font       = list(color = "#e2e8f0")
        )
    }, error = function(e) {
      plotly::plot_ly() |> plotly::layout(title = paste("Error:", conditionMessage(e)))
    })
  })

  output$mu_map_display <- shiny::renderUI({
    hist_df <- rv_hist_effects()
    if (is.null(hist_df) || nrow(hist_df) < 2L) return(NULL)
    tryCatch({
      mp <- fit_map_prior(hist_df$theta_hat, hist_df$se)
      shiny::div(class = "text-center",
        shiny::tags$div(class = "text-primary fw-bold", sprintf("%.3f", mp$mu_h)),
        shiny::tags$div(class = "text-muted small", "μ_MAP"))
    }, error = function(e) NULL)
  })
  output$tau_map_display <- shiny::renderUI({
    hist_df <- rv_hist_effects()
    if (is.null(hist_df) || nrow(hist_df) < 2L) return(NULL)
    tryCatch({
      mp <- fit_map_prior(hist_df$theta_hat, hist_df$se)
      shiny::div(class = "text-center",
        shiny::tags$div(class = "text-primary fw-bold", sprintf("%.3f", mp$tau_h)),
        shiny::tags$div(class = "text-muted small", "τ_MAP"))
    }, error = function(e) NULL)
  })
  output$eta_display <- shiny::renderUI({
    hist_df <- rv_hist_effects()
    if (is.null(hist_df) || nrow(hist_df) < 2L) return(NULL)
    eta_val <- if (input$eta_manual > 0) input$eta_manual else {
      tryCatch({
        map_fit <- fit_map_prior(hist_df$theta_hat, hist_df$se)
        n_new   <- max(1L, ceiling(0.20 * nrow(hist_df)))
        idx_new <- seq(nrow(hist_df) - n_new + 1L, nrow(hist_df))
        mf      <- fit_mixture_weights(hist_df$theta_hat[idx_new],
                                        hist_df$se[idx_new], map_fit, input$sigma_ref)
        mf$eta
      }, error = function(e) NA_real_)
    }
    shiny::div(class = "text-center",
      shiny::tags$div(class = "text-primary fw-bold",
                       if (is.na(eta_val)) "—" else sprintf("%.3f", eta_val)),
      shiny::tags$div(class = "text-muted small", "η"))
  })


  # =========================================================================
  # Loss & cost panel outputs
  # =========================================================================
  output$w_FP_display <- shiny::renderUI({
    shiny::tags$div(
      class = "d-flex justify-content-between border-top pt-2 mt-2",
      shiny::tags$span(class = "text-muted small", "w_FP = 1/(r + κ_FP):"),
      shiny::tags$span(class = "text-primary small fw-bold",
                        sprintf("%.4f", 1 / (input$r_discount + input$kappa_FP)))
    )
  })
  output$w_FN_display <- shiny::renderUI({
    shiny::tags$div(
      class = "d-flex justify-content-between",
      shiny::tags$span(class = "text-muted small", "w_FN = 1/(r + κ_FN):"),
      shiny::tags$span(class = "text-primary small fw-bold",
                        sprintf("%.4f", 1 / (input$r_discount + input$kappa_FN)))
    )
  })

  output$loss_at_zero_display <- shiny::renderUI({
    h0c <- max(1e-6, input$harm_rate)
    shiny::tags$div(
      class = "border-top pt-2 mt-2",
      shiny::tags$span(class = "text-muted small", "h(0) + c = "),
      shiny::tags$span(class = "text-warning small fw-bold",
                        sprintf("%.4f", h0c)),
      shiny::tags$span(class = "text-muted small ms-2",
                        if (h0c <= 0) " [⚠ Must be > 0]" else " [✓ OK]")
    )
  })

  output$loss_fn_plot <- plotly::renderPlotly({
    tryCatch({
      r_val    <- input$r_discount
      kFP      <- input$kappa_FP
      kFN      <- input$kappa_FN
      hr       <- max(1e-6, input$harm_rate)
      SD_sc    <- input$SD_scale
      du_sc    <- input$du_dscale
      dur      <- input$duration_cap

      w_FP <- 1 / (r_val + kFP)
      w_FN <- 1 / (r_val + kFN)

      t_seq  <- seq(0, dur - 1)
      disc   <- sum((1 + r_val)^(-t_seq))
      b_per_unit <- SD_sc * du_sc * disc

      benefit_fn <- function(theta) theta * b_per_unit
      # loss_fn(benefit_fn, r, kappa_FP, kappa_FN, h, c=0, lambda=1)
      # c=0 so lambda cancels; kappa_FP/kFN set rho_kappa internally
      lf <- loss_fn(benefit_fn = benefit_fn, r = r_val,
                    kappa_FP = kFP, kappa_FN = kFN,
                    h = hr, c = 0, lambda = 1)

      theta_grid <- seq(0, 2, length.out = 300)
      ell_vals   <- lf(theta_grid)

      plotly::plot_ly(
        x = theta_grid, y = ell_vals,
        type = "scatter", mode = "lines",
        line = list(color = "#ef4444", width = 2),
        name = "ℓ(θ)"
      ) |>
      plotly::add_segments(
        x = 0, xend = max(theta_grid), y = 0, yend = 0,
        line = list(color = "#94a3b8", dash = "dash", width = 1),
        showlegend = FALSE
      ) |>
      plotly::layout(
        title  = list(text = "Normalised Loss ℓ(θ)", font = list(size = 13)),
        xaxis  = list(title = "θ (effect size)", gridcolor = "#334155"),
        yaxis  = list(title = "ℓ(θ) [normalised]", gridcolor = "#334155"),
        paper_bgcolor = "#0f1117", plot_bgcolor = "#1e293b",
        font   = list(color = "#e2e8f0")
      )
    }, error = function(e) {
      plotly::plot_ly() |>
        plotly::layout(title = paste("Error:", conditionMessage(e)))
    })
  })


  # =========================================================================
  # Results panel outputs
  # =========================================================================
  output$progress_text <- shiny::renderUI({
    if (is.null(rv_result())) {
      shiny::tags$p(class = "text-muted small mt-2",
                     "Click 'Compute FWAS Threshold' to run the pipeline.")
    } else {
      res <- rv_result()
      shiny::tags$p(class = "text-success small mt-2",
                     shiny::icon("circle-check"),
                     sprintf(" Computed. %d warning(s).", length(res$warnings)))
    }
  })

  output$alpha_robust_display <- shiny::renderUI({
    res <- rv_result()
    if (is.null(res)) return(shiny::div(class = "text-center text-muted", "—"))
    alpha_v <- res$alpha_robust
    if (is.na(alpha_v)) return(shiny::div(class = "text-center text-muted small",
                                            "MC not run (B_mc = 0)"))
    cls <- if (alpha_v < 0.05) "text-success" else if (alpha_v > 0.05) "text-warning" else "text-info"
    shiny::div(class = "text-center py-2",
      shiny::tags$div(class = paste("fw-bold", cls), style = "font-size:2.5rem;",
                       sprintf("%.5f", alpha_v)),
      shiny::tags$div(class = "text-muted small", "α_robust (2.5th pctile of MC)")
    )
  })

  output$alpha_point_display <- shiny::renderUI({
    res <- rv_result()
    if (is.null(res)) return(NULL)
    alpha_v <- res$alpha_point
    if (is.na(alpha_v)) return(shiny::div(class = "text-muted small", "α_point: NA"))
    shiny::div(class = "text-center",
      shiny::tags$span(class = "text-secondary small", "α_point: "),
      shiny::tags$span(class = "text-primary fw-bold", sprintf("%.5f", alpha_v)),
      shiny::tags$span(class = "text-secondary small ms-2",
                        sprintf("(z* = %.4f)", if (is.na(res$zstar)) NA else res$zstar))
    )
  })

  output$results_table <- DT::renderDataTable({
    res <- rv_result()
    if (is.null(res)) return(NULL)

    alpha_v     <- if (!is.na(res$alpha_robust)) res$alpha_robust else res$alpha_point
    comparison  <- if (!is.na(alpha_v)) {
      if (alpha_v < 0.05) "More stringent than 0.05" else
      if (alpha_v > 0.05) "Less stringent than 0.05" else "Equal to 0.05"
    } else "—"

    df <- data.frame(
      Parameter = c("alpha_robust", "alpha_point", "alpha_nominal",
                    "z*", "nu (sqrt(n)*F)",
                    "F (combined)", "F_DAG", "F_CR",
                    "pi_hat", "eta",
                    "n", "Comparison"),
      Value     = c(
        sprintf("%.6f", if (is.na(res$alpha_robust)) NA else res$alpha_robust),
        sprintf("%.6f", if (is.na(res$alpha_point))  NA else res$alpha_point),
        "0.050000",
        sprintf("%.4f",  if (is.na(res$zstar)) NA else res$zstar),
        sprintf("%.4f",  res$nu),
        sprintf("%.4f",  res$F),
        sprintf("%.4f",  res$F_DAG),
        sprintf("%.4f",  res$F_CR),
        sprintf("%.5f",  res$pi_hat),
        sprintf("%.4f",  res$eta),
        as.character(res$inputs$n),
        comparison
      ),
      stringsAsFactors = FALSE
    )

    DT::datatable(
      df,
      options  = list(pageLength = 15, dom = "t", scrollX = TRUE),
      rownames = FALSE,
      class    = "table table-sm table-dark"
    )
  })

  output$lambda_plot <- plotly::renderPlotly({
    res <- rv_result()
    if (is.null(res) || is.null(res$lambda_profile) || nrow(res$lambda_profile) == 0L)
      return(plotly::plot_ly() |> plotly::layout(title = "Run pipeline to see Lambda(z)"))

    lp     <- res$lambda_profile
    K_val  <- unique(lp$K)[1L]
    zstar  <- res$zstar

    p <- plotly::plot_ly() |>
      plotly::add_lines(
        data = lp, x = ~z, y = ~Lambda,
        name = "Λ(z)",
        line = list(color = "#6366f1", width = 2)
      ) |>
      plotly::add_lines(
        data = lp, x = ~z, y = ~K,
        name = sprintf("K = %.4g", K_val),
        line = list(color = "#f59e0b", dash = "dash", width = 1.5)
      )

    if (!is.na(zstar)) {
      p <- p |>
        plotly::add_segments(
          x = zstar, xend = zstar, y = min(lp$Lambda, na.rm = TRUE),
          yend = K_val,
          line = list(color = "#ef4444", dash = "dot", width = 1.5),
          name = sprintf("z* = %.4f", zstar),
          showlegend = TRUE
        ) |>
        plotly::add_markers(
          x = zstar, y = K_val,
          marker = list(color = "#ef4444", size = 8),
          name = "z* solution", showlegend = FALSE
        )
    }

    p |> plotly::layout(
      title  = list(text = "Λ(z) Field Equation Profile", font = list(size = 13)),
      xaxis  = list(title = "z (standardised threshold)", gridcolor = "#334155"),
      yaxis  = list(title = "Λ(z)", gridcolor = "#334155"),
      legend = list(orientation = "h", y = -0.2),
      paper_bgcolor = "#0f1117", plot_bgcolor = "#1e293b",
      font   = list(color = "#e2e8f0")
    )
  })

  output$mc_distribution <- plotly::renderPlotly({
    res <- rv_result()
    if (is.null(res) || is.null(res$robust_mc) || length(res$robust_mc$alphas) == 0L)
      return(plotly::plot_ly() |>
               plotly::layout(title = "MC not run (set B_mc > 0)"))

    alphas <- res$robust_mc$alphas

    plotly::plot_ly(
      x    = alphas,
      type = "histogram",
      nbinsx = 50,
      marker = list(color = "#6366f1", line = list(color = "white", width = 0.3)),
      name = "α*(ω_b)"
    ) |>
    plotly::add_segments(
      x = res$alpha_robust, xend = res$alpha_robust,
      y = 0, yend = Inf,
      line = list(color = "#ef4444", dash = "dash", width = 2),
      name = sprintf("α_robust = %.5f", res$alpha_robust)
    ) |>
    plotly::layout(
      title  = list(text = "MC Distribution of α*(ω_b)", font = list(size = 13)),
      xaxis  = list(title = "α*", gridcolor = "#334155"),
      yaxis  = list(title = "Count",  gridcolor = "#334155"),
      paper_bgcolor = "#0f1117", plot_bgcolor = "#1e293b",
      font   = list(color = "#e2e8f0"),
      legend = list(orientation = "h", y = -0.2)
    )
  })

  output$diagnostics_text <- shiny::renderUI({
    res <- rv_result()
    if (is.null(res)) return(shiny::tags$span(class = "text-muted", "Run pipeline first."))
    diag <- tryCatch(
      fwas_diagnostics(res, print = FALSE)$report,
      error = function(e) paste("Diagnostics failed:", conditionMessage(e))
    )
    shiny::HTML(paste(
      gsub("\n", "<br/>", gsub("<", "&lt;", gsub(">", "&gt;", diag)))
    ))
  })


  # =========================================================================
  # Download handler
  # =========================================================================
  output$download_report <- shiny::downloadHandler(
    filename = function() {
      paste0("fwas_report_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      res <- rv_result()
      if (is.null(res)) {
        utils::write.csv(data.frame(message = "No result available."), file, row.names = FALSE)
        return()
      }
      df <- data.frame(
        parameter          = c("alpha_robust", "alpha_point", "alpha_nominal",
                               "zstar", "nu", "F", "F_DAG", "F_CR", "pi_hat", "eta", "n"),
        value              = c(res$alpha_robust, res$alpha_point, 0.05,
                               res$zstar, res$nu, res$F, res$F_DAG, res$F_CR,
                               res$pi_hat, res$eta, res$inputs$n),
        stringsAsFactors   = FALSE
      )
      if (!is.null(res$robust_mc)) {
        mc_df <- data.frame(
          parameter = c("mc_B_final", "mc_n_valid", "mc_rel_se", "mc_converged"),
          value     = c(res$robust_mc$B_final, res$robust_mc$n_valid,
                        res$robust_mc$rel_se,  as.integer(res$robust_mc$converged))
        )
        df <- rbind(df, mc_df)
      }
      utils::write.csv(df, file, row.names = FALSE)
    }
  )

}
