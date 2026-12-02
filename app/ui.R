# FWAS Studio — UI Definition
# Multi-page Shiny app with bslib dark theme.

library(shiny)
library(bslib)
library(shinyWidgets)
library(DT)
library(plotly)

# ---------------------------------------------------------------------------
# Custom theme
# ---------------------------------------------------------------------------
fwas_theme <- bslib::bs_theme(
  version    = 5,
  bg         = "#0f1117",
  fg         = "#e2e8f0",
  primary    = "#6366f1",
  secondary  = "#475569",
  success    = "#10b981",
  danger     = "#ef4444",
  warning    = "#f59e0b",
  info       = "#38bdf8",
  base_font  = bslib::font_google("Inter"),
  code_font  = bslib::font_google("JetBrains Mono"),
  font_scale = 0.9
)

# ---------------------------------------------------------------------------
# Helper: styled card wrapper
# ---------------------------------------------------------------------------
fcard <- function(..., title = NULL, fill = TRUE) {
  bslib::card(
    full_screen = FALSE,
    fill = fill,
    if (!is.null(title))
      bslib::card_header(
        class = "bg-dark border-bottom border-secondary",
        shiny::tags$span(class = "fw-semibold text-light", title)
      ),
    bslib::card_body(
      class = "p-3",
      ...
    )
  )
}

# ---------------------------------------------------------------------------
# Validation icon helper (rendered on client via uiOutput)
# ---------------------------------------------------------------------------
icon_ok  <- shiny::tags$span(class = "text-success ms-1", "✓")
icon_err <- shiny::tags$span(class = "text-danger ms-1", "✗")

# ===========================================================================
# Panel 1: Study Setup
# ===========================================================================
panel_study_setup <- bslib::nav_panel(
  title = shiny::tags$span(shiny::icon("flask"), " Study Setup"),
  value = "study_setup",

  bslib::layout_columns(
    col_widths = c(4, 4, 4),

    # --- Sample & endpoint ---
    fcard(title = "Sample & Endpoint",
      shinyWidgets::numericRangeInput(
        "n_range", "Sample size n",
        value = c(100, 1000), min = 2, max = 1e7, separator = " to "
      ),
      shiny::helpText("Enter exact n (use same value for both bounds) or a range."),
      shiny::numericInput("n_exact", "Exact n (used if same in both fields):",
                           value = 200, min = 2),
      shiny::hr(),
      shiny::selectInput("endpoint_type", "Endpoint type",
                          choices = c("Continuous" = "continuous",
                                      "Survival / time-to-event" = "survival"),
                          selected = "continuous"),
      shiny::conditionalPanel(
        "input.endpoint_type == 'survival'",
        shiny::helpText(shiny::tags$span(class = "text-warning",
          shiny::icon("triangle-exclamation"),
          " Discrete endpoint: Type I error control is ≤ α* (conservative)."))
      ),
      shiny::hr(),
      shiny::numericInput("sigma_ref", "g_ref scale (σ_ref)",
                           value = 0.30, min = 0.01, max = 2, step = 0.01),
      shiny::helpText("0.30 for standardised mean difference; 0.35 for log-RR; 0.10 for GWAS log-OR.")
    ),

    # --- DAG fidelity ---
    fcard(title = "Causal DAG & Fidelity",
      shiny::numericInput("R_M", "Measurement reliability R_M",
                           value = 0.90, min = 0.01, max = 1, step = 0.01),
      shiny::helpText("Composite reliability of the outcome measure (omega, ICC, etc.)."),
      shiny::hr(),
      shiny::textInput("source_node", "Exposure node name", value = "T_star"),
      shiny::textInput("target_node", "Outcome node name",  value = "T"),
      shiny::hr(),
      shiny::tags$label("Path coefficients (beta_edges)"),
      shiny::helpText("Enter one per line: 'from|to = beta'  e.g.  T_star|T = 0.70"),
      shiny::tags$textarea(
        id    = "beta_edges_text",
        class = "form-control font-monospace bg-dark text-light border-secondary",
        rows  = 5,
        placeholder = "T_star|T = 0.70\nT_star|M = 0.80\nM|T = 0.60",
        style = "font-size:0.85rem;"
      ),
      shiny::uiOutput("beta_edges_status")
    ),

    # --- Mode ---
    fcard(title = "Analysis Mode",
      shiny::radioButtons("analysis_mode", "FWAS mode",
                           choices = c("Clinical Trial (RCT)" = "rct",
                                       "GWAS (Genomics)" = "gwas"),
                           selected = "rct"),
      shiny::conditionalPanel(
        "input.analysis_mode == 'gwas'",
        shiny::hr(),
        shiny::tags$h6("GWAS parameters", class = "text-info"),
        shiny::numericInput("gwas_pi", "Prior plausibility per SNP (π_GWAS)",
                             value = 1e-4, min = 1e-8, max = 0.5, step = NA),
        shiny::numericInput("gwas_sigma_ref", "g_ref scale (log-OR)",
                             value = 0.10, min = 0.01, max = 1, step = 0.01),
        shiny::numericInput("gwas_ld_r2", "LD r² (typed vs causal SNP)",
                             value = 1, min = 0.01, max = 1, step = 0.01),
        shiny::numericInput("gwas_n_snps", "Number of SNPs (context only)",
                             value = 1e6, min = 1)
      ),
      shiny::hr(),
      shiny::numericInput("B_mc", "MC draws B (0 = point estimate only)",
                           value = 0, min = 0, max = 50000, step = 100),
      shiny::helpText("Set B ≥ 500 for robust MC threshold. Larger B = slower but more precise."),
      shiny::hr(),
      shiny::checkboxInput("verbose_mc", "Verbose MC progress", value = FALSE)
    )
  )
)


# ===========================================================================
# Panel 2: Prior Calibration
# ===========================================================================
panel_prior_calib <- bslib::nav_panel(
  title = shiny::tags$span(shiny::icon("chart-bar"), " Prior Calibration"),
  value = "prior_calib",

  bslib::layout_columns(
    col_widths = c(5, 7),

    bslib::layout_columns(
      col_widths = 12,

      fcard(title = "Historical Effects (MAP Prior)",
        shiny::tags$p("Upload a CSV with columns: ", shiny::tags$code("theta_hat"), ", ",
                       shiny::tags$code("se"), "."),
        shiny::fileInput("hist_effects_file", NULL,
                          accept = ".csv", buttonLabel = "Browse CSV",
                          placeholder = "No file selected"),
        shiny::uiOutput("hist_effects_status"),
        shiny::hr(),
        shiny::tags$p(class = "text-muted small",
                       "Or enter inline (comma-separated pairs theta_hat,se, one per line):"),
        shiny::tags$textarea(
          id    = "hist_effects_inline",
          class = "form-control font-monospace bg-dark text-light border-secondary",
          rows  = 5,
          placeholder = "0.35, 0.12\n0.42, 0.15\n0.28, 0.11\n0.50, 0.18\n0.31, 0.10",
          style = "font-size:0.85rem;"
        ),
        shiny::helpText("If a file is uploaded, it takes precedence over inline data.")
      ),

      fcard(title = "Replication Data (EPPM)",
        shiny::tags$p("Optional. Upload CSV with: ",
                       shiny::tags$code("success"), " (0/1), ",
                       shiny::tags$code("se"), "."),
        shiny::fileInput("replic_data_file", NULL,
                          accept = ".csv", buttonLabel = "Browse CSV",
                          placeholder = "No file selected (uses historical data as fallback)"),
        shiny::uiOutput("replic_data_status"),
        shiny::hr(),
        shiny::tags$p(class = "text-muted small",
                       "Evidence dimensions (optional, 6 columns X1–X6):"),
        shiny::fileInput("evidence_file", NULL,
                          accept = ".csv", buttonLabel = "Browse CSV",
                          placeholder = "No evidence file")
      )
    ),

    fcard(title = "Fitted Prior Distribution",
      shiny::uiOutput("pi_hat_display"),
      shiny::hr(),
      plotly::plotlyOutput("eppm_plot", height = "280px"),
      shiny::hr(),
      shiny::tags$h6("MAP Prior Fit", class = "text-secondary mt-2"),
      shiny::uiOutput("map_prior_summary")
    )
  )
)


# ===========================================================================
# Panel 3: Effect Distribution
# ===========================================================================
panel_effect_dist <- bslib::nav_panel(
  title = shiny::tags$span(shiny::icon("sliders"), " Effect Distribution"),
  value = "effect_dist",

  bslib::layout_columns(
    col_widths = c(4, 8),

    bslib::layout_columns(
      col_widths = 12,

      fcard(title = "Mixture Weight η",
        shiny::tags$p("g(θ) = η·g_MAP(θ) + (1−η)·g_ref(θ)"),
        shiny::sliderInput("eta_manual", "Manual η override (0 = use fitted)",
                            min = 0, max = 1, value = 0, step = 0.01),
        shiny::helpText("0 = use MLE from mixture fitting; > 0 overrides the fit.")
      ),

      fcard(title = "Pilot Study Update",
        shiny::checkboxInput("use_pilot", "Apply pilot study update", value = FALSE),
        shiny::conditionalPanel(
          "input.use_pilot == true",
          shiny::numericInput("pilot_theta_hat", "Pilot θ̂",
                               value = 0.3, step = 0.01),
          shiny::numericInput("pilot_se", "Pilot SE", value = 0.15, min = 0.001)
        )
      )
    ),

    fcard(title = "g(θ) Prior Density",
      plotly::plotlyOutput("g_density_plot", height = "380px"),
      shiny::hr(),
      bslib::layout_columns(
        col_widths = c(4, 4, 4),
        shiny::uiOutput("mu_map_display"),
        shiny::uiOutput("tau_map_display"),
        shiny::uiOutput("eta_display")
      )
    )
  )
)


# ===========================================================================
# Panel 4: Loss & Cost
# ===========================================================================
panel_loss_cost <- bslib::nav_panel(
  title = shiny::tags$span(shiny::icon("scale-balanced"), " Loss & Cost"),
  value = "loss_cost",

  bslib::layout_columns(
    col_widths = c(4, 4, 4),

    fcard(title = "Error Rates & Discount",
      shiny::numericInput("r_discount", "Discount rate r",
                           value = 0.03, min = 0, max = 0.5, step = 0.005),
      shiny::helpText("Annual discount rate (e.g. 0.03 = 3%). Also used in QALE calculation."),
      shiny::hr(),
      shiny::numericInput("kappa_FP", "κ_FP (FP reversal rate)",
                           value = 0.10, min = 1e-4, max = 10, step = 0.01),
      shiny::helpText("Rate at which a false-positive recommendation is reversed."),
      shiny::numericInput("kappa_FN", "κ_FN (FN correction rate)",
                           value = 0.20, min = 1e-4, max = 10, step = 0.01),
      shiny::helpText("Rate at which a false-negative recommendation is corrected."),
      shiny::hr(),
      shiny::uiOutput("w_FP_display"),
      shiny::uiOutput("w_FN_display")
    ),

    fcard(title = "Harm & Cost",
      shiny::numericInput("harm_rate", "Harm rate h(0)",
                           value = 0.05, min = 0, max = 10, step = 0.005),
      shiny::helpText("Expected harm per person at null effect (e.g. side-effect probability)."),
      shiny::numericInput("SD_scale", "Outcome SD (natural scale)",
                           value = 1.0, min = 0.001, step = 0.1),
      shiny::helpText("SD of the outcome on its natural scale (for continuous endpoints)."),
      shiny::numericInput("du_dscale", "du/d(scale) [utility per SD]",
                           value = 0.05, min = 0, max = 1, step = 0.005),
      shiny::helpText("Change in utility per one-SD improvement."),
      shiny::hr(),
      shiny::numericInput("duration_cap", "Max treatment duration (years)",
                           value = 10, min = 1, max = 100, step = 1)
    ),

    fcard(title = "QALE Table",
      shiny::tags$p("Upload a CSV with columns: ",
                     shiny::tags$code("age"), ", ",
                     shiny::tags$code("QALE"), ", ",
                     shiny::tags$code("u"), "."),
      shiny::tags$p(class = "text-muted small",
                     "Optional columns: ", shiny::tags$code("S"), " (cumulative survival), ",
                     shiny::tags$code("LE"), " (undiscounted LE, required if QALE_discounted = TRUE)."),
      shiny::fileInput("qale_file", NULL,
                        accept = ".csv", buttonLabel = "Browse CSV",
                        placeholder = "No QALE file (uses built-in defaults)"),
      shiny::uiOutput("qale_status"),
      shiny::checkboxInput("qale_discounted",
                            "QALE already incorporates discounting", value = FALSE),
      shiny::hr(),
      shiny::uiOutput("loss_at_zero_display")
    )
  ),

  shiny::br(),

  fcard(title = "ℓ(θ) Loss Function Preview",
    plotly::plotlyOutput("loss_fn_plot", height = "280px")
  )
)


# ===========================================================================
# Panel 5: Results
# ===========================================================================
panel_results <- bslib::nav_panel(
  title = shiny::tags$span(shiny::icon("bullseye"), " Results"),
  value = "results",

  bslib::layout_columns(
    col_widths = c(4, 8),

    # Left: controls + key numbers
    bslib::layout_columns(
      col_widths = 12,

      fcard(title = "Compute",
        shiny::actionButton(
          "run_fwas",
          label = shiny::tags$span(shiny::icon("bolt"), " Compute FWAS Threshold"),
          class = "btn-primary w-100 fw-semibold py-2"
        ),
        shiny::uiOutput("progress_text"),
        shiny::hr(),
        shiny::downloadButton("download_report", "Download Report (CSV)",
                               class = "btn-outline-secondary w-100")
      ),

      fcard(title = "FWAS Threshold",
        shiny::uiOutput("alpha_robust_display"),
        shiny::uiOutput("alpha_point_display"),
        shiny::hr(),
        DT::dataTableOutput("results_table")
      )
    ),

    # Right: plots + diagnostics
    bslib::layout_columns(
      col_widths = 12,

      fcard(title = "Λ(z) Profile",
        plotly::plotlyOutput("lambda_plot", height = "320px")
      ),

      fcard(title = "MC Distribution of α*(ω_b)",
        plotly::plotlyOutput("mc_distribution", height = "280px"),
        shiny::helpText("Only shown when B_mc > 0.")
      ),

      fcard(title = "Diagnostics",
        shiny::tags$pre(
          id    = "diagnostics_text",
          class = "bg-dark text-light p-2 rounded",
          style = "font-size:0.78rem; max-height:300px; overflow-y:auto;",
          shiny::uiOutput("diagnostics_text")
        )
      )
    )
  )
)


# ===========================================================================
# Main UI
# ===========================================================================
ui <- bslib::page_navbar(
  title = shiny::tags$span(
    class = "fw-bold text-white",
    shiny::icon("atom"), " FWAS Studio"
  ),
  theme  = fwas_theme,
  id     = "main_nav",
  bg     = "#0f1117",
  window_title = "FWAS Studio",
  fillable = TRUE,

  # Persistent header badge showing current alpha* once computed
  header = shiny::conditionalPanel(
    "output.has_result == 'true'",
    shiny::div(
      class = "d-flex align-items-center px-3 py-1",
      style = "background:#1e1b4b; border-bottom:1px solid #4338ca;",
      shiny::tags$span(class = "text-secondary me-2 small", "Current threshold:"),
      shiny::uiOutput("header_alpha_badge"),
      shiny::tags$span(class = "text-secondary mx-2 small", "vs"),
      shiny::tags$span(class = "badge bg-secondary", "0.05 conventional")
    )
  ),

  # Navigation panels
  panel_study_setup,
  panel_prior_calib,
  panel_effect_dist,
  panel_loss_cost,
  panel_results,

  # Footer
  footer = shiny::tags$div(
    class = "text-center text-muted small py-2",
    style = "background:#0f1117; border-top:1px solid #1e293b;",
    "FWAS Studio · Fidelity-Weighted Adaptive Stringency · ",
    shiny::tags$a(href = "https://github.com/fwas-pkg/fwas",
                   target = "_blank", class = "text-secondary",
                   "github.com/fwas-pkg/fwas")
  )
)
