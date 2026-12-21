# Quick and dirty seasonal factors for stationary multiplicative demand.
# Seasonal position average / overall average, using complete cycles.
quick_seasonal_factors <- function(y, m) {
  if (!is.numeric(y) || any(!is.finite(y)) || any(y < 0))
    stop("Demand must contain finite, non-negative values.")
  if (length(m) != 1L || !is.finite(m) || m < 2 || m != floor(m))
    stop("Season length must be a whole number of at least 2.")
  cycles <- floor(length(y) / m)
  if (cycles < 1L) stop("At least one complete seasonal cycle is required.")
  complete <- y[seq_len(cycles * m)]
  level <- mean(complete)
  if (level <= 0) stop("Average demand must be positive.")
  position_mean <- rowMeans(matrix(complete, nrow = m))
  list(level = level, position_mean = position_mean,
       factors = position_mean / level, cycles = cycles)
}

quick_seasonal_fit <- function(y, m, horizon = 4, manual_factors = NULL,
                               manual_level = NULL) {
  if (length(horizon) != 1L || !is.finite(horizon) || horizon < 1 ||
      horizon > 120 || horizon != floor(horizon))
    stop("Forecast horizon must be a whole number from 1 to 120.")
  fit <- quick_seasonal_factors(y, m)
  if (length(y) < 2 * m) stop("At least two complete cycles are needed to evaluate forecast errors.")
  if (!is.null(manual_factors)) {
    if (length(manual_factors) != m || any(!is.finite(manual_factors)) ||
        any(manual_factors < 0) || mean(manual_factors) <= 0)
      stop("Enter one non-negative seasonal factor per position; their mean must be positive.")
    if (length(manual_level) != 1L || !is.finite(manual_level) || manual_level <= 0)
      stop("Enter a positive base demand level.")
    fit$factors <- manual_factors / mean(manual_factors)
    fit$level <- manual_level
  }
  # Evaluate forecasts only after the first cycle. Automatic historical
  # forecasts use complete cycles available before each predicted period.
  n <- length(y)
  fitted <- rep(NA_real_, n)
  for (k in seq.int(m + 1L, n)) {
    pos <- (k - 1L) %% m + 1L
    if (is.null(manual_factors)) {
      previous <- y[seq_len(floor((k - 1L) / m) * m)]
      if (mean(previous) > 0) {
        old <- quick_seasonal_factors(previous, m)
        fitted[k] <- old$level * old$factors[pos]
      }
    } else {
      fitted[k] <- fit$level * fit$factors[pos]
    }
  }
  future_periods <- n + seq_len(horizon)
  future <- fit$level * fit$factors[(future_periods - 1L) %% m + 1L]
  valid <- is.finite(fitted)
  nonzero <- valid & y != 0
  err <- y[valid] - fitted[valid]
  metrics <- c(MAD = if (any(valid)) mean(abs(err)) else NA_real_,
               MSE = if (any(valid)) mean(err^2) else NA_real_,
               MAPE = if (any(nonzero)) mean(abs((y[nonzero] - fitted[nonzero]) / y[nonzero])) * 100 else NA_real_)
  c(fit, list(fitted = fitted, future = future, metrics = metrics,
              n_used = sum(valid), n_used_mape = sum(nonzero)))
}

quick_seasonal_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::h4("Quick and Dirty Seasonal Factors"),
      shiny::numericInput(ns("m"), "Seasonal period (e.g. 4 quarterly, 12 monthly)",
                          value = 4, min = 2, step = 1),
      shiny::numericInput(ns("h"), "Forecast horizon", value = 4, min = 1, max = 120, step = 1),
      shiny::radioButtons(ns("mode"), "Seasonal factors",
                          choices = c("Estimate from data" = "auto", "Manual" = "manual")),
      shiny::conditionalPanel(
        condition = sprintf("input['%s'] == 'manual'", ns("mode")),
        shiny::numericInput(ns("level"), "Base demand level", value = 100, min = 0.01),
        shiny::textInput(ns("factors"), "Factors in seasonal order (comma separated)",
                         value = "0.8, 1.0, 1.2, 1.0"),
        shiny::helpText("Factors are normalized to have a mean of 1.")
      ),
      shiny::helpText("Choose the demand series above. The method assumes a stationary level and repeating multiplicative seasonality; complete cycles estimate the factors.")
    ),
    shiny::mainPanel(
      shiny::uiOutput(ns("summary")),
      shiny::h4("Seasonal Factors"), shiny::tableOutput(ns("factors_table")),
      shiny::h4("Error Metrics"), shiny::tableOutput(ns("metrics")),
      shiny::plotOutput(ns("plot"), height = "340px"),
      shiny::h4("Future Forecasts"), shiny::tableOutput(ns("future")),
      shiny::h4("Historical Forecasts"), shiny::tableOutput(ns("detail"))
    )
  )
}

quick_seasonal_server <- function(id, selected_series) {
  shiny::moduleServer(id, function(input, output, session) {
    result <- shiny::reactive({
      tryCatch({
        y <- selected_series()
        manual <- identical(input$mode, "manual")
        factors <- if (manual) suppressWarnings(as.numeric(strsplit(trimws(input$factors),
                                                    "[,;[:space:]]+")[[1]])) else NULL
        fit <- quick_seasonal_fit(y, input$m, input$h, factors,
                                 if (manual) input$level else NULL)
        list(ok = TRUE, fit = fit, y = y, m = input$m, manual = manual)
      }, error = function(e) {
        msg <- conditionMessage(e)
        list(ok = FALSE, message = if (nzchar(msg)) msg else "Upload data and select a numeric column.")
      })
    })
    ready <- shiny::reactive({
      r <- result()
      shiny::req(r$ok)
      r
    })
    output$summary <- shiny::renderUI({
      r <- result()
      if (!r$ok) return(shiny::div(class = "alert alert-warning", r$message))
      shiny::tagList(
        shiny::h4(sprintf("Next-period forecast: %.2f", r$fit$future[1])),
        shiny::tags$p(sprintf("Base demand: %.2f. Complete historical cycles: %d.",
                              r$fit$level, r$fit$cycles)),
        shiny::tags$p(if (r$manual) "Historical errors use the entered level and factors."
                      else "Historical errors use only complete cycles available before each forecast."),
        shiny::tags$p(sprintf("MAPE uses %d of %d evaluated periods; zero actual demand is excluded.",
                              r$fit$n_used_mape, r$fit$n_used))
      )
    })
    output$factors_table <- shiny::renderTable({
      r <- ready()
      data.frame(Position = seq_len(r$m), Historical_mean = r$fit$position_mean,
                 Factor = r$fit$factors, Forecast = r$fit$level * r$fit$factors)
    }, digits = 4)
    output$metrics <- shiny::renderTable({
      r <- ready()
      data.frame(Metric = c("MAD", "MSE", "MAPE (%)", "Periods used"),
                 Value = c(unname(r$fit$metrics), r$fit$n_used))
    }, digits = 4, na = "N/A")
    output$future <- shiny::renderTable({
      r <- ready()
      data.frame(Period = length(r$y) + seq_along(r$fit$future),
                 Forecast = r$fit$future)
    }, digits = 2)
    output$detail <- shiny::renderTable({
      r <- ready()
      data.frame(Period = seq_along(r$y), Demand = r$y, Forecast = r$fit$fitted,
                 Error = r$y - r$fit$fitted)
    }, digits = 2, na = "-")
    output$plot <- shiny::renderPlot({
      r <- ready()
      n <- length(r$y)
      future_period <- n + seq_along(r$fit$future)
      ylim <- range(c(r$y, r$fit$fitted, r$fit$future), finite = TRUE)
      plot(seq_len(n), r$y, type = "o", col = "black", pch = 16,
           xlim = c(1, max(future_period)), ylim = ylim,
           xlab = "Period", ylab = "Demand", main = "Actual and seasonal forecast")
      lines(seq_len(n), r$fit$fitted, col = "steelblue", type = "o", pch = 1)
      lines(c(n, future_period), c(r$y[n], r$fit$future), col = "firebrick",
            type = "o", pch = 17, lty = 2)
      legend("topleft", c("Actual", "Historical forecast", "Future forecast"),
             col = c("black", "steelblue", "firebrick"), lty = c(1, 1, 2),
             pch = c(16, 1, 17), bty = "n")
    })
  })
}
