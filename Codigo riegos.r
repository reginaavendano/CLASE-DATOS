#primero instalen esto en una hoja de rstudio antes de copiar el codigo

install.packages(c("shiny", "tidyquant", "tidyverse", "scales", "ggrepel"))

#luego ya cargan las librerias en la misma hoja y le ponen # a la linea anterior de install para que ya no lo corra 
library(shiny)
library(tidyquant)
library(tidyverse)
library(scales)
library(ggrepel)

#despues de haber hecho eso ya pueden pegar el codigo en la misma hoja y correr todo 

# --- UI Section ---
ui <- fluidPage(
  titlePanel("Portfolio Efficient Frontier & Optimization"),
  
  sidebarLayout(
    sidebarPanel(
      h4("1. Enter Assets"),
      helpText("Manually type exactly 5 stock tickers, separated by commas."),
      
      # CHANGED: Text Input for manual typing
      textInput(
        inputId = "ticker_input",
        label = "Enter 5 Tickers (e.g., AAPL, MSFT, GOOG, AMZN, TSLA):",
        value = "AMD, CNC, GIS, LMT, LRCX" # Default baseline
      ),
      
      # Validation message placeholder
      textOutput("ticker_validation"),
      
      hr(),
      
      h4("2. Portfolio Optimization"),
      helpText("Choose a target monthly expected return to get optimal weights."),
      
      # Input: Target Expected Return
      numericInput(
        inputId = "target_return",
        label = "Target Monthly Return (e.g., 0.02 for 2%):",
        value = 0.02,
        step = 0.001
      ),
      
      actionButton("update", "Update Analysis", class = "btn-primary")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Efficient Frontier Plot", 
                 br(),
                 plotOutput("frontierPlot", height = "600px")
        ),
        tabPanel("Optimal Weights", 
                 br(),
                 h4("Portfolio Weights for Target Return"),
                 tableOutput("weightsTable"),
                 p("These weights represent the Minimum Variance Portfolio that achieves your target expected return.")
        )
      )
    )
  )
)

# --- Server Section ---
server <- function(input, output, session) {
  
  # Reactive parsing of the text input
  current_tickers <- reactive({
    # Split string by comma, trim whitespace, and convert to uppercase
    raw_tickers <- unlist(strsplit(input$ticker_input, ","))
    clean_tickers <- str_to_upper(str_trim(raw_tickers))
    # Remove empty strings if user types trailing comma
    clean_tickers <- clean_tickers[clean_tickers != ""]
    return(clean_tickers)
  })
  
  # Validate that exactly 5 tickers are entered
  output$ticker_validation <- renderText({
    tickers <- current_tickers()
    if (length(tickers) != 5) {
      return(paste("⚠️ You have entered", length(tickers), "stocks. Please enter exactly 5."))
    } else {
      return(paste("✅ Selected:", paste(tickers, collapse = ", ")))
    }
  })
  
  # Reactive block to fetch data and perform calculations
  portfolio_data <- eventReactive(input$update, {
    tickers <- current_tickers()
    
    # Strict enforcement of 5 stocks
    if (length(tickers) != 5) {
      validate(need(FALSE, "Error: You must enter exactly 5 stock tickers."))
    }
    
    withProgress(message = 'Fetching data and calculating...', value = 0, {
      
      # 1. Setup Dates (Last 60 months)
      n_months <- 60
      end_date <- Sys.Date()
      start_date <- end_date %m-% months(n_months + 1)
      
      # 2. Fetch Data
      incProgress(0.2, detail = "Downloading stock prices...")
      # Wrap in tryCatch to handle invalid tickers gracefully
      prices <- tryCatch({
        tq_get(tickers, from = start_date, to = end_date, get = "stock.prices")
      }, error = function(e) {
        return(tibble())
      })
      
      if (nrow(prices) == 0) {
        validate(need(FALSE, "Could not fetch data. Please check spelling of your tickers."))
      }
      
      # 3. Calculate Monthly Returns
      incProgress(0.4, detail = "Processing returns...")
      monthly_returns <- prices %>%
        arrange(symbol, date) %>%
        group_by(symbol) %>%
        tq_transmute(select = adjusted, mutate_fun = periodReturn,
                     period = "monthly", type = "arithmetic",
                     col_rename = "monthly_return") %>%
        ungroup()
      
      # Check if we have enough data for all tickers
      counts <- monthly_returns %>% count(symbol)
      if (nrow(counts) < 5) {
        missing <- setdiff(tickers, counts$symbol)
        validate(need(FALSE, paste("Could not find data for:", paste(missing, collapse=", "))))
      }
      if (any(counts$n < n_months)) {
        bad_tickers <- counts %>% filter(n < n_months) %>% pull(symbol)
        validate(need(FALSE, paste("The following stocks do not have 60 months of history:", paste(bad_tickers, collapse=", "))))
      }
      
      # Slice to exactly the last 60 months per ticker
      monthly_returns <- monthly_returns %>%
        group_by(symbol) %>%
        slice_tail(n = n_months) %>%
        ungroup()
      
      # 4. Matrix Setup (Baseline Logic)
      incProgress(0.6, detail = "Computing Efficient Frontier...")
      
      # Pivot to Wide Format
      R_matrix <- monthly_returns %>%
        select(date, symbol, monthly_return) %>%
        pivot_wider(names_from = symbol, values_from = monthly_return) %>%
        select(-date) %>%
        drop_na() %>%
        as.matrix()
      
      stocks <- colnames(R_matrix)
      sigma <- var(R_matrix)
      sd_vec <- diag(sigma)^0.5
      E_vec <- colMeans(R_matrix)
      ones <- rep(1, length(E_vec))
      
      # 5. Matrix Algebra for Lagrangian Multipliers
      sigma_inv <- solve(sigma)
      
      a <- as.numeric(t(ones) %*% sigma_inv %*% ones)
      b <- as.numeric(t(ones) %*% sigma_inv %*% E_vec)
      c_val <- as.numeric(t(E_vec) %*% sigma_inv %*% E_vec)
      d <- a * c_val - (b^2)
      
      g <- (sigma_inv %*% (c_val * ones - b * E_vec)) / d
      h <- (sigma_inv %*% (a * E_vec - b * ones)) / d
      
      # 6. Generate Frontier Data
      er_range <- seq(min(E_vec) - 0.01, max(E_vec) + 0.01, length.out = 400)
      frontier_sd <- numeric(length(er_range))
      
      for (i in seq_along(er_range)) {
        target_er <- er_range[i]
        w_i <- g + h * target_er
        frontier_sd[i] <- (t(w_i) %*% sigma %*% w_i)^0.5
      }
      
      frontier_df <- tibble(S = frontier_sd, ER = er_range)
      assets_df <- tibble(symbol = stocks, sd = sd_vec, ER = E_vec)
      
      list(
        stocks = stocks,
        g = g,
        h = h,
        frontier_df = frontier_df,
        assets_df = assets_df,
        sigma = sigma,
        E_vec = E_vec
      )
    })
  })
  
  # --- Output: Efficient Frontier Plot ---
  output$frontierPlot <- renderPlot({
    data <- portfolio_data()
    
    target_ret <- input$target_return
    target_weights <- data$g + data$h * target_ret
    target_sd <- (t(target_weights) %*% data$sigma %*% target_weights)^0.5
    target_point <- tibble(S = target_sd, ER = target_ret, label = "Target Portfolio")
    
    ggplot() +
      geom_path(data = data$frontier_df, aes(x = S, y = ER), 
                color = "blue", linewidth = 1.5, alpha = 0.6) +
      geom_point(data = data$assets_df, aes(x = sd, y = ER), 
                 color = "grey30", size = 3) +
      geom_text_repel(data = data$assets_df, aes(x = sd, y = ER, label = symbol),
                      size = 4, color = "black", fontface = "bold") +
      geom_point(data = target_point, aes(x = S, y = ER), color = "red", size = 4) +
      geom_text_repel(data = target_point, aes(x = S, y = ER, label = label), 
                      color = "red", nudge_y = 0.005) +
      labs(title = paste("Efficient Frontier (Mean-Variance)"),
           subtitle = paste("Assets:", paste(data$stocks, collapse = ", ")),
           x = "Standard Deviation (Risk)",
           y = "Expected Monthly Return") +
      scale_x_continuous(labels = scales::percent_format(accuracy = 0.1)) +
      scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
      theme_minimal() +
      theme(plot.title = element_text(size = 16, face = "bold"))
  })
  
  # --- Output: Weights Table ---
  output$weightsTable <- renderTable({
    data <- portfolio_data()
    target_ret <- input$target_return
    
    weights <- data$g + data$h * target_ret
    
    tibble(
      Asset = data$stocks,
      Weight = as.numeric(weights)
    ) %>%
      mutate(Weight_Percent = scales::percent(Weight, accuracy = 0.01)) %>%
      select(Asset, Weight_Percent)
  })
}

shinyApp(ui = ui, server = server)



# INTENTO 2 

library(shiny)
library(tidyquant)
library(tidyverse)
library(scales)
library(ggrepel)

# --- UI Section ---
ui <- fluidPage(
  titlePanel("Portfolio Optimization: Monthly vs Annual"),
  
  sidebarLayout(
    sidebarPanel(
      h4("1. Configuration"),
      helpText("Enter 5 tickers and choose your time scale."),
      
      textInput(
        inputId = "ticker_input",
        label = "Enter 5 Tickers:",
        value = "AMD, CNC, GIS, LMT, LRCX" 
      ),
      
      textOutput("ticker_validation"),
      
      hr(),
      
      # NUEVO: Selector de Escala de Tiempo
      radioButtons(
        inputId = "time_scale",
        label = "Select Time Scale:",
        choices = c("Annual", "Monthly"),
        selected = "Annual",
        inline = TRUE
      ),
      
      hr(),
      
      h4("2. Optimization Target"),
      
      # El label se actualizará dinámicamente desde el server
      numericInput(
        inputId = "target_return",
        label = "Target Return:", 
        value = 0.15, # Valor inicial por defecto
        step = 0.005
      ),
      
      actionButton("update", "Update Analysis", class = "btn-primary")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Efficient Frontier", 
                 br(),
                 plotOutput("frontierPlot", height = "600px")
        ),
        tabPanel("Optimal Weights", 
                 br(),
                 h4("Portfolio Weights"),
                 tableOutput("weightsTable"),
                 uiOutput("weightsDescription") # Texto dinámico
        )
      )
    )
  )
)

# --- Server Section ---
server <- function(input, output, session) {
  
  # --- 1. Observador para actualizar el input numérico automáticamente ---
  observeEvent(input$time_scale, {
    if (input$time_scale == "Annual") {
      updateNumericInput(session, "target_return", 
                         label = "Target Annual Return (e.g. 0.15):",
                         value = 0.15, step = 0.01)
    } else {
      updateNumericInput(session, "target_return", 
                         label = "Target Monthly Return (e.g. 0.015):",
                         value = 0.015, step = 0.001)
    }
  })
  
  # --- 2. Parsing de Tickers ---
  current_tickers <- reactive({
    raw_tickers <- unlist(strsplit(input$ticker_input, ","))
    clean_tickers <- str_to_upper(str_trim(raw_tickers))
    clean_tickers <- clean_tickers[clean_tickers != ""]
    return(clean_tickers)
  })
  
  output$ticker_validation <- renderText({
    tickers <- current_tickers()
    if (length(tickers) != 5) {
      return(paste("⚠️ You have entered", length(tickers), "stocks. Please enter exactly 5."))
    } else {
      return(paste("✅ Selected:", paste(tickers, collapse = ", ")))
    }
  })
  
  # --- 3. Cálculo de Datos (Reactivo Principal) ---
  portfolio_data <- eventReactive(input$update, {
    tickers <- current_tickers()
    scale_mode <- input$time_scale # "Annual" o "Monthly"
    
    if (length(tickers) != 5) {
      validate(need(FALSE, "Error: You must enter exactly 5 stock tickers."))
    }
    
    withProgress(message = 'Calculating...', value = 0, {
      
      # Fetch Data
      n_months <- 60
      end_date <- Sys.Date()
      start_date <- end_date %m-% months(n_months + 1)
      
      incProgress(0.2, detail = "Downloading data...")
      prices <- tryCatch({
        tq_get(tickers, from = start_date, to = end_date, get = "stock.prices")
      }, error = function(e) { return(tibble()) })
      
      if (nrow(prices) == 0) validate(need(FALSE, "Could not fetch data."))
      
      incProgress(0.4, detail = "Processing returns...")
      monthly_returns <- prices %>%
        arrange(symbol, date) %>%
        group_by(symbol) %>%
        tq_transmute(select = adjusted, mutate_fun = periodReturn,
                     period = "monthly", type = "arithmetic",
                     col_rename = "monthly_return") %>%
        ungroup() %>%
        group_by(symbol) %>%
        slice_tail(n = n_months) %>%
        ungroup()
      
      # Matriz
      R_matrix <- monthly_returns %>%
        select(date, symbol, monthly_return) %>%
        pivot_wider(names_from = symbol, values_from = monthly_return) %>%
        select(-date) %>%
        drop_na() %>%
        as.matrix()
      
      stocks <- colnames(R_matrix)
      
      # --- LÓGICA DE ESCALA (MENSUAL vs ANUAL) ---
      sigma_raw <- var(R_matrix)      # Varianza Mensual
      mu_raw <- colMeans(R_matrix)    # Retorno Mensual
      
      if (scale_mode == "Annual") {
        sigma_final <- sigma_raw * 12
        mu_final <- mu_raw * 12
        scale_label <- "Annualized"
      } else {
        sigma_final <- sigma_raw      # Se queda igual
        mu_final <- mu_raw            # Se queda igual
        scale_label <- "Monthly"
      }
      
      sd_final <- diag(sigma_final)^0.5
      ones <- rep(1, length(mu_final))
      
      # Algebra Matricial (Lagrange)
      sigma_inv <- solve(sigma_final)
      a <- as.numeric(t(ones) %*% sigma_inv %*% ones)
      b <- as.numeric(t(ones) %*% sigma_inv %*% mu_final)
      c_val <- as.numeric(t(mu_final) %*% sigma_inv %*% mu_final)
      d <- a * c_val - (b^2)
      
      g <- (sigma_inv %*% (c_val * ones - b * mu_final)) / d
      h <- (sigma_inv %*% (a * mu_final - b * ones)) / d
      
      # Generar Frontera
      er_range <- seq(min(mu_final) - 0.02, max(mu_final) + 0.02, length.out = 400)
      frontier_sd <- numeric(length(er_range))
      
      for (i in seq_along(er_range)) {
        target_er <- er_range[i]
        w_i <- g + h * target_er
        frontier_sd[i] <- (t(w_i) %*% sigma_final %*% w_i)^0.5
      }
      
      list(
        stocks = stocks,
        g = g,
        h = h,
        frontier_df = tibble(S = frontier_sd, ER = er_range),
        assets_df = tibble(symbol = stocks, sd = sd_final, ER = mu_final),
        sigma = sigma_final,
        label = scale_label
      )
    })
  })
  
  # --- 4. Plot ---
  output$frontierPlot <- renderPlot({
    data <- portfolio_data()
    target_ret <- input$target_return 
    
    target_weights <- data$g + data$h * target_ret
    target_sd <- (t(target_weights) %*% data$sigma %*% target_weights)^0.5
    target_point <- tibble(S = target_sd, ER = target_ret, label = "Target Portfolio")
    
    ggplot() +
      geom_path(data = data$frontier_df, aes(x = S, y = ER), 
                color = "#2c3e50", linewidth = 1.2) +
      geom_point(data = data$assets_df, aes(x = sd, y = ER), 
                 color = "grey40", size = 3) +
      geom_text_repel(data = data$assets_df, aes(x = sd, y = ER, label = symbol),
                      size = 4, fontface = "bold") +
      geom_point(data = target_point, aes(x = S, y = ER), color = "firebrick", size = 4) +
      geom_text_repel(data = target_point, aes(x = S, y = ER, label = label), 
                      color = "firebrick", nudge_y = 0.005) +
      labs(title = paste("Efficient Frontier (", data$label, ")", sep=""),
           subtitle = paste("Assets:", paste(data$stocks, collapse = ", ")),
           x = paste(data$label, "Risk (Standard Deviation)"),
           y = paste("Expected", data$label, "Return")) +
      scale_x_continuous(labels = scales::percent_format(accuracy = 0.1)) +
      scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
      theme_minimal() +
      theme(plot.title = element_text(size = 18, face = "bold"))
  })
  
  # --- 5. Weights Table ---
  output$weightsTable <- renderTable({
    data <- portfolio_data()
    weights <- data$g + data$h * input$target_return
    
    tibble(
      Asset = data$stocks,
      Weight = as.numeric(weights)
    ) %>%
      mutate(Weight_Percent = scales::percent(Weight, accuracy = 0.01)) %>%
      select(Asset, Weight_Percent)
  })
  
  output$weightsDescription <- renderUI({
    data <- portfolio_data()
    p(paste("These weights represent the Minimum Variance Portfolio that achieves your target", 
            tolower(data$label), "return of", scales::percent(input$target_return), "."))
  })
}

shinyApp(ui = ui, server = server)
