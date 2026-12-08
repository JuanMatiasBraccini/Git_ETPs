library(shiny)
library(bslib)
library(QPress)
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(uqsa)  #remotes::install_github("icpm-kth/uqsa")

# ==============================================================================
# 1. BASELINE MATRICES & HELPER FUNCTIONS
# ============================================================================

vars_9x9 <- c("ASL", "White.shark", "Shark.fisheries", "Attacks", 
              "Demersals", "Depredation", "Other.sharks", "Deterrents", "Rec.fishers","Imports")

base_mat_9x9 <- matrix(
  c(-1,  1, -1,  0, -1,  0,  0,  0,  0, 0,
    -1, -1,  0,  1, -1,  0, -1,  0,  0, 0,
    -1, -1, -1,  0, -1,  0, -1,  0, 0, -1,
    0,  0,  0, -1,  0,  0,  0,  1,  0,  0,
    1,  1,  1,  0, -1, -1,  1,  0,  1,  0,
    0,  0,  0,  0,  0, -1,  0,  1, -1,  0,
    0,  1,  1,  0, -1,  1, -1,  0,  0,  0,
    0,  0,  0, -1,  0, -1,  0, -1,  0,  0,
    0,  0, 0,  0, -1,  0,  0,  0, -1,  0,
    0,  0, 0,  0,  0,  0, 0,  0,  0,  -1),
  nrow = 10, byrow = TRUE,
  dimnames = list(vars_9x9, vars_9x9)
)

vars_5x5 <- c("ASL", "White.shark", "Shark.fisheries", "Demersals", "Other.sharks")

# Helper: Match partial node names for QPress press.impact()
make_perturb <- function(node_names, perturb_list) {
  out <- numeric(0)
  for (nm in names(perturb_list)) {
    matched <- grep(nm, node_names, value = TRUE)
    if (length(matched) > 0) {
      vals <- rep(perturb_list[[nm]], length(matched))
      names(vals) <- matched
      out <- c(out, vals)
    }
  }
  return(out)
}

# Helper: Summarize simulation impacts into percentages
summarize_impacts <- function(resp_mat, scenario_label, Tol = 1e-05) {
  n_sims <- ncol(resp_mat)
  data.frame(
    Scenario     = scenario_label,
    Variable     = rownames(resp_mat),
    Pct_Negative = apply(resp_mat, 1, function(x) mean(x < -Tol) * 100),
    Pct_Neutral  = apply(resp_mat, 1, function(x) mean(abs(x) <= Tol) * 100),
    Pct_Positive = apply(resp_mat, 1, function(x) mean(x > Tol) * 100),
    stringsAsFactors = FALSE
  )
}

# ==============================================================================
# 2. YOUR CORE QPRESS SIMULATION FUNCTION (ADAPTED FOR SHINY)
# ==============================================================================

fun.Q_press_shiny <- function(vars, mat_from_to, n.sims = 5000, tol = 1e-05, 
                              Min.dev.exp = 2, Sig.value = 0.05,
                              TITL = "Predicted Ecosystem Response to Shark Fishery Closure",
                              Decline.col = "#d95f02", Increase.col = "#1b9e77", 
                              No.change.col = "grey85")
{
  
  # 1. Community matrix setup & plot
  rownames(mat_from_to) <- vars
  colnames(mat_from_to) <- vars
  
  display.mat <- mat_from_to
  clean_vars <- gsub(".", " ", vars, fixed = TRUE)
  clean_vars <- ifelse(clean_vars == "Rec fishers", "Rec. fishing", clean_vars)
  dimnames(display.mat) <- list(From = clean_vars, To = clean_vars)
  
  display.df <- as.data.frame(as.table(display.mat)) %>%
    mutate(
      From = factor(From, levels = rev(clean_vars)),
      To   = factor(To, levels = clean_vars),
      Sign = case_when(
        Freq ==  1 ~ "+",
        Freq == -1 ~ "−",
        Freq ==  0 ~ ""
      ),
      Effect = factor(Freq, levels = c(1, 0, -1),
                      labels = c("Positive (+1)", "None (0)", "Negative (-1)"))
    )
  
  p_matrix <- ggplot(display.df, aes(x = To, y = From, fill = Effect)) +
    geom_tile(color = "grey20", linewidth = 0.5, alpha = 0.65) +
    geom_text(aes(label = Sign), size = 5.5, fontface = "bold") +
    scale_fill_manual(values = c("Positive (+1)" = Increase.col,
                                 "None (0)"      = No.change.col,
                                 "Negative (-1)" = Decline.col),
                      drop = FALSE) +
    scale_x_discrete(position = "top") +
    labs(x = "Affected Variable (To)",
         y = "Exerting Variable (From)",
         fill = "Interaction") +
    coord_fixed() +
    theme_minimal(base_size = 16) +
    theme(axis.title = element_text(size = 16, face = "bold"),
          axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 14, face = "bold"),
          axis.text.y = element_text(size = 14, face = "bold"),
          legend.title = element_text(size = 15, face = "bold"),
          legend.text = element_text(size = 14),
          panel.grid = element_blank(),
          legend.position = "bottom")
  
  # 2. Convert to QPress edge list (QPress expects To <- From, so transpose)
  mat_to_from <- t(mat_from_to)
  edges <- do.call(rbind, lapply(vars, function(to_node) {
    do.call(rbind, lapply(vars, function(from_node) {
      val <- mat_to_from[to_node, from_node]
      if (!is.na(val) && val != 0) {
        type <- ifelse(val > 0, "->", "-*")
        data.frame(From = from_node, To = to_node, Type = type, stringsAsFactors = FALSE)
      }
    }))
  }))
  
  # 3. Parse model and run simulations
  model_edges <- parse.digraph(paste(edges$From, edges$Type, edges$To))
  model_edges <- enforce.limitation(model_edges)
  
  sim <- tryCatch(
    system.simulate(n.sims, model_edges),
    error = function(e) return(NULL)
  )
  
  if (is.null(sim) || is.null(sim$w) || nrow(sim$w) == 0) {
    return(list(
      p_matrix = p_matrix, p_val = NULL, ASL.recovery_p_tornado = NULL,
      status_msg = "No dynamically stable community matrices could be generated with this configuration.",
      val_stats = NULL, asl_pos_pct = NA
    ))
  }
  
  # 4. Setup Press Impact & Validation functions
  node_names <- node.labels(model_edges)
  n_nodes    <- length(node_names)
  
  fn_val_shark <- press.impact(model_edges, perturb = make_perturb(node_names, list("White.shark" = 1)))
  fn_val_deter <- press.impact(model_edges, perturb = make_perturb(node_names, list("Deterrents" = 1)))
  fn_val_fish  <- press.impact(model_edges, perturb = make_perturb(node_names, list("Shark" = 1)))
  fn_closure   <- press.impact(model_edges, perturb = make_perturb(node_names, list("Shark" = -1)))
  
  idx_attacks     <- grep("Attacks", node_names)
  idx_asl         <- grep("ASL", node_names)
  idx_depredation <- grep("Depredation", node_names)
  idx_othersharks <- grep("Other.sharks", node_names)
  idx_fishery     <- grep("Shark.fisheries", node_names)
  
  has_full_val <- (length(idx_attacks) > 0 && length(idx_othersharks) > 0 && length(idx_depredation) > 0)
  
  edge_from <- as.integer(sim$edges$From)
  edge_to   <- as.integer(sim$edges$To)
  
  r1_pass <- logical(nrow(sim$w))
  r2_pass <- logical(nrow(sim$w))
  r3_pass <- logical(nrow(sim$w))
  all_responses <- matrix(NA, nrow = n_nodes, ncol = nrow(sim$w))
  rownames(all_responses) <- node_names
  
  for (i in seq_len(nrow(sim$w))) {
    W_mat <- matrix(0, nrow = n_nodes, ncol = n_nodes)
    W_mat[cbind(edge_to, edge_from)] <- sim$w[i, ]
    
    if (has_full_val) {
      res_shark <- fn_val_shark(W_mat)
      res_deter <- fn_val_deter(W_mat)
      res_fish  <- fn_val_fish(W_mat)
      
      r1_pass[i] <- (res_shark[idx_attacks] > tol) && (res_shark[idx_asl] < -tol)
      r2_pass[i] <- (res_deter[idx_attacks] < -tol) && (res_deter[idx_depredation] < -tol)
      r3_pass[i] <- (res_fish[idx_othersharks] < -tol)
    } else {
      # Simplified 5x5 mode: validate only rules applicable to available nodes
      res_shark <- fn_val_shark(W_mat)
      res_fish  <- fn_val_fish(W_mat)
      r1_pass[i] <- (res_shark[idx_asl] < -tol)
      r2_pass[i] <- TRUE
      r3_pass[i] <- (res_fish[idx_othersharks] < -tol)
    }
    
    all_responses[, i] <- fn_closure(W_mat)
  }
  
  valid_flags <- r1_pass & r2_pass & r3_pass
  
  val_stats <- data.frame(
    Rule = c(
      "Rule 1: White shark (+) -> +Attacks & -ASL",
      "Rule 2: Deterrents (+) -> -Attacks & -Depredation",
      "Rule 3: Shark fishery (+) -> -Other sharks",
      "ALL VALIDATION RULES COMBINED"
    ),
    Passed_Pct = c(
      if (has_full_val) mean(r1_pass) * 100 else mean(r1_pass) * 100,
      if (has_full_val) mean(r2_pass) * 100 else NA,
      mean(r3_pass) * 100,
      mean(valid_flags) * 100
    ),
    Count = c(
      paste0(sum(r1_pass), " / ", length(r1_pass)),
      if (has_full_val) paste0(sum(r2_pass), " / ", length(r2_pass)) else "N/A (5x5 mode)",
      paste0(sum(r3_pass), " / ", length(r3_pass)),
      paste0(sum(valid_flags), " / ", length(valid_flags))
    )
  )
  
  if (sum(valid_flags) < 5) {
    return(list(
      p_matrix = p_matrix, p_val = NULL, ASL.recovery_p_tornado = NULL,
      status_msg = paste0("Only ", sum(valid_flags), " of ", nrow(sim$w), 
                          " simulations passed the empirical validation rules. ",
                          "This modified matrix contradicts observed ecosystem behavior (e.g., white shark predation or fishery impacts)."),
      val_stats = val_stats, asl_pos_pct = NA
    ))
  }
  
  valid_responses <- all_responses[, valid_flags, drop = FALSE]
  
  # 5. Summarize valid responses into comparison plot
  scen_label <- if (has_full_val) {
    paste0("Empirically Validated (n = ", ncol(valid_responses), ")")
  } else {
    paste0("Core 5x5 Validated (n = ", ncol(valid_responses), ")")
  }
  
  tbl_validated <- summarize_impacts(valid_responses, scen_label, Tol = tol)
  
  asl_pos_pct <- tbl_validated %>%
    filter(Variable == node_names[idx_asl]) %>%
    pull(Pct_Positive)
  
  plot_df <- tbl_validated %>%
    filter(Variable != node_names[idx_fishery]) %>%
    select(Scenario, Variable, Pct_Negative, Pct_Neutral, Pct_Positive) %>%
    pivot_longer(cols = starts_with("Pct_"), names_to = "Outcome", values_to = "Percentage") %>%
    mutate(
      Variable = gsub(".", " ", Variable, fixed = TRUE),
      Variable = case_when(Variable == "Rec fishers" ~ "Rec. fishing", TRUE ~ Variable),
      Outcome  = factor(Outcome,
                        levels = c("Pct_Negative", "Pct_Neutral", "Pct_Positive"),
                        labels = c("Decline (-)", "No Change (0)", "Increase (+)")),
      Plot_Pct = ifelse(Outcome == "Decline (-)", -Percentage, Percentage)
    )
  
  p_val <- ggplot(plot_df, aes(x = reorder(Variable, Percentage * (Outcome == "Increase (+)")),
                               y = Plot_Pct, fill = Outcome)) +
    geom_col(width = 0.7, color = "white") +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.6) +
    coord_flip() +
    facet_wrap(~ Scenario) +
    scale_fill_manual(values = c("Decline (-)"   = Decline.col,
                                 "No Change (0)" = No.change.col,
                                 "Increase (+)"  = Increase.col)) +
    scale_y_continuous(labels = function(x) paste0(abs(x), "%"), limits = c(-100, 100)) +
    labs(title = stringr::str_wrap(TITL, width = 55),
         subtitle = "Retaining only matrices that satisfy empirical validation rules",
         x = NULL,
         y = "Percentage of Validated Simulations",
         fill = "Net Direction of Change") +
    theme_minimal(base_size = 16) +
    theme(axis.title = element_text(size = 16, face = "bold"),
          axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 14, face = "bold"),
          axis.text.y = element_text(size = 14, face = "bold"),
          legend.title = element_text(size = 15, face = "bold"),
          legend.text = element_text(size = 14),
          panel.grid = element_blank(),
          legend.position = "top",
          strip.text = element_text(face = "bold", size = 12))
  asl_closure_resp <- valid_responses[idx_asl, ]
  asl_rec_bin <- as.integer(asl_closure_resp > tol)
  p_tornado <- NULL
  if (length(unique(asl_rec_bin)) == 2 && sum(asl_rec_bin) >= 5 && sum(1 - asl_rec_bin) >= 5) {
    node_names1 <- gsub(".", " ", node_names, fixed = TRUE)
    node_names1 <- ifelse(node_names1 == "Rec fishers", "Rec. fishing", node_names1)
    edge_labels <- paste0(node_names1[as.integer(sim$edges$From)],
                          ifelse(sim$edges$Type == "P", " -> ", " -* "),
                          node_names1[as.integer(sim$edges$To)])
    valid_w <- sim$w[valid_flags, , drop = FALSE]
    w_mag <- as.data.frame(abs(valid_w))
    colnames(w_mag) <- edge_labels
    # Remove zero-variance columns if any exist
    keep_cols <- sapply(w_mag, function(col) sd(col) > 0)
    w_scaled <- as.data.frame(scale(w_mag[, keep_cols, drop = FALSE]))
    w_scaled$ASL_Recovery <- asl_rec_bin
    glm_fit <- suppressWarnings(glm(ASL_Recovery ~ ., data = w_scaled, family = binomial()))
    aov_seq <- suppressWarnings(anova(glm_fit, test = "Chisq"))
    dev_explained_seq <- data.frame(
      Term = gsub("`", "", rownames(aov_seq)),
      Deviance = aov_seq$Deviance,
      Pct_Null_Deviance = (aov_seq$Deviance / glm_fit$null.deviance) * 100
    )
    coef_summary <- as.data.frame(summary(glm_fit)$coefficients)[-1, , drop = FALSE]
    coef_summary$Edge <- gsub("`", "", rownames(coef_summary))
    colnames(coef_summary) <- c("LogOdds_Std", "SE", "z_value", "p_value", "Edge")
    top_drivers <- coef_summary %>%
      arrange(desc(abs(z_value))) %>%
      mutate(Direction = ifelse(LogOdds_Std > 0, "Promotes ASL Recovery (+)", "Drives ASL Decline (-)"))
    These.terms <- dev_explained_seq %>%
      filter(!is.na(Pct_Null_Deviance), Pct_Null_Deviance >= Min.dev.exp) %>%
      pull(Term)
    if (length(These.terms) > 0) {
      p_tornado <- top_drivers %>%
        filter(Edge %in% These.terms) %>%
        ggplot(aes(x = reorder(Edge, abs(z_value)), y = z_value, fill = Direction)) +
        geom_col(width = 0.7) +
        geom_hline(yintercept = c(-1.96, 1.96), linetype = "dashed", color = "grey40") +
        geom_hline(yintercept = 0, color = "black") +
        coord_flip() +
        scale_fill_manual(values = c("Drives ASL Decline (-)"    = Decline.col,
                                     "Promotes ASL Recovery (+)" = Increase.col)) +
        labs(title = stringr::str_wrap("Key Interaction Weights Determining ASL Outcome Under Fishery Closure", width = 55),
             subtitle = paste("z-scores across", ncol(valid_responses), "validated matrices (dashed = p < 0.05)"),
             x = "Network Interaction Link",
             y = "Standardized Effect on ASL Recovery Probability (z-score)",
             fill = NULL) +
        theme_minimal(base_size = 16) +
        theme(plot.title = element_text(size = 18, face = "bold"),
              plot.subtitle = element_text(size = 14),
              axis.title = element_text(size = 16, face = "bold"),
              axis.text = element_text(size = 14),
              legend.text = element_text(size = 14),
              legend.position = "top")
    }
  }
  return(list(
    p_matrix = p_matrix,
    p_val = p_val,
    ASL.recovery_p_tornado = p_tornado,
    status_msg = NULL,
    val_stats = val_stats,
    asl_pos_pct = round(asl_pos_pct, 1)
  ))
}


# ==============================================================================
# 3. SHINY USER INTERFACE (UI)
# ==============================================================================
link_choices <- c("Positive (+1)" = 1, "None (0)" = 0, "Negative (-1)" = -1)
ui <- page_sidebar(
  title = "Qualitative Ecosystem Modelling: Shark Fishery Closure & ASL Recovery",
  theme = bs_theme(version = 5, bootswatch = "flatly", primary = "#1b4f72"),
  sidebar = sidebar(
    width = 360,
    h5("1. Model Structure & Simulations"),
    radioButtons(
      "model_size", "Network Scope:",
      choices = c("Full Ecosystem (9x9)" = "9x9",
                  "Core Sub-model (5x5)" = "5x5"),
      selected = "9x9", inline = TRUE
    ),
    sliderInput("n_sims", "Number of Simulations:", min = 1000, max = 15000, value = 5000, step = 1000),
    hr(),
    h5("2. Counterfactual Link Editor"),
    p(class = "text-muted small",
      "Modify key ecological interactions (From → To) to test what assumptions are required for Australian Sea Lions (ASL) to increase when Shark Fisheries close."),
    selectInput("link_ws_asl", "White shark → ASL (Baseline: -1)", choices = link_choices, selected = -1),
    selectInput("link_sf_ws",  "Shark fisheries → White shark (Baseline: -1)", choices = link_choices, selected = -1),
    selectInput("link_sf_dem", "Shark fisheries → Demersals (Baseline: -1)", choices = link_choices, selected = -1),
    selectInput("link_sf_asl", "Shark fisheries → ASL (Baseline: -1)", choices = link_choices, selected = -1),
    selectInput("link_dem_ws", "Demersals → White shark (Baseline: +1)", choices = link_choices, selected = 1),
    hr(),
    h5("3. Custom Matrix Cell Override"),
    layout_columns(
      col_widths = c(6, 6),
      selectInput("custom_from", "From:", choices = vars_9x9, selected = "Other.sharks"),
      selectInput("custom_to", "To:", choices = vars_9x9, selected = "White.shark")
    ),
    selectInput("custom_val", "Set Interaction Value:", choices = link_choices, selected = 1),
    checkboxInput("use_custom", "Apply custom cell override", value = FALSE),
    hr(),
    layout_columns(
      col_widths = c(6, 6),
      actionButton("run_btn", "Run Model", class = "btn-primary w-100", icon = icon("play")),
      actionButton("reset_btn", "Reset Baseline", class = "btn-outline-secondary w-100", icon = icon("rotate-left"))
    )
  ),
  
  #Main Panel
  
  layout_columns(
    col_widths = c(12),
    # Dynamic Ecological Callout Card
    uiOutput("outcome_banner"),
    navset_card_tab(
      title = "Model Outputs",
      nav_panel(
        "Community Matrix",
        card_body(
          p(class = "text-muted", "Rows represent the exerting variable (From); columns represent the affected variable (To)."),
          plotOutput("plot_matrix", height = "520px")
        )
      ),
      nav_panel(
        "Fishery Closure Outcomes",
        card_body(
          plotOutput("plot_val", height = "480px"),
          hr(),
          h6("Empirical Validation Filter Summary"),
          tableOutput("tbl_validation")
        )
      ),
      nav_panel(
        "Interaction Sensitivity (Tornado)",
        card_body(
          p(class = "text-muted", "Shows which interaction link strengths drive the rare cases where ASL recovers vs. declines."),
          plotOutput("plot_tornado", height = "450px")
        )
      )
    )
  )
)


# ==============================================================================
# 4. SHINY SERVER LOGIC
# ==============================================================================
server <- function(input, output, session) {
  
  #Update custom dropdown choices when switching between 9x9 and 5x5
  
  observeEvent(input$model_size, {
    active_vars <- if (input$model_size == "9x9") vars_9x9 else vars_5x5
    updateSelectInput(session, "custom_from", choices = active_vars, selected = active_vars[1])
    updateSelectInput(session, "custom_to", choices = active_vars, selected = active_vars[2])
  })
  
  #Reset all sliders/dropdowns to baseline values
  
  observeEvent(input$reset_btn, {
    updateSelectInput(session, "link_ws_asl", selected = -1)
    updateSelectInput(session, "link_sf_ws",  selected = -1)
    updateSelectInput(session, "link_sf_dem", selected = -1)
    updateSelectInput(session, "link_sf_asl", selected = -1)
    updateSelectInput(session, "link_dem_ws", selected = 1)
    updateCheckboxInput(session, "use_custom", value = FALSE)
  })
  
  #Construct active community matrix from user inputs
  
  current_matrix <- reactive({
    mat <- base_mat_9x9
    # Apply primary counterfactual controls
    mat["White.shark", "ASL"]             <- as.numeric(input$link_ws_asl)
    mat["Shark.fisheries", "White.shark"] <- as.numeric(input$link_sf_ws)
    mat["Shark.fisheries", "Demersals"]   <- as.numeric(input$link_sf_dem)
    mat["Shark.fisheries", "ASL"]         <- as.numeric(input$link_sf_asl)
    mat["Demersals", "White.shark"]       <- as.numeric(input$link_dem_ws)
    # Apply optional custom cell override
    if (isTRUE(input$use_custom)) {
      mat[input$custom_from, input$custom_to] <- as.numeric(input$custom_val)
    }
    if (input$model_size == "5x5") {
      mat <- mat[vars_5x5, vars_5x5]
    }
    return(mat)
  })
  
  #Run simulation when Run button is clicked (and once on startup)
  sim_results <- eventReactive(input$run_btn, {
    withProgress(message = "Running QPress qualitative simulations...", value = 0.5, {
      mat <- current_matrix()
      active_vars <- rownames(mat)
      fun.Q_press_shiny(
        vars = active_vars,
        mat_from_to = mat,
        n.sims = input$n_sims,
        Min.dev.exp = 2
      )
    })
  }, ignoreNULL = FALSE)
  
  
  #Dynamic Banner explaining the ecological takeaway
  
  output$outcome_banner <- renderUI({
    res <- sim_results()
    # Identify which baseline assumptions were modified
    changes <- c()
    if (as.numeric(input$link_ws_asl) != -1) changes <- c(changes, paste0("White shark → ASL set to ", input$link_ws_asl))
    if (as.numeric(input$link_sf_ws)  != -1) changes <- c(changes, paste0("Shark fisheries → White shark set to ", input$link_sf_ws))
    if (as.numeric(input$link_sf_dem) != -1) changes <- c(changes, paste0("Shark fisheries → Demersals set to ", input$link_sf_dem))
    if (as.numeric(input$link_sf_asl) != -1) changes <- c(changes, paste0("Shark fisheries → ASL set to ", input$link_sf_asl))
    if (as.numeric(input$link_dem_ws) !=  1) changes <- c(changes, paste0("Demersals → White shark set to ", input$link_dem_ws))
    if (isTRUE(input$use_custom)) {
      changes <- c(changes, paste0("Custom override: ", input$custom_from, " → ", input$custom_to, " = ", input$custom_val))
    }
    mod_text <- if (length(changes) == 0) {
      "Using validated baseline ecosystem interactions."
    } else {
      paste("Modified assumptions:", paste(changes, collapse = "; "))
    }
    if (!is.null(res$status_msg)) {
      return(div(class = "alert alert-warning", strong("Model Diagnostic: "), res$status_msg, br(), shiny::tags$small(mod_text)))
    }
    pct <- res$asl_pos_pct
    if (!is.na(pct) && pct > 50) {
      div(class = "alert alert-success",
          strong(sprintf("ASL Increases in %.1f%% of Validated Simulations: ", pct)),
          "Closing shark fisheries yields a net positive outcome for ASL only because baseline ecological interactions were altered.",
          br(), shiny::tags$small(mod_text))
    } else {
      div(class = "alert alert-danger",
          strong(sprintf("ASL Increases in Only %.1f%% of Validated Simulations: ", pct)),
          "Closing shark fisheries fails to produce net ASL recovery because predator release (White sharks) outweighs reduced bycatch.",
          br(), shiny::tags$small(mod_text))
    }
  })
  output$plot_matrix <- renderPlot({
    sim_results()$p_matrix
  })
  output$plot_val <- renderPlot({
    res <- sim_results()
    validate(need(!is.null(res$p_val), res$status_msg))
    res$p_val
  })
  output$tbl_validation <- renderTable({
    sim_results()$val_stats
  }, digits = 1)
  output$plot_tornado <- renderPlot({
    res <- sim_results()
    validate(need(!is.null(res$ASL.recovery_p_tornado),
                  "Insufficient variation in ASL outcomes (or too few validated runs) to fit logistic sensitivity model."))
    res$ASL.recovery_p_tornado
  })
}


# ==============================================================================
# 5. RUN SHINY 
# ==============================================================================
shinyApp(ui = ui, server = server)



### How to Share This With Stakeholders
# Option A (Free Cloud Hosting via shinyapps.io):** Create a free account at [shinyapps.io](https://www.shinyapps.io/), install `rsconnect` in RStudio, and click the blue **Publish** button at the top-right of your `app.R` editor to generate a shareable public URL.
# shiny::runGitHub("Git_ETPs", "JuanMatiasBraccini")   #Option B (Local / GitHub Run):** Stakeholders with R installed.
