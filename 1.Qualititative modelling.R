# Script for modelling ETP interactions in TDGDLF ----------------------------------------------------------------
# https://share.google/aimode/WSfLXfET0HReVDosg

#Overall interpretation of qualitative modelling community matrix:
# As 1, 0 and -1 define the direct pairwise interactions between nodes before system-wide feedbacks are calculated,
#  a value of 1 represents that an increase in [From] has a direct positive effect (i.e. directly increases) on [To].
#  a value of 0 represents that an increase in [From] has a no direct effect (i.e. no direct causal link) on [To].
#  a value of -1 represents that an increase in [From] has a direct negative effect (i.e. directly decreases) on [To].


# Header-------------------------------------------------------------------------
library(LoopAnalyst)
library(FCMapper) #remotes::install_github("cran/FCMapper")
library(DiagrammeR)
library(readxl)
library(tidyverse)
library(QPress)   #devtools::install_github("SWotherspoon/QPress", build_vignettes = TRUE)
#library(ggplot2)
#library(dplyr)
#library(tidyr)

Usr="myb"
handl_OneDrive=function(x)paste('C:/Users',Usr,'OneDrive - Department of Primary Industries and Regional Development/Matias',x,sep='/')

# Data-------------------------------------------------------------------------
Path=handl_OneDrive('Analyses/ETPs')
my_matrix=readxl::read_excel(file.path(Path,'Quant_mod_Matrix.xlsx'),sheet='Matrix')|>
  mutate(across(everything(), ~replace_na(.x, 0)))|>data.frame()
rownames(my_matrix)=colnames(my_matrix)[-1]

# Parameters ----------------------------------------------------
hndl.out=file.path(Path,'Outputs')
set.seed(42)
N.sims <- 10000


# QPress Analysis - Unvalidated-------------------------------------------------------------------------
make_perturb <- function(node_dict, changes)
{
  v <- rep(0, length(node_dict))
  names(v) <- node_dict
  for (nm in names(changes))
    {
      matched <- grep(nm, node_dict, value = TRUE)
      v[matched] <- changes[[nm]]
    }
  return(v)
}
summarize_impacts <- function(resp_mat, label)
{
  data.frame(
    Scenario = label,
    Variable = rownames(resp_mat),
    Pct_Negative = round(rowMeans(resp_mat < -tol, na.rm = TRUE) * 100, 1),
    Pct_Neutral  = round(rowMeans(abs(resp_mat) <= tol, na.rm = TRUE) * 100, 1),
    Pct_Positive = round(rowMeans(resp_mat > tol, na.rm = TRUE) * 100, 1),
    Median_Impact = round(apply(resp_mat, 1, median, na.rm = TRUE), 3)
  )
}
fun.Q_press=function(vars, mat_from_to, n.sims, Name, tol, TITL, Sig.value=0.05)
{
  #1. set up matrix
  rownames(mat_from_to) <- vars
  colnames(mat_from_to) <- vars
  
  #2. convert to QPress edge list (QPress expects To <- From, so transpose)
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
  
  #3. Parse model and run simulations
  model_edges <- parse.digraph(paste(edges$From, edges$Type, edges$To))
  model_edges <- enforce.limitation(model_edges)
  sim <- system.simulate(n.sims, model_edges)
  
  #4. Calculate Press Impact from perturbation on 'Shark fisheries'
  node_names <- node.labels(model_edges)
  n_nodes <- length(node_names)
  target_node <- grep("Shark", node_names, value = TRUE)
  perturb <- c(-1)
  names(perturb) <- target_node
  png(filename = file.path(hndl.out,paste0("QPress/Impact.plot_Shark Fishery_",Name,".png")), width = 480, height = 480 )  
  impact.barplot0(sim, perturb = perturb)     #orange, increase; blue, decrease
  dev.off()
  
  impact_fn <- press.impact(model_edges, perturb = perturb)
  
  #reconstruct exact W matrix using sim$edges (should be identical to impact.barplot0)
  # note: Each row of sim$w holds edge weights corresponding to rows of sim$edges
  edge_from <- as.integer(sim$edges$From)
  edge_to   <- as.integer(sim$edges$To)
  responses <- apply(sim$w, 1, function(w_row) {
    W_mat <- matrix(0, nrow = n_nodes, ncol = n_nodes)
    W_mat[cbind(edge_to, edge_from)] <- w_row
    impact_fn(W_mat)
  })
  rownames(responses) <- node_names
  
  #5. Unvalidated Table [nodes x simulations]
  summary_table <- data.frame(Variable = node_names,
                              Pct_Negative = round(rowMeans(responses < -tol, na.rm = TRUE) * 100, 1),
                              Pct_Neutral  = round(rowMeans(abs(responses) <= tol, na.rm = TRUE) * 100, 1),
                              Pct_Positive = round(rowMeans(responses > tol, na.rm = TRUE) * 100, 1),
                              Median_Impact = round(apply(responses, 1, median, na.rm = TRUE), 3))
  summary_table_unvalid=summary_table
  plot_df <- summary_table %>%
              filter(Variable != target_node) %>%
              select(Variable, Pct_Negative, Pct_Neutral, Pct_Positive) %>%
              pivot_longer(cols = starts_with("Pct_"), names_to = "Outcome", values_to = "Percentage") %>%
              mutate(
                Outcome = factor(Outcome, 
                                 levels = c("Pct_Negative", "Pct_Neutral", "Pct_Positive"),
                                 labels = c("Decline (-)", "No Change (0)", "Increase (+)")),
                Plot_Pct = ifelse(Outcome == "Decline (-)", -Percentage, Percentage))
  
  p_unvalid=ggplot(plot_df, aes(x = reorder(Variable, Percentage * (Outcome == "Increase (+)")), 
                      y = Plot_Pct, fill = Outcome)) +
            geom_col(width = 0.7, color = "white") +
            geom_hline(yintercept = 0, color = "black", linewidth = 0.6) +
            coord_flip() +
            scale_fill_manual(values = c("Decline (-)" = "#d95f02", 
                                         "No Change (0)" = "#bdbdbd", 
                                         "Increase (+)" = "#1b9e77")) +
            scale_y_continuous(labels = function(x) paste0(abs(x), "%"), limits = c(-100, 100)) +
            labs(title = stringr::str_wrap(TITL, width = 55),
                 subtitle = paste0("Based on ", ncol(responses), " stable community matrices in QPress"),
                 x = NULL,
                 y = "Percentage of Stable Simulations",
                fill = "Net Direction of Change") +
            theme_minimal(base_size = 12) +
            theme(legend.position = "top")
  
  #6. Validated Table [nodes x simulations]
  #note: use validation relues to reject non-sensical relations 
  node_names <- node.labels(model_edges)
  n_nodes <- length(node_names)
  
  # 6.1. Create QPress impact functions for Validation Tests & Management Scenario
  fn_val_shark  <- press.impact(model_edges, perturb = make_perturb(node_names, list("White.shark" = 1)))
  fn_val_deter  <- press.impact(model_edges, perturb = make_perturb(node_names, list("Deterrents" = 1)))
  fn_val_fish   <- press.impact(model_edges, perturb = make_perturb(node_names, list("Shark" = 1)))
  fn_closure    <- press.impact(model_edges, perturb = make_perturb(node_names, list("Shark" = -1)))
  
  # 6.2 Exact node names for indexing results
  nm_attacks     <- grep("Attacks", node_names, value = TRUE)
  nm_asl         <- grep("ASL", node_names, value = TRUE)
  nm_depredation <- grep("Depredation", node_names, value = TRUE)
  nm_othersharks <- grep("Other.sharks", node_names, value = TRUE)
  nm_fishery     <- grep("Shark.fisheries", node_names, value = TRUE)
  
  # 6.3. Evaluate every simulation for validation criteria and fishery closure impact
  #note: only application if components of validation rules present in matrix
  valid_flags <- logical(nrow(sim$w))
  all_responses <- matrix(NA, nrow = n_nodes, ncol = nrow(sim$w))
  rownames(all_responses) <- node_names
  
  # 6.4 Subset to validated matrices
  valid_responses <- all_responses[, valid_flags, drop = FALSE]
  
  # 6.5 Extract valid sims
  idx_attacks     <- grep("Attacks", node_names)
  idx_asl         <- grep("ASL", node_names)
  idx_depredation <- grep("Depredation", node_names)
  idx_othersharks <- grep("Other.sharks", node_names)
  idx_fishery     <- grep("Shark.fisheries", node_names)
  if(length(idx_attacks)>0 && length(idx_othersharks)>0 && length(idx_depredation)>0)
  {
    edge_from <- as.integer(sim$edges$From)
    edge_to   <- as.integer(sim$edges$To)
    r1_pass <- logical(nrow(sim$w))
    r2_pass <- logical(nrow(sim$w))
    r3_pass <- logical(nrow(sim$w))
    all_responses <- matrix(NA, nrow = n_nodes, ncol = nrow(sim$w))
    rownames(all_responses) <- node_names
    for (i in seq_len(nrow(sim$w)))
    {
      W_mat <- matrix(0, nrow = n_nodes, ncol = n_nodes)
      W_mat[cbind(edge_to, edge_from)] <- sim$w[i, ]
      
      # Run validation perturbations (returns unnamed numeric vector in node_names order)
      res_shark <- fn_val_shark(W_mat)
      res_deter <- fn_val_deter(W_mat)
      res_fish  <- fn_val_fish(W_mat)
      
      # Check each rule using integer indices
      r1_pass[i] <- (res_shark[idx_attacks] > tol) && (res_shark[idx_asl] < -tol)
      r2_pass[i] <- (res_deter[idx_attacks] < -tol) && (res_deter[idx_depredation] < -tol)
      r3_pass[i] <- (res_fish[idx_othersharks] < -tol)
      
      # Management scenario: Shark Fishery Closure (-1)
      all_responses[, i] <- fn_closure(W_mat)
    }
    valid_flags <- r1_pass & r2_pass & r3_pass
    cat(sprintf("Rule 1 (White shark -> +Attacks, -ASL):        %.1f%% passed\n", mean(r1_pass) * 100))
    cat(sprintf("Rule 2 (Deterrents -> -Attacks, -Depredation):  %.1f%% passed\n", mean(r2_pass) * 100))
    cat(sprintf("Rule 3 (Shark fishery -> -Other sharks):        %.1f%% passed\n", mean(r3_pass) * 100))
    cat(sprintf("ALL RULES COMBINED: %d of %d passed (%.1f%%)\n",
                sum(valid_flags), length(valid_flags), mean(valid_flags) * 100))
    
    valid_responses <- all_responses[, valid_flags, drop = FALSE]
    
    # 6.6 Summarize valid responses into comparison table
    tbl_unfiltered <- summarize_impacts(all_responses, paste0("All Stable (n = ", ncol(all_responses), ")"))
    tbl_validated  <- summarize_impacts(valid_responses, paste0("Empirically Validated (n = ", ncol(valid_responses), ")"))
    
    
    #7. Compare unfiltered and validated
    plot_df <- bind_rows(tbl_unfiltered, tbl_validated) %>%
      filter(Variable != node_names[idx_fishery]) %>%
      select(Scenario, Variable, Pct_Negative, Pct_Neutral, Pct_Positive) %>%
      pivot_longer(cols = starts_with("Pct_"), names_to = "Outcome", values_to = "Percentage") %>%
      mutate(Outcome = factor(Outcome,
                         levels = c("Pct_Negative", "Pct_Neutral", "Pct_Positive"),
                         labels = c("Decline (-)", "No Change (0)", "Increase (+)")),
             Plot_Pct = ifelse(Outcome == "Decline (-)", -Percentage, Percentage))
    
    p_unval_vs_val=ggplot(plot_df, aes(x = reorder(Variable, Percentage * (Outcome == "Increase (+)")),
                                       y = Plot_Pct, fill = Outcome)) +
      geom_col(width = 0.7, color = "white") +
      geom_hline(yintercept = 0, color = "black", linewidth = 0.6) +
      coord_flip() +
      facet_wrap(~ Scenario) +
      scale_fill_manual(values = c("Decline (-)" = "#d95f02",
                                   "No Change (0)" = "#bdbdbd",
                                   "Increase (+)" = "#1b9e77")) +
      scale_y_continuous(labels = function(x) paste0(abs(x), "%"), limits = c(-100, 100)) +
      labs(title = stringr::str_wrap(TITL, width = 55),
           subtitle = "Retaining only matrices that satisfy validation rules",
           x = NULL,
           y = "Percentage of Simulations",
           fill = "Net Direction of Change") +
      theme_minimal(base_size = 12) +
      theme(legend.position = "top",
            strip.text = element_text(face = "bold", size = 11))
    
    #8. Validated only
    plot_df <- tbl_validated%>%
      filter(Variable != node_names[idx_fishery]) %>%
      select(Scenario, Variable, Pct_Negative, Pct_Neutral, Pct_Positive) %>%
      pivot_longer(cols = starts_with("Pct_"), names_to = "Outcome", values_to = "Percentage") %>%
      mutate(
        Outcome = factor(Outcome,
                         levels = c("Pct_Negative", "Pct_Neutral", "Pct_Positive"),
                         labels = c("Decline (-)", "No Change (0)", "Increase (+)")),
        Plot_Pct = ifelse(Outcome == "Decline (-)", -Percentage, Percentage))
    
    p_val=ggplot(plot_df, aes(x = reorder(Variable, Percentage * (Outcome == "Increase (+)")),
                              y = Plot_Pct, fill = Outcome)) +
      geom_col(width = 0.7, color = "white") +
      geom_hline(yintercept = 0, color = "black", linewidth = 0.6) +
      coord_flip() +
      facet_wrap(~ Scenario) +
      scale_fill_manual(values = c("Decline (-)" = "#d95f02",
                                   "No Change (0)" = "#bdbdbd",
                                   "Increase (+)" = "#1b9e77")) +
      scale_y_continuous(labels = function(x) paste0(abs(x), "%"), limits = c(-100, 100)) +
      labs(title = stringr::str_wrap(TITL, width = 55),
           subtitle = "Retaining only matrices that satisfy validation rules",
           x = NULL,
           y = "Percentage of Simulations",
           fill = "Net Direction of Change") +
      theme_minimal(base_size = 12) +
      theme(legend.position = "top",
            strip.text = element_text(face = "bold", size = 11))
    
    #9. Sensitivity analysis: ID interaction leading to ASL recovery 
    # 9.1. Extract ASL outcomes under Close Shark Fishery scenario for validated matrices
    asl_closure_resp <- valid_responses[idx_asl, ]
    asl_outcome <- ifelse(asl_closure_resp > tol, "Recovery (+)", "Decline (-)")
    table(asl_outcome)
    
    # 9.2. Build readable edge labels from sim$edges (e.g., "White.shark -> ASL")
    edge_labels <- paste0(node_names[as.integer(sim$edges$From)],
                   ifelse(sim$edges$Type == "P", " -> ", " -* "),
                   node_names[as.integer(sim$edges$To)])
    
    # Convert valid_w to interaction magnitudes (absolute link strengths)
    valid_w <- sim$w[valid_flags, , drop = FALSE]
    w_mag <- as.data.frame(abs(valid_w))
    colnames(w_mag) <- edge_labels
    w_mag$ASL_Recovery <- as.integer(asl_closure_resp > tol)
    
    # 9.3. Fit standardized logistic regression to rank all interaction weights driving ASL recovery
    # Standardizing predictors makes effect sizes directly comparable across all links
    w_scaled <- as.data.frame(scale(w_mag[, edge_labels]))
    w_scaled$ASL_Recovery <- w_mag$ASL_Recovery
    glm_fit <- glm(ASL_Recovery ~ ., data = w_scaled, family = binomial())
    coef_summary <- as.data.frame(summary(glm_fit)$coefficients)[-1, ] # Drop intercept
    coef_summary$Edge <- rownames(coef_summary)
    colnames(coef_summary) <- c("LogOdds_Std", "SE", "z_value", "p_value", "Edge")
    
    # Rank top drivers by absolute z-value
    top_drivers <- coef_summary %>%
      arrange(desc(abs(z_value))) %>%
      mutate(Direction = ifelse(LogOdds_Std > 0, "Promotes ASL Recovery (+)", "Drives ASL Decline (-)"),
             Significant = ifelse(p_value < Sig.value, paste("p <",Sig.value), "NS"),
             Edge=gsub("`", "", Edge))
    
    # 4. Plot A: Tornado Plot of Top 12 Interaction Weights Driving ASL Outcome
    p_tornado=ggplot(top_drivers%>%filter(p_value < Sig.value), aes(x = reorder(Edge, abs(z_value)), y = z_value, fill = Direction)) +
        geom_col(width = 0.7) +
        geom_hline(yintercept = c(-1.96, 1.96), linetype = "dashed", color = "grey40") +
        geom_hline(yintercept = 0, color = "black") +
        coord_flip() +
        scale_fill_manual(values = c("Drives ASL Decline (-)" = "#d95f02",
                                     "Promotes ASL Recovery (+)" = "#1b9e77")) +
        labs(title = stringr::str_wrap("Key Interaction Weights Determining ASL Outcome Under Fishery Closure", width = 55),
              subtitle = paste("z-scores across",ncol(valid_responses),"validated matrices (dashed= Sig. diff)"),
              x = "Network Interaction Link",
              y = "Standardized Effect on ASL Recovery Probability (z-score)",
              fill = NULL) +
        theme_minimal(base_size = 11) +
        theme(legend.position = "top")
    

    return(list(summary_table_unvalid=summary_table_unvalid,
                tbl_validated=tbl_validated,
                p_unvalid=p_unvalid,
                p_unval_vs_val=p_unval_vs_val,
                p_val=p_val,
                ASL.recovery_p_tornado=p_tornado,
                ASL.recovery_top_drivers=top_drivers[, c("Edge", "LogOdds_Std", "z_value", "p_value", "Direction")]))
    
  }else
  {
    return(list(summary_table_unvalid=summary_table_unvalid,
                p_unvalid=p_unvalid)) 
  }
}

Base.mat=c("ASL","White.shark","Shark.fisheries","Attacks","Demersals","Depredation","Other.sharks","Deterrents","Rec.fishers")
A.W.SF=c("ASL","White.shark","Shark.fisheries")
Full=c("ASL","White.shark","Shark.fisheries","Humans","Attacks","Demersals","Depredation","Other.sharks","Other.mammals","Deterrents","Rec.fishers")

Matrix.scens=data.frame(Scenario=c('S1', 'S2', 'S3', 'S4'),
                        Name=c('Base', 'ASL.Fishery.whites.only', 'With.humans.other.mammals', 'Base_0.ASL.to.Fishery'),
                        keep.vars=c(paste(Base.mat,collapse='_'), paste(A.W.SF,collapse='_'), paste(Full,collapse='_'), paste(Base.mat,collapse='_')),
                        Change.magnitude=c(NA, NA, NA, 0),
                        Change.from=c(NA, NA, NA, c('ASL')),
                        Change.to=c(NA, NA, NA, c('Shark.fisheries')))
store=vector('list',nrow(Matrix.scens))
names(store)=Matrix.scens$Name
for(s in 1:length(store))
{
  Nm=paste(c(Matrix.scens$Scenario[s],Matrix.scens$Name[s]),collapse='_')
  print(paste('-------Running ----- ',Nm))
  
  #run function over matrix scenario
  my_mat=as.matrix(my_matrix[, -1])
  keepV=str_split_1(Matrix.scens$keep.vars[s], "_")
  my_mat=my_mat[match(keepV,rownames(my_mat)),match(keepV,colnames(my_mat))]
  if(!is.na(Matrix.scens$Change.magnitude[s]))
  {
    id.from=match(str_split_1(Matrix.scens$Change.from[s], "_"),rownames(my_mat))
    id.to=match(str_split_1(Matrix.scens$Change.to[s], "_"),colnames(my_mat))
    my_mat[id.from,id.to]=Matrix.scens$Change.magnitude[s]  
  }

  store[[s]]=fun.Q_press(vars = colnames(my_mat),
                         mat_from_to = my_mat,
                         n.sims=N.sims,
                         Name=Nm,
                         tol= 1e-5,
                         TITL= "Projected Ecosystem & Socio-Economic Response to Shark Fishery Closure")
  
  #export scenario outputs
  write.csv(store[[s]]$summary_table_unvalid,
            file.path(hndl.out,paste0("QPress/Summary_table_unvalid_",Nm,".csv")),
            row.names = F)
  
  if(!'p_unval_vs_val'%in%names(store[[s]]))
  {
    store[[s]]$p_unvalid
    ggsave(file.path(hndl.out,paste0("QPress/Unvalidated_",Nm,".tiff")),width = 7,height = 7,compression = "lzw")
  }
  if('p_unval_vs_val'%in%names(store[[s]]))
  {
    print(store[[s]]$p_unval_vs_val)
    ggsave(file.path(hndl.out,paste0("QPress/Unvalidated_vs_Validated_",Nm,".tiff")),width = 8,height = 7,compression = "lzw")
    
    print(store[[s]]$p_val)
    ggsave(file.path(hndl.out,paste0("QPress/Validated_",Nm,".tiff")),width = 7,height = 7,compression = "lzw")
    write.csv(store[[s]]$tbl_validated,
              file.path(hndl.out,paste0("QPress/Summary_table_Valid_",Nm,".csv")),
              row.names = F)
    
    print(store[[s]]$ASL.recovery_p_tornado)
    ggsave(file.path(hndl.out,paste0("QPress/Validated_",Nm,"_ASL.recovery.tiff")),width = 7,height = 7,compression = "lzw")
    write.csv(store[[s]]$ASL.recovery_top_drivers,
              file.path(hndl.out,paste0("QPress/ASL.recovery_top_drivers_",Nm,".csv")),
              row.names = F)
  }
}




# QPress Analysis - Management options -------------------------------------------------------------------------
do.this=FALSE
if(do.this)
{
  # compare three distinct policy scenarios side-by-side:
  # 1. Close Shark Fishery Only (Shark.fisheries = -1)
  # 2. Close Fishery + Boost Deterrents (Shark.fisheries = -1, Deterrents = +1)
  # 3. Status Quo Fishery + Boost Deterrents (Deterrents = +1)
  # Extract the 2,223 validated parameter sets
  valid_w <- sim$w[valid_flags, , drop = FALSE]
  
  # Define the three policy perturbation functions
  fn_scen1 <- press.impact(model_edges, perturb = make_perturb(node_names, list("Shark" = -1)))
  fn_scen2 <- press.impact(model_edges, perturb = make_perturb(node_names, list("Shark" = -1, "Deterrents" = 1)))
  fn_scen3 <- press.impact(model_edges, perturb = make_perturb(node_names, list("Deterrents" = 1)))
  
  run_scenario <- function(fn, label) {
    resp <- matrix(NA, nrow = n_nodes, ncol = nrow(valid_w))
    rownames(resp) <- node_names
    for (i in seq_len(nrow(valid_w))) {
      W_mat <- matrix(0, nrow = n_nodes, ncol = n_nodes)
      W_mat[cbind(edge_to, edge_from)] <- valid_w[i, ]
      resp[, i] <- fn(W_mat)
    }
    summarize_impacts(resp, label)
  }
  
  # Run all three scenarios on validated matrices
  scen_df <- bind_rows(
    run_scenario(fn_scen1, "1. Close Shark Fishery"),
    run_scenario(fn_scen2, "2. Close Fishery + Deterrents"),
    run_scenario(fn_scen3, "3. Deterrents Only (Status Quo)")
  )
  
  # Print comparison table for key management endpoints (ASL, Attacks, Depredation, White.shark)
  scen_df %>%
    filter(Variable %in% c("ASL", "Attacks", "Depredation", "White.shark", "Rec.fishers")) %>%
    arrange(Variable, Scenario) %>%
    print(row.names = FALSE)
  
  # Plot multi-scenario comparison
  plot_scen <- scen_df %>%
    filter(Variable != node_names[idx_fishery]) %>%
    select(Scenario, Variable, Pct_Negative, Pct_Neutral, Pct_Positive) %>%
    pivot_longer(cols = starts_with("Pct_"), names_to = "Outcome", values_to = "Percentage") %>%
    mutate(
      Outcome = factor(Outcome,
                       levels = c("Pct_Negative", "Pct_Neutral", "Pct_Positive"),
                       labels = c("Decline (-)", "No Change (0)", "Increase (+)")),
      Plot_Pct = ifelse(Outcome == "Decline (-)", -Percentage, Percentage)
    )
  
  ggplot(plot_scen, aes(x = Variable, y = Plot_Pct, fill = Outcome)) +
    geom_col(width = 0.7, color = "white") +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.6) +
    coord_flip() +
    facet_wrap(~ Scenario) +
    scale_fill_manual(values = c("Decline (-)" = "#d95f02",
                                 "No Change (0)" = "#bdbdbd",
                                 "Increase (+)" = "#1b9e77")) +
    scale_y_continuous(labels = function(x) paste0(abs(x), "%"), limits = c(-100, 100)) +
    labs(
      title = "Management Scenario Comparison Across Empirically Validated Models",
      subtitle = paste0("Evaluated across n = ", nrow(valid_w), " validated community matrices"),
      x = NULL,
      y = "Percentage of Validated Simulations",
      fill = "Net Direction of Change"
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "top",
          strip.text = element_text(face = "bold", size = 10))
  
  pub_table <- scen_df %>%
    filter(Variable != node_names[idx_fishery]) %>%
    mutate(
      Variable = gsub("\\.", " ", Variable),
      Decline_Pct  = sprintf("%.1f%%", Pct_Negative),
      Neutral_Pct  = sprintf("%.1f%%", Pct_Neutral),
      Increase_Pct = sprintf("%.1f%%", Pct_Positive),
      Median_Score = sprintf("%.3f", Median_Impact)
    ) %>%
    select(
      Scenario,
      Variable,
      `Decline (-)` = Decline_Pct,
      `No Change (0)` = Neutral_Pct,
      `Increase (+)` = Increase_Pct,
      `Median Impact` = Median_Score
    )
  
  # 2. Export to CSV
  write.csv(pub_table, file.path(hndl.out,"QPress/Scenario_Summary.csv"), row.names = FALSE)  
  
  
  # 3. Export clean LaTeX table (booktabs format)
  tex_lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    "\\caption{Probabilistic ecosystem and socio-economic outcomes across management scenarios ($n = 2,223$ empirically validated QPress matrices).}",
    "\\label{tab:qpress_scenarios}",
    "\\begin{tabular}{llrrrr}",
    "\\toprule",
    "Scenario & Variable & Decline (-) & No Change (0) & Increase (+) & Median Impact \\\\",
    "\\midrule"
  )
  
  current_scen <- ""
  for (r in seq_len(nrow(pub_table))) {
    scen_label <- ifelse(pub_table$Scenario[r] == current_scen, "", pub_table$Scenario[r])
    if (pub_table$Scenario[r] != current_scen && r > 1) {
      tex_lines <- c(tex_lines, "\\midrule")
    }
    current_scen <- pub_table$Scenario[r]
    
    # Escape % signs for LaTeX
    row_str <- sprintf(
      "%s & %s & %s & %s & %s & %s \\\\",
      scen_label,
      pub_table$Variable[r],
      gsub("%", "\\\\%", pub_table$`Decline (-)`[r]),
      gsub("%", "\\\\%", pub_table$`No Change (0)`[r]),
      gsub("%", "\\\\%", pub_table$`Increase (+)`[r]),
      pub_table$`Median Impact`[r]
    )
    tex_lines <- c(tex_lines, row_str)
  }
  
  tex_lines <- c(
    tex_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}"
  )
  
  writeLines(tex_lines, file.path(hndl.out,"QPress/Scenario_Summary.tex"))   
  
}

# Loop Analysis-------------------------------------------------------------------------
#way too simplistic, cannot handle high level of interactions, yields unresolved relations (NAs)