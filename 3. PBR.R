# ASL PBR analysis for guiding acceptable removals by zone
#https://share.google/aimode/kQszzUqShSadwIukW

#Missing: 
      # dbca_contemp_pups (currently using Goldsworthy et al 2021 but some colonies are from 1996; 
#                         ask  DBCA contemporary counts) 
library(tidyverse)
library(rnaturalearth)
library(rnaturalearthdata)


Usr="myb"
handl_OneDrive=function(x)paste('C:/Users',Usr,'OneDrive - Department of Primary Industries and Regional Development/Matias',x,sep='/')
ggsave <- function(..., bg = "white") ggplot2::ggsave(..., bg = bg) 
hndl.out1=file.path(handl_OneDrive('Analyses/ETPs'),'Outputs','PBR') 

# 1. INPUT DATA: SPATIAL MANAGEMENT ZONES & BASELINE COUNTS-------------------------------------------------------------------------

#Zones
Management.zones=c("West Coast - Abrolhos","West Coast - Mid-West (Jurien/Cervantes)",
                   "South Coast - West of Bremer Bay","South Coast - East Bremer Bay")

# Historical baseline pup counts (e.g., 2010s census benchmarks) .... Not used
Historical.pup.count=c(140, 210, 180, 420) 
names(Historical.pup.count)=Management.zones

# Contemporary DBCA pup counts (set to NA if not yet available for a zone)
Goldsworthy.etal.2021=read.csv(handl_OneDrive('Analyses/ETPs/breeding_sites_pup_counts_Goldsworthy et al 2021.csv'))
dummy=Goldsworthy.etal.2021|>
                      mutate(Manage.zone=factor(Manage.zone,levels=Management.zones))|>
                      group_by(Manage.zone)|>
                      summarise(N=sum(Pup.count),.groups = 'drop')
dbca_contemp_pups=dummy%>%pull(N)
names(dbca_contemp_pups)=dummy$Manage.zone

  #display colonies
plot.col=FALSE
if(plot.col)
{
  aus_map <- ne_countries(country = "Australia", scale = "medium", returnclass = "sf")
  p_colonies=ggplot() +
    geom_sf(data = aus_map, fill = "grey92", color = "grey40", linewidth = 0.4) +
    geom_point(data = Goldsworthy.etal.2021, aes(x = Long, y = Lat, size = Pup.count),
               color = "firebrick",alpha = 0.5) +
    geom_text(data = Goldsworthy.etal.2021, aes(x = Long, y = Lat, label = Survey.Year),
              size = 3,vjust = -1.2, check_overlap = TRUE) +
    coord_sf(xlim = c(112.5, 127.5), ylim = c(-35.5, -27.5), expand = FALSE) +
    scale_size_continuous(name = "Pup Count", range = c(2, 10)) +
    labs(title = "Australian Sea Lion Breeding Sites in Western Australia",
         x = "Longitude",y = "Latitude",
         caption= 'The year above each colony indicates the survey year') +
    theme_minimal() +
    theme(panel.background = element_rect(fill = "aliceblue", color = NA),
          panel.grid.major = element_line(color = "white", linewidth = 0.4),
          legend.position = "right")
  p_colonies
  ggsave(file.path(hndl.out1,"ASL.colonies.tiff"),width = 7,height = 5,compression = "lzw")
  
}



# Annual estimated fishery mortalities (from logbooks/observer data)
# Note: Consider scaling raw observations for cryptic mortality (drop-out)
McAuley.Simp.2003=data.frame(Region=c(1,2,3),
                             East.lon=c(129,124,119),
                             West.lon=c(124,119,116),
                             Period=rep('1994-1999',3),
                             Total.effort=c(155046,151616,168138),
                             Observed.effort=c(3984,2792,7614),
                             Effort.units=rep('km.gn.hours',3),
                             ASL=c(0,1,0),
                             Seal=c(0,1,0))  
Total.effort.zone2=read.csv(handl_OneDrive('Analyses/Data_outs/Annual.zone.eff.hours.csv'))
Current.effort=mean(tail(Total.effort.zone2$Zone2*1000,3))
  #Total observed mortality
Observed.mortality.rate_combined=with(McAuley.Simp.2003,(sum(ASL)+sum(Seal))/sum(Observed.effort))
Observed.mortality.rate_ASL=with(McAuley.Simp.2003,(sum(ASL))/sum(Observed.effort))
Tot.mort_combined=Observed.mortality.rate_combined*Current.effort
Tot.mort_ASL=Observed.mortality.rate_ASL*Current.effort
  #Zone observed mortality (split total proportional to number of colonies in each zone)
km2_West.Brem=581.7
km2_East.Brem=10074.1
prop.col.West.Brem=km2_West.Brem/(km2_West.Brem+km2_East.Brem)
prop.col.East.Brem=1-prop.col.West.Brem
East.Bremer_combined=round(Tot.mort_combined*prop.col.East.Brem)
East.Bremer_ASL=  round(Tot.mort_ASL*prop.col.East.Brem)
West.Bremer_combined= round(Tot.mort_combined*prop.col.West.Brem)
West.Bremer_ASL= round(Tot.mort_ASL*prop.col.West.Brem)
  
obs_annual_mortality = c(0, 0, West.Bremer_combined, East.Bremer_combined)   #closed fishery in West Coast
names(obs_annual_mortality)=Management.zones

obs_annual_mortality2 = c(0, 0, West.Bremer_ASL, East.Bremer_ASL)   #only considering ASLs
names(obs_annual_mortality)=Management.zones

cryptic_scalar = c(1.1, 1.1, 1.1, 1.1) # proportional increase in mortality due to unobserved drop-outs 
                                # some evidence of unobserved drop outs from Braccini et al 2024
names(cryptic_scalar)=Management.zones

#combine data
zone_inputs <- tibble(management_zone = Management.zones,
                      region = sub(" -.*", "", Management.zones),
                      hist_pups = Historical.pup.count, 
                      dbca_contemp_pups = dbca_contemp_pups,
                      obs_annual_mortality = obs_annual_mortality,
                      cryptic_scalar = cryptic_scalar) 
zone_inputs <- zone_inputs %>%
                mutate(active_base_pups = coalesce(dbca_contemp_pups, hist_pups), # Use contemporary count if available, otherwise fallback to historical
                data_source = if_else(!is.na(dbca_contemp_pups), "DBCA Contemporary", "Historical Baseline"),
                est_total_mortality = obs_annual_mortality * cryptic_scalar)


# 2. ABUNDANCE SCENARIOS & SENSITIVITY PARAMETERS -------------------------
# Define plausible abundance trajectory multipliers relative to active_base_pups
# (e.g., if baseline is 10 years old, -2%/yr ~ 0.82; +1%/yr ~ 1.10)
abundance_scenarios <- tibble(abundance_scenario = factor(c("Pessimistic (-20%)", "Status Quo (0%)", "Optimistic (+10%)"),
                                                          levels = c("Pessimistic (-20%)", "Status Quo (0%)", "Optimistic (+10%)")),
                              abundance_mult = c(0.80, 1.00, 1.10))

# Biological and management sensitivity grid
param_grid <- expand_grid(pup_multiplier = c(3.8, 4.3, 4.8),  # Pup-to-total population conversion (Gales et al. (1994), Goldsworthy & Page (2007))
                          cv = c(0.20, 0.40),                 # Survey uncertainty (Goldsworthy & Page (2007))
                          r_max = c(0.06, 0.09, 0.12),        # Max net productivity (17.5-mo breeding cycle vs default) (Goldsworthy & Page (2007)).
                                                                # Wade (1998) established rmax = 0.12 (12% per year) as the standard default maximum net productivity rate for pinnipeds, based on species that breed annually (12-month cycle)
                                                                # Lower & Mid Bounds (\(0.06, 0.09\)): Because N. cinerea has a unique ~17.5-month supra-annual breeding cycle (roughly two breeding seasons every three years, or \(12 / 17.5 \approx 0.686\) of an annual breeder's reproductive rate), Goldsworthy & Page (2007) and Goldsworthy et al. (2010) highlighted that the standard 0.12 pinniped default overestimates the species' intrinsic recovery capacity. Scaling \(0.12 \times (12 / 17.5)\) yields \(\approx 0.082\), while demographic matrix models for N. cinerea have estimated maximum intrinsic growth rates closer to 0.05–0.06 (and observed regional trends are often flat or negative). Testing 0.06, 0.09, and 0.12 spans empirically constrained slow growth through to the standard pinniped default
                          f_r = c(0.1, 0.2, 0.5))             # Recovery factor (0.1 = EPBC Endangered standard)
#• (f_r = 0.1\): Under Wade & Angliss (1997) and Taylor et al. (2003), \(F_r = 0.1\) is the mandatory default recovery factor for Endangered stocks. It ensures that human-caused mortality does not delay recovery time by more than 10% compared to zero mortality. Because N. cinerea is listed as Endangered under Australia's Environment Protection and Biodiversity Conservation Act 1999 (EPBC Act) (see the DCCEEW Recovery Plan), Goldsworthy & Page (2007) and Goldsworthy et al. (2010) applied \(F_r = 0.1\) as the primary conservation benchmark.
#• (f_r = 0.2\text{ and }0.5\): In Wade (1998) and Taylor et al. (2003), \(F_r = 0.5\) is the standard default for depleted, threatened, or unknown-status stocks (and was Wade's primary "bias trial" benchmark), while \(F_r = 0.2\) represents an intermediate buffer often evaluated in Australian fisheries risk assessments (such as AFMA's Australian Sea Lion Management Strategy) when contrasting strict Endangered recovery targets against less conservative management thresholds.
#• Wade, P. R., & Angliss, R. P. (1997). Guidelines for Assessing Marine Mammal Stocks: Report of the GAMMS Workshop. NOAA Technical Memorandum NMFS-OPR-12.
#• Taylor, B. L., Scott, M., Heyning, J. E., & Barlow, J. (2003). Suggested Guidelines for Recovery Factors for Endangered Marine Mammals under the Marine Mammal Protection Act. (Available via NOAA/AEWG).


# 3. PBR with SENSITIVITY ANALYSIS -----------------------------------------
pbr_results <- zone_inputs %>%
  crossing(abundance_scenarios) %>%
  crossing(param_grid) %>%
  mutate(
    scenario_pups = active_base_pups * abundance_mult,
    n_total = scenario_pups * pup_multiplier,
    
    # Standard Wade (1998) N_min formula (20th percentile of log-normal distribution)
    n_min = n_total / exp(0.842 * sqrt(log(1 + cv^2))),
    
    # Potential Biological Removal (PBR)
    pbr = n_min * (0.5 * r_max) * f_r,
    
    # Risk ratio: Estimated Fishery Mortality / PBR (> 1.0 exceeds sustainable limit)
    risk_ratio = est_total_mortality / pbr,
    exceeds_pbr = est_total_mortality > pbr
  )

# Summary table by Management Zone, Abundance Scenario, and Recovery Factor (F_R)
pbr_summary <- pbr_results %>%
  group_by(region, management_zone, data_source, abundance_scenario, f_r, 
           obs_annual_mortality, est_total_mortality) %>%
  summarise(
    pbr_median = median(pbr),
    pbr_q10 = quantile(pbr, 0.10),
    pbr_q90 = quantile(pbr, 0.90),
    prob_exceedance = mean(exceeds_pbr) * 100, # % of parameter combinations exceeded
    .groups = "drop"
  )

print(pbr_summary, n = 24)


# 4. VISUALIZE MANAGEMENT TRADE-OFFS ------------------------------------
# Compares PBR distributions across F_R policy choices and abundance scenarios
# against observed (dashed) and cryptic-adjusted (solid) fishery mortalities

ggplot(pbr_results, aes(x = abundance_scenario, y = pbr, fill = factor(f_r))) +
  geom_boxplot(alpha = 0.75, outlier.size = 1, position = position_dodge(width = 0.8)) +
  # Solid red line: Cryptic-adjusted total estimated fishery mortality
  geom_hline(aes(yintercept = est_total_mortality, linetype = "Total Est. Mortality (Cryptic-Adjusted)"),
    color = "#D55E00", linewidth = 0.9) +
  # Dashed dark grey line: Raw observed/logbook mortality
  geom_hline(aes(yintercept = obs_annual_mortality, linetype = "Raw Logbook/Observer Mortality"),
    color = "#333333",linewidth = 0.8) +
  facet_wrap(~ management_zone, scales = "free_y", ncol = 2) +
  scale_fill_manual(name = "Recovery Factor (F_R)",
                    values = c("0.1" = "#0072B2", "0.2" = "#56B4E9", "0.5" = "#E69F00"),
                    labels = c("0.1" = "0.1 (EPBC Endangered Standard)",
                               "0.2" = "0.2 (Intermediate)",
                               "0.5" = "0.5 (Depleted Default)")) +
  scale_linetype_manual(name = "Fishery Interaction Benchmark",
                        values = c("Total Est. Mortality (Cryptic-Adjusted)" = "solid",
                                   "Raw Logbook/Observer Mortality" = "dashed")) +
  labs(title = "Australian Sea Lion PBR Sensitivity & Fishery Mortality Trade-Offs by Zone",
       subtitle = "Boxplots show PBR spread across R_max (0.06–0.12), pup multipliers (3.8–4.8), and CV (0.2–0.4)",
       x = "Abundance Scenario (Relative to Active Baseline)",
       y = "Annual Allowable / Estimated Mortalities (Individuals / Year)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        legend.box = "vertical",
        strip.background = element_rect(fill = "#F0F4F8"),
        strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank())




# 5. EFFORT-SCALING & SPATIAL CLOSURE MODULE (TARGET: F_R = 0.1) --------
# Models linear reductions in effective gillnet exposure (effort cuts or 
# spatial foraging closures) from 0% (Status Quo) to 100% (Full Closure).

# Also add NON-LINEAR SPATIAL CLOSURE & EFFORT-SCALING MODULE (TARGET: F_R = 0.1)
# Models remaining interaction risk as a power function of spatial closure:
#   remaining_exposure = (1 - area_closed_prop)^gamma
#
# Gamma calibration:
#   gamma = 1.00 -> Uniform effort cut (20% cut = 20% mortality drop)
#   gamma = 2.75 -> Moderate core foraging concentration (20% closure ~ 46% drop)
#   gamma = 5.40 -> Steep colony-buffer concentration (20% closure ~ 70% drop)
pbr_fr01 <- pbr_results %>%
  filter(f_r == 0.1)

# Define closure / effort reduction steps (0% to 100% in 5% increments for smooth curves)
closure_steps <- tibble(
  area_closed_pct = seq(0, 100, by = 5),
  area_closed_prop = area_closed_pct / 100
)

# Define spatial concentration curves (steepness parameter gamma)
spatial_curves <- tibble(
  management_lever = factor(
    c(
      "Uniform Effort Cut (Linear, gamma = 1.0)",
      "Moderate Core Closure (gamma = 2.75)",
      "Steep Colony Buffer Closure (gamma = 5.4)"
    ),
    levels = c(
      "Uniform Effort Cut (Linear, gamma = 1.0)",
      "Moderate Core Closure (gamma = 2.75)",
      "Steep Colony Buffer Closure (gamma = 5.4)"
    )
  ),
  gamma = c(1.0, 2.75, 5.40)
)

# Evaluate risk across parameter grid, closure %, and spatial concentration curve
spatial_scaling_results <- pbr_fr01 %>%
  crossing(closure_steps) %>%
  crossing(spatial_curves) %>%
  mutate(
    # Non-linear decay of interaction risk as inner foraging zones are closed
    remaining_exposure = (1 - area_closed_prop)^gamma,
    mortality_reduction_pct = (1 - remaining_exposure) * 100,
    scaled_mortality = est_total_mortality * remaining_exposure,
    exceeds_pbr = scaled_mortality > pbr
  )

# Summary table across zones, abundance scenarios, management levers, and closure %
spatial_summary <- spatial_scaling_results %>%
  group_by(
    region, management_zone, abundance_scenario, management_lever,
    area_closed_pct, mortality_reduction_pct, scaled_mortality
  ) %>%
  summarise(
    pbr_median = median(pbr),
    pbr_q10 = quantile(pbr, 0.10),
    pbr_q90 = quantile(pbr, 0.90),
    prob_exceedance = mean(exceeds_pbr) * 100,
    .groups = "drop"
  )

# Decision table: Minimum % of fishing area closed (or effort cut) required to
# reduce exceedance probability to <= 20% under the F_R = 0.1 threshold
required_closures <- spatial_summary %>%
  filter(prob_exceedance <= 20) %>%
  group_by(management_zone, abundance_scenario, management_lever) %>%
  slice_min(area_closed_pct, n = 1, with_ties = FALSE) %>%
  select(
    management_zone,
    abundance_scenario,
    management_lever,
    min_area_closed_pct = area_closed_pct,
    achieved_mort_cut_pct = mortality_reduction_pct,
    resulting_mortality = scaled_mortality,
    pbr_median
  )

print(required_closures, n = 36)



# 6. VISUALIZE LINEAR VS. NON-LINEAR SPATIAL CLOSURE TRADE-OFFS ---------


ggplot(spatial_summary, aes(x = area_closed_pct)) +
  # Shaded ribbon: 10th to 90th percentile of PBR (F_R = 0.1) across biological grid
  geom_ribbon(
    aes(ymin = pbr_q10, ymax = pbr_q90, fill = abundance_scenario),
    alpha = 0.18
  ) +
  # Horizontal lines: Median PBR (F_R = 0.1) by abundance scenario
  geom_line(
    aes(y = pbr_median, color = abundance_scenario),
    linewidth = 0.9
  ) +
  # Black curves: Scaled mortality under linear vs. non-linear spatial closures
  geom_line(
    aes(y = scaled_mortality, linetype = management_lever),
    color = "#111111",
    linewidth = 1.0
  ) +
  facet_wrap(~ management_zone, scales = "free_y", ncol = 2) +
  scale_x_continuous(breaks = seq(0, 100, by = 20)) +
  scale_color_manual(
    name = "Abundance Scenario (Median PBR, F_R = 0.1)",
    values = c(
      "Pessimistic (-20%)" = "#D55E00",
      "Status Quo (0%)" = "#0072B2",
      "Optimistic (+10%)" = "#009E73"
    )
  ) +
  scale_fill_manual(
    name = "Abundance Scenario (10th–90th %ile)",
    values = c(
      "Pessimistic (-20%)" = "#D55E00",
      "Status Quo (0%)" = "#0072B2",
      "Optimistic (+10%)" = "#009E73"
    )
  ) +
  scale_linetype_manual(
    name = "Management Lever (Foraging Density Curve)",
    values = c(
      "Uniform Effort Cut (Linear, gamma = 1.0)" = "dotted",
      "Moderate Core Closure (gamma = 2.75)" = "dashed",
      "Steep Colony Buffer Closure (gamma = 5.4)" = "solid"
    )
  ) +
  labs(
    title = "Spatial Closure Efficiency vs. Uniform Effort Cuts Against PBR (F_R = 0.1)",
    subtitle = "Non-linear curves reflect concentrated sea lion foraging near colonies (gamma = 5.4: 20% closure cuts mortality by 70%)",
    x = "Percentage of Fishing Ground Closed / Effort Removed (%)",
    y = "Annual Mortalities (Individuals / Year)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    strip.background = element_rect(fill = "#F0F4F8"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )


# 7. HELPER FUNCTION: CALIBRATE GAMMA FROM EMPIRICAL SPATIAL / T --------
# Fits the power-decay curve: remaining_risk = (1 - area_closed_prop)^gamma
#
# Inputs:
#   spatial_df: Data frame ordered from closest to colony (inner) to furthest (outer)
#   effort_col: Name of column with fishing effort (e.g., km-gillnet hours) or area
#   interactions_col: Name of column with sea lion interactions or telemetry density


calibrate_gamma <- function(spatial_df, effort_col, interactions_col) {
  df <- spatial_df %>%
    arrange(distance_km) %>%
    mutate(
      cum_effort_prop = cumsum(.data[[effort_col]]) / sum(.data[[effort_col]]),
      cum_int_prop = cumsum(.data[[interactions_col]]) / sum(.data[[interactions_col]]),
      rem_area = 1 - cum_effort_prop,
      rem_risk = 1 - cum_int_prop
    ) %>%
    # Exclude exact 0 and 1 boundary points for log-linear regression
    filter(rem_area > 0.01 & rem_area < 0.99 & rem_risk > 0.001)
  
  # Fit zero-intercept log-linear model: log(rem_risk) = gamma * log(rem_area)
  fit <- lm(log(rem_risk) ~ 0 + log(rem_area), data = df)
  gamma_est <- as.numeric(coef(fit)[1])
  r_sq <- summary(fit)$r.squared
  
  message(sprintf("Estimated gamma = %.2f (R-squared = %.3f)", gamma_est, r_sq))
  return(list(gamma = gamma_est, r_squared = r_sq, model = fit, curve_data = df))
}

# --- Example calibration using dummy distance-band logbook/telemetry data ---
dummy_spatial_bands <- tibble(
  distance_km = c(5, 10, 20, 35, 50, 75, 100),
  effort_units = c(80, 120, 200, 250, 180, 110, 60),        # Effort per distance band
  sea_lion_interactions = c(3.2, 2.5, 1.8, 0.9, 0.4, 0.15, 0.05) # Interactions/density
)

emp_fit <- calibrate_gamma(dummy_spatial_bands, "effort_units", "sea_lion_interactions")
gamma_empirical <- emp_fit$gamma



# 8. SPATIAL CLOSURE & EFFORT-DISPLACEMENT MODULE (TARGET: F_R = 0 --------
# Models effort reallocation when spatial closures occur without effort caps:
#   - d = proportion of displaced effort redistributed onto open grounds (0 to 1)
#   - Remaining open area proportion = (1 - p)
#   - Total effort in open area increases by factor: 1 + d * (p / (1 - p))
#   - Remaining mortality = base_mort * (1 - p)^gamma * [1 + d * (p / (1 - p))]


# Stop at 95% closure to avoid division by zero at 100% displacement
closure_steps <- tibble(
  area_closed_pct = seq(0, 95, by = 5),
  p = area_closed_pct / 100
)

# Compare your empirical gamma against a steep theoretical colony buffer
spatial_curves <- tibble(
  curve_label = c(
    sprintf("Empirical Fit (gamma = %.2f)", gamma_empirical),
    "Steep Colony Buffer (gamma = 5.40)"
  ),
  gamma = c(gamma_empirical, 5.40)
)

# Effort displacement scenarios:
#   0%   = Displaced effort is retired (accompanied by proportional effort cap)
#   50%  = Half of displaced effort relocates to remaining open fishing grounds
#   100% = Full effort displacement (zero total effort reduction; pure spatial shift)
displacement_scenarios <- tibble(
  displacement_scenario = factor(
    c(
      "0% Displacement (Effort Retired)",
      "50% Displacement (Partial Reallocation)",
      "100% Displacement (No Effort Cap)"
    ),
    levels = c(
      "0% Displacement (Effort Retired)",
      "50% Displacement (Partial Reallocation)",
      "100% Displacement (No Effort Cap)"
    )
  ),
  d = c(0.0, 0.5, 1.0)
)

# Run full spatial + displacement risk model
displacement_results <- pbr_fr01 %>%
  crossing(closure_steps) %>%
  crossing(spatial_curves) %>%
  crossing(displacement_scenarios) %>%
  mutate(
    # Base risk remaining in open habitat before effort crowding
    base_rem_risk = (1 - p)^gamma,
    # Effort crowding multiplier in the remaining open area (1 - p)
    open_area_effort_mult = 1 + d * (p / (1 - p)),
    # Net remaining exposure after displaced effort piles into open grounds
    net_remaining_exposure = base_rem_risk * open_area_effort_mult,
    scaled_mortality = est_total_mortality * net_remaining_exposure,
    exceeds_pbr = scaled_mortality > pbr
  )

# Summarize across biological uncertainty
displacement_summary <- displacement_results %>%
  group_by(
    region, management_zone, abundance_scenario, curve_label,
    displacement_scenario, area_closed_pct, scaled_mortality
  ) %>%
  summarise(
    pbr_median = median(pbr),
    pbr_q10 = quantile(pbr, 0.10),
    pbr_q90 = quantile(pbr, 0.90),
    prob_exceedance = mean(exceeds_pbr) * 100,
    .groups = "drop"
  )

# Decision table: Minimum closure % needed for <= 20% exceedance probability
required_closures_disp <- displacement_summary %>%
  filter(prob_exceedance <= 20) %>%
  group_by(management_zone, abundance_scenario, curve_label, displacement_scenario) %>%
  slice_min(area_closed_pct, n = 1, with_ties = FALSE) %>%
  select(
    management_zone,
    abundance_scenario,
    curve_label,
    displacement_scenario,
    min_area_closed_pct = area_closed_pct,
    resulting_mortality = scaled_mortality,
    pbr_median
  )

print(required_closures_disp, n = 48)

# 9. VISUALIZE EFFORT DISPLACEMENT PENALTY (FOCUSED ON EMPIRICAL G --------
plot_data <- displacement_summary %>%
  filter(curve_label == sprintf("Empirical Fit (gamma = %.2f)", gamma_empirical))

ggplot(plot_data, aes(x = area_closed_pct)) +
  geom_ribbon(
    aes(ymin = pbr_q10, ymax = pbr_q90, fill = abundance_scenario),
    alpha = 0.18
  ) +
  geom_line(
    aes(y = pbr_median, color = abundance_scenario),
    linewidth = 0.9
  ) +
  geom_line(
    aes(y = scaled_mortality, linetype = displacement_scenario),
    color = "#111111",
    linewidth = 1.0
  ) +
  facet_wrap(~ management_zone, scales = "free_y", ncol = 2) +
  scale_x_continuous(breaks = seq(0, 90, by = 15)) +
  scale_color_manual(
    name = "Abundance Scenario (Median PBR, F_R = 0.1)",
    values = c(
      "Pessimistic (-20%)" = "#D55E00",
      "Status Quo (0%)" = "#0072B2",
      "Optimistic (+10%)" = "#009E73"
    )
  ) +
  scale_fill_manual(
    name = "Abundance Scenario (10th–90th %ile)",
    values = c(
      "Pessimistic (-20%)" = "#D55E00",
      "Status Quo (0%)" = "#0072B2",
      "Optimistic (+10%)" = "#009E73"
    )
  ) +
  scale_linetype_manual(
    name = "Effort Displacement Assumption",
    values = c(
      "0% Displacement (Effort Retired)" = "solid",
      "50% Displacement (Partial Reallocation)" = "dashed",
      "100% Displacement (No Effort Cap)" = "dotted"
    )
  ) +
  labs(
    title = sprintf("Impact of Effort Displacement on Spatial Closure Effectiveness (Empirical gamma = %.2f)", gamma_empirical),
    subtitle = "Compares spatial closures with retired effort (solid) vs. effort reallocating onto open grounds (dashed/dotted)",
    x = "Percentage of Inner Foraging Ground Closed (%)",
    y = "Annual Mortalities (Individuals / Year)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    strip.background = element_rect(fill = "#F0F4F8"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )