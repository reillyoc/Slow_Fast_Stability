# Functional Response Data with Coblentz Assumptions

# Author(s): Reilly O'Connor
# Version: 2026-23-06


# Load Pkgs
library(tidyverse)
library(brms)
library(tidybayes)
library(bayesplot)
library(loo)
library(performance)
library(cowplot)

# load data
forage <- read.csv("../Slow_Fast_Stability/R/Data/coblentz_etal_2025_forage_modified.csv", header = T) %>% 
  filter(Fittted.h..day. > 1e-6)

colnames(forage)[c(43,46)] <- c('Obs_a', 'Obs_h')

##### Looking at consumer 'rmax' and interaction strengths (Calculated as Gilbert/Nilsson) #####
#assume a constant conversion efficiency...
forage_IS <- forage %>%
  mutate(handling = Obs_h/Mass_g,
         clearance = Obs_a/Mass_g,
         clearance_yi = Obs_a/PredMass_g,
         handling_yi = Obs_h*PredMass_g/Mass_g,
         jmax_obs = 1/handling_yi,
         clearance_yi_pred = X.Type2a_median./PredMass_g,
         handling_yi_pred = X.Type2h_median.*PredMass_g/Mass_g,
         jmax_pred = 1/handling_yi_pred,
         amax_obs = 1/handling,
         a_h_obs = clearance * handling,
         b_obs = 1/a_h_obs,
         eff = 0.80,
         E = 14,
         Mn = Mass_g,
         Mp = PredMass_g,
         m = (PredMetabolism/E),
         X = m/PredMass_g,
         a_obs = clearance,
         h_obs = handling,
         a_yi = clearance_yi,
         h_yi = handling_yi,
         b_yi = 1/(clearance_yi*handling_yi),
         b_yi_pred = 1/(clearance_yi_pred*handling_yi_pred),
         K = PreyAbundance_90*Mass_g) %>%
  mutate(# IS_yi = K * a_yi * (((eff)/(m/PredMass_g)) - h_yi),
    # IS_obs = K * a_obs * (((eff)/(m)) - h_obs),
    IS_obs = K * ((jmax_obs * eff) - X) / (X * b_yi),
    IS_pred = K * ((jmax_pred * eff) - X) / (X * b_yi),
    max_consump = jmax_obs * K * eff,
    IS_pred_2 = (Mp/Mn) * ((eff * jmax_obs / X) - X/X),
    # growth_yi = ((eff*jmax_obs) - (m)),
    # rmax_yi = (growth_yi/Mp),
    eco_scope = b_yi/K,
    rmax_met = eff*jmax_obs/X,
    growth_obs = ((eff*jmax_obs) - (X)),
    rmax_obs = (growth_obs)) %>%
  filter(IS_obs > 0 & rmax_obs > 0 & IS_pred > 0
         # & IS_yi > 0 & rmax_yi > 0
  ) %>%
  # filter(! Dim == 2.5) %>%
  mutate(log_pred_body_size = log10(Predator.mass..mg.),
         log_prey_body_size = log10(Prey.mass..mg.),
         log_size_ratio = log10(Predator.mass..mg./Prey.mass..mg.),
         log_K = log10(K),
         log_b_yi = log10(b_yi),
         log_a_obs = log10(a_obs),
         log_h_obs = log10(h_obs),
         log_amax_obs = log10(amax_obs),
         log_jmax_obs = log10(jmax_obs),
         log_X = log10(X),
         log_max_consump = log10(max_consump),
         log_IS_obs = log10(IS_obs),
         log_IS_pred = log10(IS_pred),
         log_IS_obs_mass = log10(IS_obs/Mass_g),
         log_IS_pred_2 = log10(IS_pred_2),
         log_eco_scope = log10(eco_scope),
         log_rmax_met = log10(rmax_met),
         # log_IS_yi = log10(IS_yi),
         # log_IS_Nils_obs = log10(IS_Nils_obs),
         # log_growth_yi = log10(growth_yi),
         # log_rmax_yi = log10(rmax_yi),
         log_growth_obs = log10(growth_obs),
         log_rmax_obs = log10(rmax_obs)) %>%
  filter(log_b_yi < 4)

forage_IS_vertebrates <- forage_IS %>%
  filter(Dim == 2) %>%
  mutate(Dim = as.factor(Dim),
         Habitat = as.factor(Habitat),
         Vert.invert = as.factor(Vert.invert),
         Vert.invert.1 = as.factor(Vert.invert.1),
         VertPair = interaction(Vert.invert, Vert.invert.1, sep = "_")) %>%
  filter(!(Data.set == 1954 | Data.set == 1957)) %>%
  filter(! (Major.grouping.1.1 == "Mammal"| Major.grouping.1.1 == "Bird"))

unique(forage_IS_vertebrates$Data.set)
unique(forage_IS_vertebrates$Major.grouping.1.1)

##### BRMS regression models #####
##### Predator Body Size - Rmax #####
priors <- c(
  set_prior("normal(0, 1)", class = "b"),          
  set_prior("normal(0, 2)", class = "Intercept"),  
  set_prior("student_t(3, 0, 1)", class = "sigma") 
)

rmx_pred_bs <- brm(
  formula = log_rmax_obs ~ log_pred_body_size,
  data = forage_IS_vertebrates,
  prior = priors,
  backend = 'cmdstanr',
  family = gaussian(),
  chains = 4, cores = 4,
  warmup = 2000, iter = 4000,
  control = list(adapt_delta = 0.95),
  sample_prior = "yes",
  save_pars = save_pars(all = TRUE)
)

loo_rmx_pred_bs <- loo(rmx_pred_bs)
loo_rmx_pred_bs

r2_bayes(rmx_pred_bs, ci = 0.89)

rmx_pred_bs
pp_check(rmx_pred_bs, ndraws = 100)
bayes_R2(rmx_pred_bs, probs = c(0.055, 0.945))
summary(rmx_pred_bs, prob = 0.89)
# plot(rmx_pred_bs)

#Plot predicted rmax
df_pred_rmx <- tibble(
  log_pred_body_size = seq(min(forage_IS_vertebrates$log_pred_body_size),
                           max(forage_IS_vertebrates$log_pred_body_size),
                           length.out = 200)
)

epred_draws_rmx <- add_epred_draws(rmx_pred_bs, newdata = df_pred_rmx)

gg_rmx_bs <- ggplot(epred_draws_rmx, aes(x = log_pred_body_size, y = .epred)) +
  geom_point(data = forage_IS_vertebrates, 
             aes(x = log_pred_body_size, y = log_rmax_obs), size = 2.5, 
             # stroke = 0.5, shape = 21,
             color = "black", #fill = "aliceblue",
             alpha = 0.15) +
  stat_lineribbon(.width = 0.89, alpha = 0.65, linewidth = 2.0,
                  color = "blue3", fill = "grey") +
  labs(x = "Log Predator Body Size (mg)", 
       y = "Log Growth Potential (rmax)") +
  scale_y_continuous(breaks = scales::pretty_breaks()) +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  theme_bw(base_size = 14) +
  theme(legend.position = "none")

gg_rmx_bs

##### Interaction Strength - Rmax #####
IS_pred_rmax <- brm(
  formula = log_IS_obs ~ log_rmax_obs,
  data = forage_IS_vertebrates,
  prior = priors,
  backend = 'cmdstanr',
  family = gaussian(),
  chains = 4, cores = 4,
  warmup = 2000, iter = 4000,
  control = list(adapt_delta = 0.95),
  sample_prior = "yes",
  save_pars = save_pars(all = TRUE)
)

loo_IS_pred_rmax <- loo(IS_pred_rmax)
loo_IS_pred_rmax

r2_bayes(IS_pred_rmax, ci = 0.89)
pp_check(IS_pred_rmax, ndraws = 100)
bayes_R2(IS_pred_rmax, probs = c(0.055, 0.945))
summary(IS_pred_rmax, prob = 0.89)
# plot(IS_pred_rmax)

#Plot predicted IS ~ rmax
df_pred_IS <- tibble(
  log_rmax_obs = seq(min(forage_IS_vertebrates$log_rmax_obs),
                     max(forage_IS_vertebrates$log_rmax_obs),
                     length.out = 200)
)

epred_draws_IS <- add_epred_draws(IS_pred_rmax, newdata = df_pred_IS)

gg_IS_rmax <- ggplot(epred_draws_IS, aes(x = log_rmax_obs, y = .epred)) +
  geom_point(data = forage_IS_vertebrates,
             aes(x = log_rmax_obs, y = log_IS_obs), size = 2.5, 
             # stroke = 0.5, shape = 21,
             color = "black", #fill = "aliceblue",
             alpha = 0.15) +
  stat_lineribbon(.width = 0.89, alpha = 0.65, linewidth = 2.0,
                  color = "blue3", fill = "grey") +
  labs(x = "Log Growth Potential (rmax)",
       y = "Log Relative Energy Flux (IS)") +
  scale_y_continuous(breaks = scales::pretty_breaks()) +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  theme_bw(base_size = 14) +
  theme(legend.position = "none")

gg_IS_rmax


#Figure S1
gg_rmax_IS_grid <- plot_grid(gg_rmx_bs, gg_IS_rmax, 
                             align = "hv", nrow = 1,
                             labels = c("a", "b"))
gg_rmax_IS_grid

##### Interaction Strength - Consumer Body Size #####
IS_pred_size <- brm(
  formula = log_IS_obs ~ log_pred_body_size,
  data = forage_IS_vertebrates,
  prior = priors,
  backend = 'cmdstanr',
  family = gaussian(),
  chains = 4, cores = 4,
  warmup = 2000, iter = 4000,
  control = list(adapt_delta = 0.95),
  sample_prior = "yes",
  save_pars = save_pars(all = TRUE)
)

loo_IS_pred_size <- loo(IS_pred_size)
loo_IS_pred_size

r2_bayes(IS_pred_size, ci = 0.89)
pp_check(IS_pred_size, ndraws = 100)
bayes_R2(IS_pred_size, probs = c(0.055, 0.945))
summary(IS_pred_size, prob = 0.89)
# plot(IS_pred_size)

#Plot predicted IS ~ rmax
df_pred_IS_size <- tibble(
  log_pred_body_size = seq(min(forage_IS_vertebrates$log_pred_body_size),
                           max(forage_IS_vertebrates$log_pred_body_size),
                           length.out = 200)
)

epred_draws_IS_size <- add_epred_draws(IS_pred_size, newdata = df_pred_IS_size)

gg_IS_predsize <- ggplot(epred_draws_IS_size, aes(x = log_pred_body_size, y = .epred)) +
  geom_point(data = forage_IS_vertebrates,
             aes(x = log_pred_body_size, y = log_IS_obs), size = 2.5,
             # stroke = 0.5, shape = 21,
             color = "black", #fill = "aliceblue",
             alpha = 0.15) +
  stat_lineribbon(.width = 0.89, alpha = 0.65, linewidth = 2.0,
                  color = "blue3", fill = "grey") +
  labs(x = "Log Pred Body Size (g)",
       y = "Log Relative Energy Flux (IS)") +
  scale_y_continuous(breaks = scales::pretty_breaks()) +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  theme_bw(base_size = 14) +
  theme(legend.position = "none")

gg_IS_predsize

##### Interaction Strength - Body Size Ratio #####
IS_size_ratio <- brm(
  formula = log_IS_obs ~ log_size_ratio,
  data = forage_IS_vertebrates,
  prior = priors,
  backend = 'cmdstanr',
  family = gaussian(),
  chains = 4, cores = 4,
  warmup = 2000, iter = 4000,
  control = list(adapt_delta = 0.95),
  sample_prior = "yes",
  save_pars = save_pars(all = TRUE)
)

loo_IS_size_ratio <- loo(IS_size_ratio)
loo_IS_size_ratio

r2_bayes(IS_size_ratio, ci = 0.89)
pp_check(IS_size_ratio, ndraws = 100)
bayes_R2(IS_size_ratio, probs = c(0.055, 0.945))
summary(IS_size_ratio, prob = 0.89)
# plot(IS_size_ratio)

#Plot predicted IS ~ size ratio
df_pred_IS_ratio <- tibble(
  log_size_ratio = seq(min(forage_IS_vertebrates$log_size_ratio),
                       max(forage_IS_vertebrates$log_size_ratio),
                       length.out = 200)
)

epred_draws_IS_ratio <- add_epred_draws(IS_size_ratio, newdata = df_pred_IS_ratio)

gg_IS_ratio <- ggplot(epred_draws_IS_ratio, aes(x = log_size_ratio, y = .epred)) +
  geom_point(data = forage_IS_vertebrates,
             aes(x = log_size_ratio, y = log_IS_obs), size = 2.5,
             # stroke = 0.5, shape = 21,
             color = "black", #fill = "aliceblue",
             alpha = 0.15) +
  stat_lineribbon(.width = 0.89, alpha = 0.65, linewidth = 2.0,
                  color = "blue3", fill = "grey") +
  labs(x = "Log Predator:Prey Body Size Ratio",
       y = "Log Relative Energy Flux (IS)") +
  scale_y_continuous(breaks = scales::pretty_breaks()) +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  theme_bw(base_size = 14) +
  theme(legend.position = "none")

gg_IS_ratio

##### Interaction Strength - Resource Body Size #####
IS_prey_size <- brm(
  formula = log_IS_obs ~ log_prey_body_size,
  data = forage_IS_vertebrates,
  prior = priors,
  backend = 'cmdstanr',
  family = gaussian(),
  chains = 4, cores = 4,
  warmup = 2000, iter = 4000,
  control = list(adapt_delta = 0.95),
  sample_prior = "yes",
  save_pars = save_pars(all = TRUE)
)

loo_IS_prey_size <- loo(IS_prey_size)
loo_IS_prey_size

r2_bayes(IS_prey_size, ci = 0.89)
pp_check(IS_prey_size, ndraws = 100)
bayes_R2(IS_prey_size, probs = c(0.055, 0.945))
summary(IS_prey_size, prob = 0.89)
# plot(IS_prey_size)

#Plot predicted IS ~ prey body size
df_pred_IS_prey <- tibble(
  log_prey_body_size = seq(min(forage_IS_vertebrates$log_prey_body_size),
                           max(forage_IS_vertebrates$log_prey_body_size),
                           length.out = 200)
)

epred_draws_IS_prey <- add_epred_draws(IS_prey_size, newdata = df_pred_IS_prey)

gg_IS_preysize <- ggplot(epred_draws_IS_prey, aes(x = log_prey_body_size, y = .epred)) +
  geom_point(data = forage_IS_vertebrates,
             aes(x = log_prey_body_size, y = log_IS_obs), size = 2.5,
             # stroke = 0.5, shape = 21,
             color = "black", #fill = "aliceblue",
             alpha = 0.15) +
  stat_lineribbon(.width = 0.89, alpha = 0.65, linewidth = 2.0,
                  color = "blue3", fill = "grey") +
  labs(x = "Log Prey Body Size (mg)",
       y = "Log Relative Energy Flux (IS)") +
  scale_y_continuous(breaks = scales::pretty_breaks()) +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  theme_bw(base_size = 14) +
  theme(legend.position = "none")

gg_IS_preysize

#Figure: IS vs consumer body size, resource body size, and body-size ratio
gg_IS_size_ratio_grid <- plot_grid(gg_IS_predsize, gg_IS_ratio,
                                   align = "hv", nrow = 1,
                                   labels = c("c", "d"))
gg_IS_size_ratio_grid


gg_final_grid <- plot_grid(gg_rmax_IS_grid, gg_IS_size_ratio_grid,
                           nrow = 2, align = 'hv')
gg_final_grid

##### Empirical points on the Yodzis & Innes Fig. 2 stability plane #####
# x-axis: ecological scope y = e * amax / m
# y-axis: R0 / K = b / K
ymax_plot <- max(forage_IS_vertebrates$eco_scope, na.rm = TRUE)
ymax_plot <- max(yi_boundaries$feasibility)
yseq <- 10^seq(log10(1.0001),
               log10(max(forage_IS_vertebrates$rmax_met, na.rm = TRUE)),
               length.out = 1200)
yi_boundaries <- tibble(
  scope = yseq,
  feasibility = yseq - 1,
  hopf = (yseq - 1) / (yseq + 1)
)

yi_empirical_points <- forage_IS_vertebrates %>%
  transmute(
    scope = rmax_met,
    R0_K = eco_scope,
    rmax = rmax_obs,
    log_size_ratio = log_size_ratio
  ) %>%
  filter(is.finite(scope), is.finite(R0_K), scope > 0, R0_K > 0)

ymin_plot <- min(yi_empirical_points$R0_K, na.rm = TRUE)

gg_yi_plane_empirical <- ggplot() +
  geom_ribbon(data = yi_boundaries,
              aes(x = scope, ymin = ymin_plot, ymax = pmin(hopf, ymax_plot)),
              fill = "firebrick", alpha = 0.10) +
  geom_ribbon(data = yi_boundaries,
              aes(x = scope, ymin = pmin(hopf, ymax_plot),
                  ymax = pmin(feasibility, ymax_plot)),
              fill = "steelblue", alpha = 0.10) +
  geom_line(data = yi_boundaries, aes(scope, feasibility), linetype = "dashed") +
  geom_line(data = yi_boundaries, aes(scope, hopf), linewidth = 1) +
  geom_point(data = yi_empirical_points,
             aes(scope, R0_K, size = log_size_ratio),
             shape = 21, fill = "grey20", alpha = 0.55,
             stroke = 0.2) +
  annotate("text", x = 2, y = 0.002, label = "cyclic", colour = "firebrick") +
  annotate("text", x = 100, y = 15, label = "stable", colour = "steelblue") +
  annotate("text", x = 45, y = 1000, label = "no feasible\nequilibrium",
           hjust = 0, colour = "grey40") +
  scale_fill_viridis_c(name = expression(log[10]~"predator:prey"), end = 0.9) +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Ecological scope (y)",
       y = expression(R[0] / K~"  (= b/K)"),
       title = "Empirical functional responses on the Y&I stability plane",
       subtitle = "log scales; solid = Hopf boundary, dashed = feasibility") +
  theme_bw(base_size = 14)

gg_yi_plane_empirical
