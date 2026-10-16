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
         VertPair = interaction(Vert.invert, Vert.invert.1, sep = "_"))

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

# ggsave("../Slow_Fast_Stability/R/Figures/Figure S1 - Bayesian Rmax - Body Size - IS.jpeg", plot = gg_rmax_IS_grid, width = 8, height = 4)

