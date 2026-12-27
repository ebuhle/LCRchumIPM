# Life-cycle overview ========================================================
# S-R parameters
# S-R curves (spawners to smolts)
# Posterior distributions of fecundity, survival and Mmax parameters
# Time series of smolt productivity process errors and SAR
# Conditional age-at-return probabilities

# Plot function
plot_overview <- function(mod, fish_data, cl = 0.9)
{
  n_grid <- 100
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  fpop <- as.numeric(fish_data$pop)
  which_W_pop <- which(!grepl("Hatchery", levels(fish_data$pop)))
  fyear <- as.numeric(factor(fish_data$year))
  ages <- substring(names(select(fish_data, starts_with("n_age"))), 6, 6)
  N_age <- length(ages)
  
  # draws of S-R parameters and states
  draws <- as_draws_rvars(mod, c("mu_E","q","q_F","delta_NG","mu_psi","beta_psi",
                                 "psi","mu_Mmax","Mmax","eta_year_M","sigma_M",
                                 "mu_MS","eta_year_MS","s_MS","mu_p","S")) %>% 
    mutate_variables(alpha = (q %**% mu_E) * q_F * psi[fpop], 
                     zeta_M = as_rvar(stan_mean(mod, "zeta_M")),
                     epsilon_M = sigma_M * zeta_M,
                     error_M = eta_year_M[fyear] + epsilon_M,
                     s_hat_MS = rilogit(rlogit(mu_MS) + eta_year_MS))
  
  # data and states
  dat <- fish_data %>% 
    mutate(S = median(draws$S), SA = S/A, 
           alpha = draws$alpha, Mmax = draws$Mmax[fpop],
           error_M = draws$error_M, s_MS = draws$s_MS) %>% 
    filter(pop_type == "natural") %>% 
    mutate(pop = droplevels(pop), SA_max = quantile(S/A, 0.9, na.rm = TRUE)                                                                           )
  
  # pop-level S-R curves
  dat_pop <- dat %>% group_by(pop) %>% 
    summarize(SA_max = unique(SA_max), 
              alpha = rvar_median(alpha, na.rm = TRUE), 
              Mmax = unique(Mmax), .groups = "keep") %>% 
    reframe(SA_grid = seq(0, SA_max, length = n_grid), 
            alpha = alpha, Mmax = Mmax) %>% 
    mutate(M = SR(mod$SR_fun, alpha = alpha, Rmax = Mmax, S = SA_grid) / 1000) %>% # mil/km
    pivot_wider(id_cols = SA_grid, names_from = pop, values_from = M) %>% 
    select(-SA_grid)
  
  # ESU-level S-R curves
  dat_ESU <- dat %>% 
    summarize(SA_max = unique(SA_max), mu_alpha = rvar_mean(log(alpha))) %>% 
    reframe(SA_grid = seq(0, SA_max, length = n_grid),
            mu_alpha = mu_alpha, mu_Mmax = draws$mu_Mmax) %>% 
    mutate(M = SR(mod$SR_fun, alpha = exp(mu_alpha), Rmax = exp(mu_Mmax),
                  S = SA_grid) / 1000) # mil/km
  
  # annual states
  dat_year <- data.frame(year = sort(unique(fish_data$year)),
                         eta_year_M = draws$eta_year_M,
                         s_hat_MS = draws$s_hat_MS)
  
  # colors
  c1 <- "slategray4"
  c1t <- alpha(c1, 0.7)
  c1tt <- alpha(c1, 0.5)
  ac <- viridis(length(ages), end = 0.8, direction = -1, alpha = 0.5) 
  
  par(mfrow = c(2,4), mar = c(5.1,5.1,1,0.5), oma = c(0,0,0,1))
  
  # Fecundity by age
  dd_E <- apply(draws_of(draws$mu_E), 2, density)
  
  plot(dd_E[[1]]$x, dd_E[[1]]$y, pch = "", las = 1, cex.axis = 1.2, cex.lab = 1.5,
       xlab = bquote("Mean fecundity (" * mu[italic(E)] * ")"), ylab = NA, 
       xlim = range(sapply(dd_E, function(m) m$x)),
       ylim = range(sapply(dd_E, function(m) m$y))*1.02,
       xaxs = "i", yaxs = "i", yaxt = "n")
  for(a in 1:N_age)
    polygon(dd_E[[a]], col = ac[a], border = NA)
  title(ylab = "Probability density", line = 1, cex.lab = 1.5)
  text(par("usr")[1], par("usr")[4], adj = c(-1,1.5), "A", cex = 1.5)
  legend("topright", paste("age", ages, "  "), cex = 1.2, fill = ac, border = NA,
         bty = "n", inset = c(-0.05,0))
  
  # Non-green female fecundity discount
  dd_NG <- density(draws_of(draws$delta_NG))
  
  plot(dd_NG, type = "n", las = 1, cex.axis = 1.2, cex.lab = 1.5,
       xlab = bquote("Non-green fecundity discount (" * delta[NG] * ")"), 
       ylab = NA, main = NA, xlim = c(0,1), ylim = range(dd_NG$y)*1.02, 
       xaxs = "i", yaxs = "i", yaxt = "n", xpd = NA)
  polygon(dd_NG, col = c1tt, border = NA)
  title(ylab = "Probability density", line = 1, cex.lab = 1.5)
  text(par("usr")[1], par("usr")[4], adj = c(-1,1.5), "B", cex = 1.5)
  
  # psi
  dd_ESU <- density(draws_of(draws$mu_psi))
  dd_pop <- apply(draws_of(draws$psi), 2, density)
  
  plot(dd_ESU$x, dd_ESU$y, pch = "", lwd = 3, col = c1, las = 1, 
       xaxs = "i", yaxs = "i", yaxt = "n", xpd = NA, cex.axis = 1.2, cex.lab = 1.5, 
       xlab = bquote("Maximum egg-to-smolt survival (" * psi * ")"), ylab = NA,
       xlim = c(0,1), ylim = range(dd_ESU$y, sapply(dd_pop, function(m) m$y))*1.02)
  polygon(dd_ESU, col = c1tt, border = NA)
  for(j in which_W_pop)
    lines(dd_pop[[j]]$x, dd_pop[[j]]$y, col = c1t)
  title(ylab = "Probability density", line = 1, cex.lab = 1.5)
  text(par("usr")[1], par("usr")[4], adj = c(-1,1.5), "C", cex = 1.5)
  
  # log(Mmax)
  dd_ESU <- density(draws_of(draws$mu_Mmax) * log10(exp(1)) - 3) # base 10, mil/km 
  dd_pop <- apply(log10(draws_of(draws$Mmax)) - 3, 2, function(x)
    if(all(is.infinite(x))) NULL else density(x))
  
  plot(dd_ESU$x, dd_ESU$y, pch = "", lwd = 3, col = c1, las = 1, 
       xaxt = "n", yaxt = "n", yaxs = "i", cex.axis = 1.2, cex.lab = 1.5, 
       xlab = bquote("Maximum smolt density" ~ "(" * italic(M)[max] * ")"), 
       ylab = NA, xpd = NA,
       xlim = range(dd_ESU$x[dd_ESU$y > 0.1], 
                    sapply(dd_pop[which_W_pop], function(m) 
                      range(m$x[m$y > 0.1]))),
       ylim = range(dd_ESU$y, sapply(dd_pop[which_W_pop], function(m) m$y))*1.02)
  polygon(dd_ESU, col = c1tt, border = NA)
  for(j in which_W_pop)
    lines(dd_pop[[j]]$x, dd_pop[[j]]$y, col = c1t)
  tck <- maglab(10^par("usr")[1:2], log = TRUE)
  axis(1, at = log10(tck$labat), labels = tck$labat, cex.axis = 1.2, hadj = 0.5)
  title(ylab = "Probability density", line = 1, cex.lab = 1.5)
  text(par("usr")[1], par("usr")[4], adj = c(-1,1.5), "D", cex = 1.5)
  
  # Spawner-recruit function
  plot(median(M) ~ SA_grid, data = dat_ESU, type = "l", lwd = 3, col = c1, 
       xaxs = "i", yaxs = "i", ylim = range(sapply(dat_pop, median)), 
       las = 1, cex.axis = 1.2, cex.lab = 1.5, 
       xlab = bquote("Spawner density (" * 10^3 ~ km^-1 * ")"), 
       ylab = bquote("Smolt density (" * 10^6 ~ km^-1 * ")"))
  for(j in 1:ncol(dat_pop)) 
    lines(dat_ESU$SA_grid, median(dat_pop[[j]]), col = c1t)
  polygon(c(dat_ESU$SA_grid, rev(dat_ESU$SA_grid)), 
          c(vquantile(dat_ESU$M, qnt[1]), rev(vquantile(dat_ESU$M, qnt[2]))), 
          col = c1tt, border = NA)
  rug(dat$SA, col = c1t)
  text(par("usr")[1], par("usr")[4], adj = c(-1,1.5), "E", cex = 1.5)
  
  # Smolt recruitment process errors
  plot(median(eta_year_M) ~ year, data = dat_year, type = "l", lwd = 3, col = c1,
       xaxs = "i", xaxt = "n", las = 1, cex.axis = 1.2, cex.lab = 1.5, xpd = NA,
       ylim = range(median(dat$error_M)), 
       xlab = "Brood year", ylab = "Smolt productivity anomaly")
  for(j in levels(dat$pop))
    lines(dat$year[dat$pop == j], median(dat$error_M[dat$pop == j]), col = c1t)
  polygon(c(dat_year$year, rev(dat_year$year)), 
          c(vquantile(dat_year$eta_year_M, qnt[1]), 
            rev(vquantile(dat_year$eta_year_M, qnt[2]))),
          col = c1tt, border = NA)
  axis(side = 1, at = dat_year$year[dat_year$year %% 5 == 0], cex.axis = 1.2)
  rug(dat_year$year[dat_year$year %% 5 != 0], ticksize = -0.02)
  text(par("usr")[1], par("usr")[4], adj = c(-1,1.5), "F", cex = 1.5)
  
  # SAR
  plot(median(s_hat_MS)*100 ~ year, data = dat_year, type = "l", lwd = 3, col = c1t,
       xaxs = "i", xaxt = "n", 
       las = 1, cex.axis = 1.2, cex.lab = 1.5,
       ylim = range(0, vquantile(draws$s_hat_MS, qnt), median(dat$s_MS))*100, 
       xlab = "Outmigration year", ylab = "SAR (%)")
  polygon(c(dat_year$year, rev(dat_year$year)), 
          c(vquantile(dat_year$s_hat_MS, qnt[1]), 
            rev(vquantile(dat_year$s_hat_MS, qnt[2])))*100,
          col = c1tt, border = NA)
  for(j in levels(dat$pop))
    lines(dat$year[dat$pop == j], median(dat$s_MS[dat$pop == j])*100, col = c1t)
  axis(side = 1, at = dat_year$year[dat_year$year %% 5 == 0], cex.axis = 1.2)
  rug(dat_year$year[dat_year$year %% 5 != 0], ticksize = -0.02)
  text(par("usr")[1], par("usr")[4], adj = c(-1,1.5), "G", cex = 1.5)
  
  # Conditional age-at-return probabilities
  dd_ESU <- apply(draws_of(draws$mu_p), 2, density)
  
  plot(dd_ESU[[1]]$x, dd_ESU[[1]]$y, pch = "", 
       xaxs = "i", yaxs = "i", yaxt = "n", xpd = NA,
       las = 1, cex.axis = 1.2, cex.lab = 1.5,
       xlab = bquote("Mean age-at-return probability (" * mu[italic(p)] * ")"), ylab = NA, 
       xlim = c(0,1), ylim = range(sapply(dd_ESU, function(m) m$y))*1.02)
  for(a in 1:N_age)
    polygon(dd_ESU[[a]], col = ac[a], border = NA)
  title(ylab = "Probability density", line = 1, cex.lab = 1.5)
  text(par("usr")[1], par("usr")[4], adj = c(-1,1.5), "H", cex = 1.5)
}

# Distributions of observed and fitted fecundity by age =======================

plot_fecundity <- function(mod, fish_data, fecundity_data, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  rdnorm <- rfun(dnorm)
  draws <- as_draws_rvars(mod, c("mu_E","sigma_E"))
  
  pars <- data.frame(age_E = paste0("age ~ ", sort(unique(fecundity_data$age_E)))) %>% 
    mutate(age_E = setNames(age_E, paste0("age", substring(age_E, 7))),
           mu_E = setNames(draws$mu_E, names(age_E)), 
           sigma_E = setNames(draws$sigma_E, names(age_E)))
  
  likE <- fecundity_data %>% select(E_obs) %>% na.omit() %>% 
    reframe(E_obs = seq(min(E_obs), max(E_obs), length = 100)) %>%
    cbind(
      as.data.frame(
        sapply(names(pars$age_E),
               function(a) rdnorm(.$E_obs, mean = pars$mu_E[a], sd = pars$sigma_E[a])) 
      )
    ) %>% 
    pivot_longer(-E_obs, values_to = "lik", names_to = "age_E") %>% 
    mutate(age_E = pars$age_E[age_E])
  
  cols <- viridis(nrow(pars), end = 0.8, direction = -1) 
  brks <- 100*(min(round(fecundity_data$E_obs/100)):max(round(fecundity_data$E_obs/100)))
  
  gg <- likE %>% 
    ggplot(aes(x = E_obs, y = median(lik), color = age_E, fill = age_E)) +
    geom_histogram(data = mutate(fecundity_data, age_E = factor(pars$age_E[age_E - 2])), 
                   aes(x = E_obs, y = after_stat(density), fill = age_E), 
                   inherit.aes = FALSE, breaks = brks, #bins = 40, 
                   alpha = 0.5, color = "white", lwd = 1, show.legend = FALSE) +
    geom_vline(xintercept = brks[brks %% 1000 == 0], lwd = 1, color = "grey92") +
    geom_vline(xintercept = brks[brks %% 500 == 0], lwd = 0.5, color = "grey92") +
    stat_halfeye(data = pars, aes(xdist = mu_E, color = age_E, fill = age_E),
                 inherit.aes = FALSE, .width = c(0.5, 0.9), normalize = "none",
                 density = function(v, ...) { # normalize pdf
                   dv <- density(v)
                   dv$y <- 0.0005*dv$y/max(dv$y)
                   return(dv)
                 },
                 linewidth = 5, point_size = 3, slab_alpha = 0.7, show.legend = FALSE) +
    geom_line(lwd = 1, show.legend = FALSE) +
    geom_ribbon(aes(ymin = vquantile(lik, qnt[1]), ymax = vquantile(lik, qnt[2])),
                color = NA, alpha = 0.5, show.legend = FALSE) +
    geom_text(data = pars, aes(x = 4500, y = 0.001, label = age_E, color = age_E), 
              inherit.aes = FALSE, parse = TRUE, size = 7, show.legend = FALSE) +
    scale_y_continuous(labels = NULL) + 
    coord_cartesian(xlim = c(1000, 5000), ylim = c(0, 0.0015)) +
    scale_color_manual(aesthetics = c("color", "fill"), values = cols) +
    facet_wrap(~ age_E, ncol = 1, scales = "free_y", labeller = label_parsed) +
    labs(x = "Fecundity", y = "Probability density") +
    theme_bw(base_size = 20) +
    theme(axis.line.x = element_line(), panel.grid = element_blank(),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(), 
          panel.spacing.y = unit(0, "cm"),
          panel.border = element_blank(), strip.text = element_text(size = 16),
          strip.text.x = element_blank(), strip.background = element_blank()) 
}

# S-R parameters at population and ESU level ==================================

plot_SR_pars <- function(mod, fish_data)
{
  xvars <- all.vars(mod$par_models$psi)[-1]
  X_psi <- fish_data %>% group_by(pop) %>% 
    summarize(has_M_obs = any(!is.na(M_obs) | !is.na(downstream_trap)),
              across(all_of(xvars), unique)) %>%  # only works for 1 factor 
    par_model_matrix(par_models = mod$par_models["psi"], center = mod$center, 
                     scale = mod$scale, fish_data = .) %>% 
    .[["psi"]]
  
  draws <- as_draws_rvars(mod, c("psi","mu_psi","beta_psi","Mmax","mu_Mmax")) %>%
    mutate_variables(logit_psi = rlogit(psi),
                     # Xbeta_psi = replace(rep(rvar(0), N_pop), which_H_pop, beta_psi),
                     Xbeta_psi = X_psi %*% beta_psi,
                     psi = rilogit(logit_psi + Xbeta_psi),
                     log10_Mmax = log10(Mmax) - 3,           # units of mil / km
                     mu_Mmax = mu_Mmax * log10(exp(1)) - 3,  # convert to base 10, mil/km
                     .value = c(psi, mu_psi, log10_Mmax, mu_Mmax))
  
  dat <- fish_data %>% group_by(pop) %>%
    summarize(has_M_obs = any(!is.na(M_obs) | !is.na(downstream_trap))) %>%
    add_row(pop = "ESU hyper-mean", has_M_obs = FALSE) %>% rbind(., .) %>%
    mutate(pop = factor(pop, levels = unique(pop)),
           pars = rep(c("Maximum ~ egg*'-'*to*'-'*smolt ~ survival ~ (psi)",
                        "Smolt ~ capacity ~ (italic(M)[max] ~ '['*10^6 ~ km^-1*']')"),
                      each = length(levels(pop))),
           fill = ifelse(pop == "ESU hyper-mean", "dark", ifelse(has_M_obs, "light", "none")),
           .value = replace(draws$.value,
                            grepl("Hatchery", pop) & grepl("capacity", pars),
                            NA))
  
  cols <- c(natural = "slategray4", hatchery = "salmon")
  
  gg <- dat %>% 
    ggplot(aes(xdist = .value, y = pop, fill = fill)) +
    stat_eye(.width = c(0.5, 0.9), normalize = "groups", 
             color = "slategray4", slab_color = "slategray4", slab_linewidth = 0.5,
             density = function(v, ...) { # trim long tails (p_limits only works w/ distributional)
               dv <- density(v)
               density(v, to = dv$x[max(which(dv$y/max(dv$y) > 0.02))])
             }) +
    scale_x_continuous(limits = function(x) range(x,0,1), expand = expansion(0.01),
                       breaks = function(x) {
                         roundx <- round(x)
                         if(roundx[1] < -1 | roundx[2] > 2) { # proxy for psi vs. Mmax
                           return(roundx[1]:min(roundx[2], 3))
                         } else return(pretty(x))
                       },
                       labels = function(x) {
                         rangex <- range(round(x,2), na.rm = TRUE)
                         if(rangex[1] < -1 | rangex[2] > 2) { # proxy for psi vs. Mmax
                           return(10^round(x))
                         } else return(x)
                       }) +
    scale_y_discrete(limits = rev) + labs(x = NULL, y = NULL) + 
    scale_fill_manual(values = alpha("slategray4", c(dark = 0.7, light = 0.15, none = 0)),
                      guide = "none") +
    facet_wrap(~ pars, scales = "free_x", strip.position = "bottom", labeller = label_parsed) + 
    theme(panel.grid.minor = element_blank(), strip.background = element_blank(),
          strip.text = element_text(size = 14, margin = margin(b = 3, t = 3)),
          strip.placement = "outside")
}

# Spawner-to-smolt S-R plots with fit, states, and observations ===============

plot_SR_fun <- function(mod, fish_data, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  n_grid <- 50
  pop <- as.numeric(fish_data$pop)
  N_pop <- max(pop)
  which_H_pop <- grep("Hatchery", levels(factor(fish_data$pop)))
  p_G_obs <- fish_data$p_G_obs
  
  X_psi <- par_model_matrix(par_models = mod$par_models["psi"], center = mod$center,
                            scale = mod$scale, fish_data = fish_data)[["psi"]]
  
  # S-R parameters, states and observations
  draws <- as_draws_rvars(mod, c("mu_E","q","q_F","delta_NG","psi","beta_psi",
                                 "S","tau_S","M","tau_M")) %>% 
    mutate_variables(logit_psi = rlogit(psi[pop]),
                     # Xbeta_psi = replace(rep(rvar(0), N_pop), which_H_pop, beta_psi),
                     Xbeta_psi = X_psi %*% beta_psi,
                     psi = rilogit(logit_psi + Xbeta_psi),
                     p_G_obs = as_rvar(p_G_obs), p_NG_obs = 1 - p_G_obs,
                     alpha = (q %**% mu_E)*q_F*(p_G_obs + delta_NG*p_NG_obs)*psi)
  
  states_obs <- fish_data %>% 
    mutate(alpha = draws$alpha, S = draws$S, tau_S = draws$tau_S,
           M = draws$M, tau_M = draws$tau_M) %>% 
    # kludge: adjust M_obs by estimated proportion Grays MS or WF in RST
    group_by(downstream_trap) %>% mutate(M_downstream = rvar_sum(M)) %>% ungroup() %>% 
    mutate(M_upstream = replace(as_rvar(rep(0, n())), pop %in% c("Grays MS", "Grays WF") ,
                                M_downstream[!is.na(downstream_trap)]),
           M_adj = M / M_upstream,
           M_obs = replace(M_obs, pop == "Grays WF", M_obs[pop == "Grays MS"]),
           M_obs = M_obs * ifelse(pop %in% c("Grays MS", "Grays WF"), median(M_adj), 1),
           S_obs_prior = dist_lognormal(log(ifelse(S_obs == 0, NA, S_obs)), E(tau_S)),
           M_obs_prior = dist_lognormal(log(ifelse(M_obs == 0, NA, M_obs)), E(tau_M))) %>% 
    group_by(pop) %>% 
    mutate(A = ifelse(pop_type == "hatchery", max(S_obs, na.rm = TRUE), A),
           A = lag(A), S_obs = lag(S_obs), S = lag(S), # align S and M by brood year
           tau_S = lag(tau_S), S_obs_prior = lag(S_obs_prior),
           SA_max = 1.05*max(median(S/A), S_obs/A, na.rm = TRUE),
           SA_xend = pmin(vquantile(S/A, 0.95, na.rm = TRUE), SA_max),
           SA_obs_xend = pmin(quantile(S_obs_prior/A, 0.95), SA_max, na.rm = TRUE))
  
  # spawner densities at which to evaluate S-R function
  S_grid <- states_obs %>% group_by(pop) %>% 
    reframe(pop_type = unique(pop_type), A = mean(A, na.rm = TRUE), 
            alpha = rvar_mean(alpha, na.rm = TRUE), 
            S = A*seq(0, unique(SA_max, na.rm = TRUE), length = n_grid))
  
  # posteriors of S-R fit with total process and proc + obs error (PPD)
  ppdraws <- as.matrix(mod, c("Mmax", "sigma_year_M", "rho_M", "sigma_M", "tau_M", "M")) %>% 
    as_draws_rvars() %>% 
    mutate_variables(A = as_rvar(S_grid$A), S = S_grid$S,
                     alpha = S_grid$alpha, Mmax = rep(Mmax, each = n_grid),
                     M_hat = rvar_ifelse(S_grid$pop_type == "natural",
                                         SR(mod$SR_fun, alpha = alpha, Rmax = Mmax, S = S, A = A),
                                         SR("exp", alpha = alpha, S = S, A = A)),
                     sd_year_M = sigma_year_M / sqrt(1 - rho_M^2),
                     sd_proc_M = sqrt(sd_year_M^2 + sigma_M^2),
                     M_proc = rvar_rng(rlnorm, length(M_hat), log(M_hat), sd_proc_M))
  
  ppdat <- S_grid %>% select(pop, A, S) %>% 
    mutate(M_hat = ppdraws$M_hat, M_proc = ppdraws$M_proc) 
  
  gg <- ppdat %>% 
    ggplot(aes(x = S/A, y = median(M_hat/A))) +
    geom_ribbon(aes(ymin = vquantile(M_hat/A, qnt[1]), ymax = vquantile(M_hat/A, qnt[2])), 
                fill = "slategray4", alpha = 0.4) +
    geom_ribbon(aes(ymin = vquantile(M_proc/A, qnt[1]), ymax = vquantile(M_proc/A, qnt[2])),
                fill = "slategray4", alpha = 0.3) +
    geom_line(lwd = 1, col = "slategray4") +
    geom_segment(aes(x = vquantile(S/A, qnt[1]), xend = SA_xend, 
                     y = median(M/A), yend = median(M/A)),
                 data = states_obs, col = "slategray4") +
    geom_segment(aes(x = median(S/A), xend = median(S/A), 
                     y = vquantile(M/A, qnt[1]), yend = vquantile(M/A, qnt[2])),
                 data = states_obs, col = "slategray4") +
    geom_segment(aes(x = S_obs/A, xend = median(S/A), y = M_obs/A, yend = median(M/A)),
                 data = states_obs, alpha = 0.6, lwd = 0.5) +
    geom_point(aes(x = median(S/A), y = median(M/A)), data = states_obs,
               pch = 23, size = 2, col = "slategray4", fill = "white") +
    # geom_segment(aes(x = quantile(S_obs_prior/A, qnt[1]), xend = SA_obs_xend,
    #                  y = M_obs/A, yend = M_obs/A),
    #              data = states_obs, alpha = 0.6) +
    # geom_segment(aes(x = S_obs/A, xend = S_obs/A,
    #                  y = quantile(M_obs_prior/A, qnt[1]),
    #                  yend = quantile(M_obs_prior/A, qnt[2])),
    #              data = states_obs, alpha = 0.6) +
    geom_point(aes(x = S_obs/A, y = M_obs/A), data = states_obs,
               pch = 16, size = 2, alpha = 0.6) +
    scale_x_continuous(expand = expansion(c(0.02,0))) +
    scale_y_continuous(labels = label_number(scale = 1e-3)) +
    scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
    labs(x = bquote("Spawners (" * 10^3 ~ km^-1 * ")"), y = bquote("Smolts (" * 10^6 ~ km^-1 * ")")) +
    facet_wrap(vars(pop), ncol = 5, scales = "free") + theme_bw(base_size = 16) +
    theme(axis.text.x = element_text(size = 11), axis.text.y = element_text(size = 11),
          panel.grid = element_blank(), strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)))
  
  return(gg)
}

# Scatterplot of fitted smolts vs observed and states for each pop =============

plot_M_fitvobs <- function(mod, fish_data, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  pop <- as.numeric(fish_data$pop)
  N_pop <- length(levels(fish_data$pop))
  which_H_pop <- grep("Hatchery", levels(factor(fish_data$pop)))
  p_G_obs <- fish_data$p_G_obs
  
  X_psi <- par_model_matrix(par_models = mod$par_models["psi"], center = mod$center,
                            scale = mod$scale, fish_data = fish_data)[["psi"]]
  
  draws <- as_draws_rvars(mod, c("mu_E","q","q_F","delta_NG","psi","beta_psi",
                                 "Mmax","S","M")) %>%    
    mutate_variables(A = as_rvar(fish_data$A),
                     logit_psi = rlogit(psi[pop]),
                     # Xbeta_psi = replace(rep(rvar(0), N_pop), which_H_pop, beta_psi),
                     Xbeta_psi = X_psi %*% beta_psi,
                     psi = rilogit(logit_psi + Xbeta_psi),
                     p_G_obs = as_rvar(p_G_obs), p_NG_obs = 1 - p_G_obs,
                     alpha = (q %**% mu_E)*q_F*(p_G_obs + delta_NG*p_NG_obs)*psi,
                     M_hat = rvar_ifelse(fish_data$pop_type == "natural",
                                         SR(mod$SR_fun, alpha = alpha, Rmax = Mmax[pop], S = S, A = A),
                                         SR("exp", alpha = alpha, S = S, A = A)))
  
  dat <- fish_data %>% 
    mutate(S = draws$S, M_hat = draws$M_hat, M = draws$M) %>% 
    group_by(pop) %>%  # align S and M by brood year
    mutate(S = lag(S), S_obs = lag(S_obs), M_hat = lag(M_hat)) %>% 
    ungroup() %>% group_by(downstream_trap) %>% 
    mutate(M_hat_downstream = rvar_sum(M_hat), M_downstream = rvar_sum(M)) %>% 
    ungroup() %>%
    mutate(M_upstream = replace(as_rvar(rep(0, n())), na.omit(downstream_trap),
                                M_downstream[!is.na(downstream_trap)]),
           M = M + M_upstream,
           M_hat_upstream = replace(as_rvar(rep(0, n())), na.omit(downstream_trap),
                                    M_hat_downstream[!is.na(downstream_trap)]),
           M_hat = M_hat + M_hat_upstream)
  
  gg <- dat %>% 
    ggplot(aes(x = median(M_hat))) +
    geom_abline(intercept = 0, slope = 1) +
    geom_errorbar(aes(xmin = vquantile(M_hat, qnt[1]), 
                      xmax = vquantile(M_hat, qnt[2]),
                      y = median(M)),
                  width = 0, col = "slategray4") +
    geom_errorbar(aes(x = median(M_hat),
                      ymin = vquantile(M, qnt[1]), 
                      ymax = vquantile(M, qnt[2])),
                  width = 0, col = "slategray4") +
    geom_point(aes(y = median(M)), pch = 23, size = 2, 
               col = "slategray4", fill = "white") +
    geom_point(aes(y = M_obs), pch = 16, size = 2, alpha = 0.6) +
    scale_x_log10(labels = label_number(scale = 1e-3)) + 
    scale_y_log10(labels = label_number(scale = 1e-3)) +
    labs(x = bquote("Expected smolts (" * 10^3 * ")"), 
         y = bquote("Observed or estimated smolts (" * 10^3 * ")")) +
    facet_wrap(vars(pop), ncol = 5, scales = "free") + 
    theme_bw(base_size = 16) +
    theme(axis.text.x = element_text(size = 11), axis.text.y = element_text(size = 11),
          panel.grid = element_blank(), strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)))
  
  return(gg)
}

# Time series of smolt productivity anomaly and natural and hatchery SAR ======

plot_MSAR_ts <- function(mod, fish_data, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  
  draws <- as_draws_rvars(mod, c("eta_year_M","sigma_M","s_MS","mu_MS","beta_MS","eta_year_MS")) %>% 
    mutate_variables(zeta_M = as_rvar(stan_mean(mod,"zeta_M")), # not monitored: use mean
                     epsilon_M = sigma_M*zeta_M,
                     error_M = eta_year_M[as.numeric(factor(fish_data$year))] + epsilon_M,
                     exp_eta_year_M = exp(eta_year_M), 
                     exp_error_M = exp(error_M),
                     SAR = 100*s_MS,
                     SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS))
  
  hyper <- data.frame(year = sort(unique(fish_data$year))) %>% 
    cbind(pars = rep(c("Smolt productivity anomaly","SAR (%)"), each = nrow(.)),
          pop_type = "natural",
          .value = c(draws$exp_eta_year_M, draws$SAR_W_ESU)) %>% 
    mutate(brood_year = ifelse(grepl("SAR", pars), year - 1, year),
           pars = factor(pars, levels = unique(pars)), .after = pars) 
  
  cols <- c(natural = "slategray4", hatchery = "salmon")
  
  dd <- fish_data %>% 
    cbind(.value = c(draws$exp_error_M, draws$SAR), 
          pars = rep(c("Smolt productivity anomaly","SAR (%)"), each = nrow(.))) %>% 
    mutate(brood_year = ifelse(grepl("SAR", pars), year - 1, year),
           pars = factor(pars, levels = unique(pars))) 
  
  gg <- dd %>% 
    ggplot(aes(x = brood_year, y = median(.value), group = pop, color = pop_type, fill = pop_type)) +
    geom_line(linewidth = 0.7, alpha = 0.5) + 
    geom_lineribbon(data = hyper, 
                    aes(x = brood_year, y = median(.value), 
                        ymin = vquantile(.value, qnt[1]), 
                        ymax = vquantile(.value, qnt[2]),
                        color = pop_type, fill = pop_type), 
                    inherit.aes = FALSE, linewidth = 1.5) +
    scale_x_continuous(expand = expansion(0), minor_breaks = unique(fish_data$year)) +
    coord_cartesian(xlim = c((min(hyper$brood_year) + 1), (max(hyper$brood_year) - 1))) +
    scale_y_log10() + scale_color_discrete(type = cols) +
    scale_fill_discrete(type = alpha(cols, 0.3)) +
    facet_wrap(~ pars, ncol = 1, scales = "free_y", strip.position = "left") +
    labs(x = "Brood year", y = NULL, color = NULL, fill = NULL) +
    theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 16),
          strip.background = element_blank(), strip.placement = "outer",
          legend.position = c(0.2, 0.46), legend.direction = "horizontal",
          legend.background = element_rect(fill = "transparent"))
  
  return(gg)
}

# Straying matrix: hyper-mean P(dispersal) ====================================

plot_mu_D <- function(mod, fish_data)
{
  mu_D <- as_draws_rvars(mod, "mu_D")
  which_O_pop <- sapply(strsplit(grep("n_O", names(fish_data), value = TRUE)[-1], "_"), 
                        function(x) as.numeric(substring(x[2], 2)))
  
  dat <- data.frame(mu_D = mu_D) %>% 
    setNames(unique(fish_data$pop[fish_data$pop_type == "natural"])) %>% 
    cbind(origin = factor(levels(fish_data$pop)[which_O_pop],
                          levels = levels(fish_data$pop))) %>%
    pivot_longer(cols = -origin, names_to = "pop", values_to = "mu_D") %>% 
    mutate(pop = factor(pop, levels = levels(fish_data$pop)))
  
  gg <- dat %>% 
    ggplot(aes(xdist = mu_D, y = pop)) +
    stat_eye(.width = c(0.5, 0.9), normalize = "groups", 
             color = "slategray4", fill = alpha("slategray4", 0.5)) + 
    scale_x_continuous(limits = c(0,1), breaks = seq(0, 1, 0.2)) +
    scale_y_discrete(limits = rev) + 
    labs(x = "Dispersal probability", y = "") + 
    facet_wrap(vars(origin), nrow = 1) + 
    theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)))
  
  return(gg)
}

# Straying matrix: time series of P(dispersal) ================================

plot_p_D <- function(mod, fish_data, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  dd <- stan_data(mod$stan_model, SR_fun = mod$SR_fun, ages = mod$ages,
                  fish_data = fish_data, fecundity_data = fecundity_data)
  year <- sort(unique(fish_data$year))
  location <- droplevels(sort(unique(fish_data$pop[dd$pop %in% dd$which_D_pop])))
  origin <- droplevels(sort(unique(fish_data$pop[dd$pop %in% dd$which_O_pop])))
  p_D <- as_draws_rvars(mod, "p_D")
  
  dat <- expand_grid(origin = origin, location = location, year = year) %>% 
    mutate(p_D = as.vector(p_D$p_D))
  
  gg <- dat %>%
    ggplot(aes(x = year, ydist = p_D)) +
    geom_lineribbon(aes(ymin = vquantile(p_D, qnt[1]), y = median(p_D),
                        ymax = vquantile(p_D, qnt[2])),
                    color = "slategray4", fill = alpha("slategray4", 0.5)) +
    labs(x = "Year", y = bquote(italic(p)[D])) +
    facet_grid(rows = vars(location), cols = vars(origin)) +
    theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3, l = 3, r = 3)),
          text = element_text(size = 9), axis.title = element_text(size = 16))
  
  return(gg)
}

# Time series of observed and fitted total spawners or smolts =================

plot_MS_ts <- function(mod, life_stage = c("M","S"), fish_data, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  year <- fish_data$year
  draws <- as_draws_rvars(mod, c(life_stage, paste0("tau_", life_stage))) %>% 
    rename_variables(N = !!life_stage, tau_N = !!paste0("tau_", life_stage))
  
  dat <- fish_data %>% 
    rename(N_obs = !!paste0(life_stage, "_obs"),
           tau_N_obs = !!paste0("tau_", life_stage, "_obs")) %>% 
    mutate(N = draws$N, N = replace(N, E(N) == 0, NA),
           N_obs = replace(N_obs, N_obs == 0, NA)) %>% 
    group_by(downstream_trap) %>% mutate(N_downstream = rvar_sum(N)) %>% ungroup() %>% 
    mutate(N_upstream = replace(as_rvar(rep(0, n())), na.omit(downstream_trap),
                                N_downstream[!is.na(downstream_trap)]),
           N = if(life_stage == "M") N + N_upstream else N,
           tau_N = draws$tau_N, N_ppd = rvar_rng(rlnorm, n(), log(N), tau_N),
           N_obs_prior = dist_lognormal(log(N_obs), E(tau_N)))
  
  ylim <- dat %>% group_by(pop) %>% 
    mutate(Nlim = ifelse(grepl("Grays", pop) & year == 2001, 
                         0, vquantile(N, qnt[2]))) %>% 
    reframe(ylim = range(0, Nlim, quantile(N_obs_prior, qnt), na.rm = TRUE))
  
  ylim <- tapply(ylim$ylim, ylim$pop, function(y) {
    scl <- ifelse(life_stage == "M", 1000, 1) 
    scale_y_continuous(limits = y, labels = function(x) x/scl)
  })
  
  gg <- dat %>% 
    ggplot(aes(x = year, ydist = N_obs_prior)) +
    geom_line(aes(y = median(N)), lwd = 1, col = "slategray4") +
    geom_ribbon(aes(ymin = vquantile(N, qnt[1]), ymax = vquantile(N, qnt[2])), 
                fill = "slategray4", alpha = 0.5) +
    geom_ribbon(aes(ymin = vquantile(N_ppd, qnt[1]), ymax = vquantile(N_ppd, qnt[2])),
                fill = "slategray4", alpha = 0.3) +
    stat_pointinterval(aes(fill = !is.na(tau_N_obs)), .width = cl, 
                       pch = 21, point_size = 2, linewidth = 1) + 
    scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
    labs(x = "Year", y = switch(life_stage, M = "Smolts (thousands)", S = "Spawners")) + 
    scale_x_continuous(minor_breaks = unique(fish_data$year), expand = expansion(0.01)) +
    # scale_y_log10(breaks = function(l) maglab(na.omit(l), log = TRUE)$tickat,
    #               labels = label_log()) +
    facet_wrap(vars(pop), ncol = 5, scales = "free_y") + 
    facetted_pos_scales(y = ylim) + 
    theme_bw(base_size = 13) + 
    theme(panel.grid.minor = element_blank(), 
          axis.title = element_text(size = 16),
          strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)))
  
  return(gg)
}

# Observed and fitted distributions of "known" observation error SDs ==========

plot_tau_MS <- function(mod, fish_data, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  n_grid <- 500
  rdlnorm <- rfun(dlnorm)
  
  draws <- as_draws_rvars(mod, c("mu_tau_M","sigma_tau_M","mu_tau_S","sigma_tau_S"))
  
  obs <- fish_data %>% 
    filter(pop_type == "natural") %>% select(pop, tau_M_obs, tau_S_obs) %>% 
    pivot_longer(cols = -pop, names_to = "life_stage", 
                 names_pattern = "tau_(.)_obs", values_to = "tau_obs") %>% 
    mutate(xlab = ifelse(life_stage == "M",
                         "Smolt ~ observation ~ error ~ (tau[italic(M)])",
                         "Spawner ~ observation ~ error ~ (tau[italic(S)])"),
           .after = life_stage) %>% 
    filter(!is.na(tau_obs))
  
  pdfs <- obs %>% group_by(life_stage) %>% 
    reframe(life_stage = unique(life_stage), xlab = unique(xlab),
            tau = seq(0, max(tau_obs)*1.05, length = n_grid)) %>% 
    mutate(mu_tau = rvar_ifelse(life_stage == "M", draws$mu_tau_M, draws$mu_tau_S),
           sigma_tau = rvar_ifelse(life_stage == "M", draws$sigma_tau_M, draws$sigma_tau_S),
           tau_pdf = rdlnorm(tau, log(mu_tau), sigma_tau))
  
  gg <- obs %>% 
    ggplot() + 
    geom_histogram(aes(x = tau_obs, y = after_stat(density)), 
                   bins = 20, fill = NA, col = "black", lwd = 0.5) + 
    geom_lineribbon(aes(x = tau, y = median(tau_pdf),
                        ymin = vquantile(tau_pdf, qnt[1]),
                        ymax = vquantile(tau_pdf, qnt[2])),
                    data = pdfs, col = "slategray4", lwd = 2,
                    fill = alpha("slategray4", 0.5)) +
    scale_x_continuous(n.breaks = 10) + scale_y_continuous(labels = NULL) + 
    labs(x = NULL, y = "Probability density") + 
    facet_wrap(~ xlab, nrow = 1, scales = "free", strip.position = "bottom", 
               labeller = label_parsed) + 
    theme_bw(base_size = 20) + 
    theme(panel.border = element_blank(), axis.line.x = element_line(), 
          axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          panel.grid = element_blank(), strip.text = element_text(size = 20),
          strip.background = element_blank(), strip.placement = "outside")
  
  return(gg)
}

# Time series of observed and fitted spawner age structure ====================

plot_age_ts <- function(mod, fish_data, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  year <- fish_data$year
  q <- as_draws_rvars(mod, "q")
  
  dat <- fish_data %>% 
    select(pop, pop_type, year, S_obs, starts_with("n_age")) %>% 
    mutate(total = rowSums(across(starts_with("n_age"))),
           across(starts_with("n_age"), ~ binconf(.x, total, alpha = 1 - cl))) %>% 
    do.call(data.frame, .) %>% # unpack cols of nested data frames
    pivot_longer(cols = -c(pop, pop_type, year, S_obs, total), 
                 names_to = c("age",".value"), names_pattern = "n_age(.)_obs.(.*)") %>% 
    mutate(q = as.vector(t(q$q)),
           n_age_ppd = rvar_rng(rbinom, n(), size = total, prob = q),
           q_ppd = n_age_ppd/total) 
  
  gg <- dat %>% 
    ggplot(aes(x = year, y = median(q), group = age, color = age, fill = age)) +
    geom_line(lwd = 1, alpha = 0.8) +
    geom_ribbon(aes(ymin = vquantile(q, qnt[1]), ymax = vquantile(q, qnt[2])), 
                color = NA, alpha = 0.4) +
    geom_ribbon(aes(ymin = vquantile(q_ppd, qnt[1]), ymax = vquantile(q_ppd, qnt[2])), 
                color = NA, alpha = 0.2) +
    geom_point(aes(y = PointEst), pch = 16, size = 2, alpha = 0.8) +
    geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0, alpha = 0.8) +
    scale_color_manual(values = viridis(3, end = 0.8, direction = -1)) +
    scale_fill_manual(values = viridis(3, end = 0.8, direction = -1)) +
    scale_x_continuous(breaks = round(seq(min(year), max(year), by = 5)[-1]/5)*5) +
    labs(x = "Year", y = "Proportion at age") + 
    facet_wrap(vars(pop), ncol = 5) + 
    theme_bw(base_size = 13) + 
    theme(panel.grid.minor = element_blank(), 
          panel.grid.major.y = element_blank(), 
          strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)), 
          legend.box.margin = margin(0,-8,0,-12))
  
  return(gg)  
}

# Time series of observed and fitted sex ratio ================================

plot_sex_ts <- function(mod, fish_data, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  year <- fish_data$year
  q_F <- as_draws_rvars(as.matrix(mod, "q_F"))
  
  dat <- cbind(fish_data, q_F = q_F) %>%
    mutate(n_MF_obs = n_M_obs + n_F_obs, 
           # q_F = replace(q_F, pop_type == "hatchery" & S_obs %in% c(NA,0), NA),
           n_F_ppd = rvar_rng(rbinom, n = n(), size = n_MF_obs, prob = q_F),
           q_F_ppd = n_F_ppd/n_MF_obs) %>% 
    cbind(., with(., binconf(x = n_F_obs, n = n_MF_obs, alpha = 1 - cl))) 
  
  gg <- dat %>%
    ggplot(aes(x = year, y = PointEst, ymin = Lower, ymax = Upper)) + 
    geom_ribbon(aes(ymin = vquantile(q_F, qnt[1]), ymax = vquantile(q_F, qnt[2])), 
                fill = "slategray4", alpha = 0.5) +
    geom_ribbon(aes(ymin = vquantile(q_F_ppd, qnt[1]), ymax = vquantile(q_F_ppd, qnt[2])), 
                fill = "slategray4", alpha = 0.3) +
    geom_line(aes(y = median(q_F)), col = "slategray4", lwd = 1) +
    geom_point(pch = 16, size = 2) + geom_errorbar(width = 0) +
    scale_x_continuous(breaks = round(seq(min(year), max(year), by = 5)[-1]/5)*5,
                       minor_breaks = sort(unique(year))) +
    labs(x = "Year", y = "Proportion female") +
    facet_wrap(vars(pop), ncol = 5) + 
    theme_bw(base_size = 13) + 
    theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)))
  
  return(gg)
}

# Time series of observed and fitted p_HOS for each pop =======================

plot_p_HOS_ts <- function(mod, fish_data, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  year <- fish_data$year
  p_HOS <- as_draws_rvars(as.matrix(mod, "p_HOS"))
  
  dat <- fish_data %>% cbind(p_HOS = p_HOS) %>% 
    mutate(n_HW_obs = n_H_obs + n_W_obs,
           n_H_ppd = rvar_rng(rbinom, n = n(), size = n_HW_obs, prob = p_HOS),
           p_HOS_ppd = n_H_ppd/n_HW_obs,
           p_HOS_obs = binconf(n_H_obs, n_HW_obs, alpha = 1 - cl)) %>% 
    do.call(data.frame, .) # unpack col with nested data frame
  
  gg <- dat %>% 
    ggplot(aes(x = year)) +
    geom_ribbon(aes(ymin = vquantile(p_HOS, qnt[1]), ymax = vquantile(p_HOS, qnt[2])), 
                fill = "slategray4", alpha = 0.5) +
    geom_ribbon(aes(ymin = vquantile(p_HOS_ppd, qnt[1]), ymax = vquantile(p_HOS_ppd, qnt[2])), 
                fill = "slategray4", alpha = 0.3) +
    geom_line(aes(y = median(p_HOS)), col = "slategray4", lwd = 1) +
    geom_point(aes(y = p_HOS_obs.PointEst), pch = 16, size = 2) +
    geom_errorbar(aes(ymin = p_HOS_obs.Lower, ymax = p_HOS_obs.Upper), width = 0) +
    scale_x_continuous(breaks = round(seq(min(year), max(year), by = 5)[-1]/5)*5,
                       minor_breaks = sort(unique(year))) +
    coord_cartesian(ylim = c(0,1)) + 
    labs(x = "Year", y = "Proportion hatchery-origin spawners") +
    facet_wrap(vars(pop), ncol = 5) + 
    theme_bw(base_size = 13) + 
    theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)))
  
  return(gg)
}

# Conditioning forecast trajectories on time-averaged ESU-level natural SAR ====

plot_SAR_fore <- function(mod, fish_data_fore, example_pop, cl = 0.9)
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  
  dat <- fish_data_fore %>% 
    mutate(yr = as.numeric(factor(year))) %>% subset(pop == example_pop)
  
  draws <- as_draws_rvars(mod, c("mu_MS", "eta_year_MS", "S")) %>% 
    mutate_variables(S = S[as.numeric(rownames(dat))], 
                     gmean_S = exp(rvar_mean(log(S[dat$forecast]))),
                     eta_year_MS = eta_year_MS[dat$yr], 
                     SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[dat$forecast]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1)
  rdraws <- draws %>% resample_draws(ndraws = 100)
  
  layout(matrix(c(1:4), nrow = 2, byrow = TRUE), widths = c(7, 1, 7, 1))
  par(oma = c(2, 0, 0, 0))
  cols <- c(low = "firebrick1", med = "gold", high = "darkgreen")
  
  # ESU-level wild SAR time series
  par(mar = c(2, 5, 1, 0.1))
  with(dat, {
    plot(min(year), 0, type = "n",
         xlim = range(year), ylim = range(range(log10(rdraws$SAR_W_ESU))),
         xlab = NA, ylab = quote("ESU-level natural SAR (%)"), 
         xaxs = "i", yaxt = "n", las = 1, cex.axis = 1.2, cex.lab = 1.5)
    tck <- maglab(10^par("usr")[3:4], log = TRUE)
    axis(2, at = log10(tck$labat), labels = tck$exp, las = 1, cex.axis = 1.2)
    rug(year[year %% 10 != 0], ticksize = -0.01)
    for_each_draw(rdraws, 
                  segments(year[-nrow(dat)], log10(SAR_W_ESU[-nrow(dat)]), 
                           year[-1], log10(SAR_W_ESU[-1]),
                           col = alpha(ifelse(forecast, cols[qnt_SAR], "slategray4"), 0.3)))
    legend("topleft", title = "Mean future SAR", legend = "", cex = 1.2, bty = "n")
    legend("topleft", title = "", legend = rev(names(cols)),
           cex = 1.2, fill = alpha(rev(cols), 0.5), border = NA, bty = "n")
  })
  
  # distribution of future geometric mean ESU-level natural SAR
  d <- density(draws_of(log10(draws$gmean_SAR_W_ESU)))
  q_SAR <- mean(log10(draws$q_SAR))
  xout <- sort(c(d$x, q_SAR))
  d <- approx(d$x, d$y, xout = xout)
  xqnt <- findInterval(d$x, q_SAR) + 1
  
  par(mar = c(2, 0, 1, 0.5))
  plot(d$y, d$x, type = "n", ylim = par("usr")[3:4],
       xaxt = "n", yaxt = "n", bty = "n", xlab = NA, ylab = NA)
  with(d, 
       for(q in 1:3)
         polygon(c(y[xqnt == q], rep(0, sum(xqnt == q))), c(x[xqnt == q], rev(x[xqnt == q])), 
                 border = NA, col = alpha(cols[q], 0.5)))
  
  # S time series for example_pop
  par(mar = c(3, 5, 1, 0.1))
  with(dat, {
    plot(year, log10(S_obs), type = "n", ylim = c(0, max(range(log10(rdraws$S)))),
         xaxs = "i", yaxt = "n", las = 1, cex.axis = 1.2, cex.lab = 1.5,
         xlab = NA, ylab = "Spawners")
    mtext("Year", side = 1, outer = TRUE, cex = par("cex")*1.5)
    tck <- maglab(10^par("usr")[3:4], log = TRUE)
    axis(2, at = log10(tck$labat), labels = tck$exp, las = 1, cex.axis = 1.2)
    rug(year[year %% 10 != 0], ticksize = -0.01)
    for_each_draw(rdraws,
                  segments(year[-nrow(dat)], log10(S[-nrow(dat)]), year[-1], log10(S[-1]),
                           col = alpha(ifelse(forecast, cols[qnt_SAR], "slategray4"), 0.3)))
    points(year, log10(S_obs), pch = ifelse(is.na(tau_S_obs), 1, 16), cex = 1.5)
    segments(year, log10(qlnorm(qnt[1], log(S_obs), tau_S_obs)),
             year, log10(qlnorm(qnt[2], log(S_obs), tau_S_obs)))
  })
  
  # distributions of geometric mean S
  dens <- lapply(1:3, function(q) {
    log10_gmean_S <- draws %>% subset_draws(iter = which(draws_of(.$qnt_SAR) == q)) %>% 
      .$gmean_S %>% log10()
    return(density(draws_of(log10_gmean_S)))
  })
  
  par(mar = c(3, 0, 1, 0.5))
  plot(dens[[1]]$y, dens[[1]]$x, type = "n", 
       xlim = c(0, max(sapply(dens, function(d) max(d$y)))), ylim = par("usr")[3:4], 
       xaxt = "n", yaxt = "n", bty = "n", xlab = NA, ylab = NA)
  for(q in 1:3)
    polygon(c(dens[[q]]$y, rep(0, length(dens[[q]]$y))), c(dens[[q]]$x, rev(dens[[q]]$x)), 
            border = NA, col = alpha(cols[q], 0.5))
}

# Distributions of forecast spawner abundance under alternative scenarios =====

plot_S_fore <- function(modH0, modHmax, fish_data_foreH0, fish_data_foreHmax, 
                        pop_names, cl = 0.9) 
{
  year <- as.numeric(factor(fish_data_foreH0$year))
  fore_years <- sort(unique(year[fish_data_foreH0$forecast]))
  n_draws <- (sum(modH0@sim$n_save - modH0@sim$warmup) %/% 3) * 3
  
  drawsH0 <- as_draws_rvars(modH0, c("mu_MS", "eta_year_MS", "S")) %>% 
    subset_draws(iter = 1:n_draws) %>% 
    mutate_variables(SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[fore_years]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1)
  
  datH0 <- fish_data_foreH0 %>% 
    mutate(scenario = "H0", qnt_SAR = drawsH0$qnt_SAR, S = drawsH0$S)
  
  drawsHmax <- as_draws_rvars(modHmax, c("mu_MS", "eta_year_MS", "S")) %>% 
    subset_draws(iter = 1:n_draws) %>% 
    mutate_variables(SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[fore_years]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1)
  
  datHmax <- fish_data_foreHmax %>% 
    mutate(scenario = "Hmax", qnt_SAR = drawsHmax$qnt_SAR, S = drawsHmax$S)
  
  dat <- rbind(datH0, datHmax) %>% arrange(scenario, pop, year) %>% 
    filter(pop_type == "natural" & forecast) %>% 
    left_join(pop_names) %>% mutate(pop = recovery_pop) %>% # comment out to use model pops instead of recovery pops #
    select(scenario, pop, year, qnt_SAR, S) %>% 
    group_by(scenario, pop, year) %>% 
    summarize(qnt_SAR = unique(qnt_SAR), S = rvar_sum(S)) %>% 
    mutate(S_low = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 1)),
           S_med = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 2)),
           S_high = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 3)),
           S = subset_draws(S, iter = 1:(n_draws/3))) %>%
    rename(S_all = S) %>% 
    pivot_longer(cols = contains("S_"), names_to = "SAR", names_prefix = "S_", values_to = "S") %>%
    mutate(SAR = factor(SAR, levels = c("all","low","med","high"))) %>%
    group_by(scenario, pop, SAR) %>% summarize(gmean_S = exp(rvar_mean(log(S))))
  
  cols <- c(all = "slategray4", low = "firebrick1", med = "gold", high = "darkgreen")
  
  gg <- dat %>% 
    ggplot(aes(x = scenario, ydist = gmean_S, color = SAR, fill = SAR)) +
    stat_eye(.width = c(0.5, 0.9), normalize = "groups", position = "dodge",
             point_size = 2, slab_alpha = 0.5) +
    scale_x_discrete(labels = c(quote(H[0]), quote(H[max]))) +
    scale_y_log10(labels = function(y) y) + 
    coord_cartesian(ylim = range(quantile(dat$gmean_S, qnt))) +
    scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
    labs(x = "Hatchery scenario", y = "Geometric mean spawners") +
    facet_wrap(vars(pop), ncol = 3) + 
    theme_bw(base_size = 18) +
    theme(panel.grid.major.x = element_blank(), 
          panel.grid.minor.x = element_blank(), 
          strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)), 
          legend.box.margin = margin(0,-10,0,-15))
  
  return(gg)
}

# Distributions of forecast final : initial spawner abundance =================

plot_StS0_fore <- function(modH0, modHmax, fish_data_foreH0, fish_data_foreHmax, pop_names) 
{
  qnt <- c((1 - cl)/2, 1 - (1 - cl)/2)
  year <- as.numeric(factor(fish_data_foreH0$year))
  fore_years <- sort(unique(year[fish_data_foreH0$forecast]))
  n_draws <- (sum(modH0@sim$n_save - modH0@sim$warmup) %/% 3) * 3
  
  drawsH0 <- as_draws_rvars(modH0, c("mu_MS", "eta_year_MS", "S")) %>% 
    subset_draws(iter = 1:n_draws) %>% 
    mutate_variables(SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[fore_years]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1)
  
  datH0 <- fish_data_foreH0 %>% 
    mutate(scenario = "H0", qnt_SAR = drawsH0$qnt_SAR, S = drawsH0$S)
  
  drawsHmax <- as_draws_rvars(modHmax, c("mu_MS", "eta_year_MS", "S")) %>% 
    subset_draws(iter = 1:n_draws) %>% 
    mutate_variables(SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[fore_years]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1)
  
  datHmax <- fish_data_foreHmax %>% 
    mutate(scenario = "Hmax", qnt_SAR = drawsHmax$qnt_SAR, S = drawsHmax$S)
  
  dat <- rbind(datH0, datHmax) %>% 
    arrange(scenario, pop, year) %>% filter(pop_type == "natural") %>% 
    left_join(pop_names) %>% mutate(pop = recovery_pop) %>% # comment out to use model pops instead of recovery pops #
    select(scenario, pop, year, forecast, qnt_SAR, S) %>% 
    group_by(scenario, pop, year) %>% 
    summarize(forecast = any(forecast), qnt_SAR = qnt_SAR[1], S = rvar_sum(S)) %>% 
    mutate(S_low = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 1)),
           S_med = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 2)),
           S_high = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 3)),
           S = subset_draws(S, iter = 1:(n_draws/3))) %>%
    rename(S_all = S) %>% 
    pivot_longer(cols = contains("S_"), names_to = "SAR", names_prefix = "S_", values_to = "S") %>%
    mutate(SAR = factor(SAR, levels = c("all","low","med","high"))) %>%
    group_by(scenario, pop, SAR) %>% summarize(StS0 = tail(S,1) / tail(S[!forecast], 1))
  
  cols <- c(all = "slategray4", low = "firebrick1", med = "gold", high = "darkgreen")
  
  gg <- dat %>% 
    ggplot(aes(x = scenario, ydist = StS0, color = SAR, fill = SAR)) +
    geom_hline(yintercept = 1) +
    stat_eye(.width = c(0.5, 0.9), normalize = "groups", position = "dodge",
             point_size = 2, slab_alpha = 0.5, slab_color = NA) +
    scale_x_discrete(labels = c(quote(H[0]), quote(H[max]))) + 
    scale_y_log10(breaks = 10^seq(-4, 4, by = 2), labels = function(y) y) + 
    coord_cartesian(ylim = range(quantile(dat$StS0, c(0.02, 0.98)))) +
    scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
    labs(x = "Hatchery scenario", y = "Final / current spawners") +
    facet_wrap(vars(pop), ncol = 4) + 
    theme_bw(base_size = 18) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank(), 
          strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)), 
          legend.box.margin = margin(0,-10,0,-15))
  
  return(gg)
}

# Distributions of forecast p_HOS under alternative scenarios =================

plot_p_HOS_fore <- function(modH0, modHmax, fish_data_foreH0, fish_data_foreHmax, pop_names) 
{
  year <- as.numeric(factor(fish_data_foreH0$year))
  fore_years <- sort(unique(year[fish_data_foreH0$forecast]))
  n_draws <- (sum(modH0@sim$n_save - modH0@sim$warmup) %/% 3) * 3
  
  drawsH0 <- as_draws_rvars(modH0, c("mu_MS", "eta_year_MS", "S", "p_HOS")) %>%
    subset_draws(iter = 1:n_draws) %>% 
    mutate_variables(SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[fore_years]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1,
                     # S_H = S*p_HOS)
                     # TEMP: get rid of p_HOS > 0 caused by stan_data() converting M_obs==0 to 1
                     S_H = as_rvar(0)) 
  
  datH0 <- fish_data_foreH0 %>% 
    mutate(scenario = "H0", qnt_SAR = drawsH0$qnt_SAR, S = drawsH0$S, S_H = drawsH0$S_H)
  
  drawsHmax <- as_draws_rvars(modHmax, c("mu_MS", "eta_year_MS", "S", "p_HOS")) %>%
    subset_draws(iter = 1:n_draws) %>% 
    mutate_variables(SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[fore_years]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1,
                     S_H = S*p_HOS)
  
  datHmax <- fish_data_foreHmax %>% 
    mutate(scenario = "Hmax", qnt_SAR = drawsHmax$qnt_SAR, S = drawsHmax$S, S_H = drawsHmax$S_H)
  
  dat <- rbind(datH0, datHmax) %>% arrange(scenario, pop, year) %>% 
    group_by(year) %>% mutate(all_forecast = all(forecast)) %>% ungroup() %>% 
    filter(pop_type == "natural" & year >= min(year[all_forecast]) + 5) %>% # after last H spawners return in H0
    left_join(pop_names) %>% mutate(pop = recovery_pop) %>% # comment out to use model pops instead of recovery pops #
    select(scenario, pop, year, qnt_SAR, S, S_H) %>% 
    group_by(scenario, pop, year) %>% 
    summarize(qnt_SAR = unique(qnt_SAR), p_HOS = rvar_sum(S_H)/rvar_sum(S)) %>% 
    mutate(p_HOS_low = subset_draws(p_HOS, iter = which(draws_of(qnt_SAR[1]) == 1)),
           p_HOS_med = subset_draws(p_HOS, iter = which(draws_of(qnt_SAR[1]) == 2)),
           p_HOS_high = subset_draws(p_HOS, iter = which(draws_of(qnt_SAR[1]) == 3)),
           p_HOS = subset_draws(p_HOS, iter = 1:(n_draws/3))) %>%
    rename(p_HOS_all = p_HOS) %>% 
    pivot_longer(cols = contains("p_HOS_"), names_to = "SAR", names_prefix = "p_HOS_", 
                 values_to = "p_HOS") %>%
    mutate(SAR = factor(SAR, levels = c("all","low","med","high"))) %>%
    group_by(scenario, pop, SAR) %>% summarize(p_HOS_mean = rvar_mean(p_HOS))
  
  cols <- c(all = "slategray4", low = "firebrick1", med = "gold", high = "darkgreen")
  
  gg <- dat %>% 
    ggplot(aes(x = scenario, ydist = p_HOS_mean, color = SAR, fill = SAR)) +
    stat_eye(.width = c(0.5, 0.9), normalize = "groups", position = "dodge",
             point_size = 2, slab_alpha = 0.5, slab_color = NA) +
    coord_cartesian(ylim = c(0, max(quantile(dat$p_HOS_mean, 0.95)))) +
    scale_x_discrete(labels = c(quote(H[0]), quote(H[max]))) + 
    scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
    labs(x = "Hatchery scenario", y = bquote("Mean" ~ italic(p)[HOS])) +
    facet_wrap(vars(pop), ncol = 3) + 
    theme_bw(base_size = 18) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank(), 
          strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)), 
          legend.box.margin = margin(0,-10,0,-15))
  
  return(gg)
}

# Probability of recovery under alternative scenarios =========================

plot_Precovery <- function(modH0, modHmax, fish_data_foreH0, fish_data_foreHmax, 
                           pop_names, recovery_targets, cl = 0.9) 
{
  year <- as.numeric(factor(fish_data_foreH0$year))
  fore_years <- sort(unique(year[fish_data_foreH0$forecast]))
  n_draws <- (sum(modH0@sim$n_save - modH0@sim$warmup) %/% 3) * 3
  
  drawsH0 <- as_draws_rvars(modH0, c("mu_MS","eta_year_MS","S")) %>% 
    subset_draws(iter = 1:n_draws) %>% 
    mutate_variables(SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[fore_years]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1)
  
  datH0 <- fish_data_foreH0 %>% 
    mutate(scenario = "H0", qnt_SAR = drawsH0$qnt_SAR, S = drawsH0$S)
  
  drawsHmax <- as_draws_rvars(modHmax,  c("mu_MS","eta_year_MS","S")) %>% 
    subset_draws(iter = 1:n_draws) %>% 
    mutate_variables(SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[fore_years]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1)
  
  datHmax <- fish_data_foreHmax %>% 
    mutate(scenario = "Hmax", qnt_SAR = drawsHmax$qnt_SAR, S = drawsHmax$S)
  
  dat <- rbind(datH0, datHmax) %>% arrange(scenario, pop, year) %>% 
    filter(pop_type == "natural" & forecast) %>% 
    left_join(pop_names) %>% 
    select(scenario, recovery_pop, year, qnt_SAR, S) %>% 
    group_by(scenario, recovery_pop, year) %>% 
    summarize(qnt_SAR = unique(qnt_SAR), S = rvar_sum(S)) %>% 
    mutate(S_low = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 1)),
           S_med = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 2)),
           S_high = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 3)),
           S = subset_draws(S, iter = 1:(n_draws/3))) %>%
    rename(S_all = S) %>% 
    pivot_longer(cols = contains("S_"), names_to = "SAR", names_prefix = "S_", values_to = "S") %>%
    mutate(SAR = factor(SAR, levels = c("all","low","med","high"))) %>%
    left_join(recovery_targets) %>% 
    group_by(scenario, recovery_pop, SAR) %>% 
    mutate(gmean4_S = c(rep(as_rvar(NA), 3), 
                        rvar_apply(array(4:n()), .margin = 1, 
                                   .f = function(i) rvar_mean(S[(i-3):i]))),
           .after = S) %>% 
    summarize(recovered = rvar_any(gmean4_S > target[1], na.rm = TRUE)) %>% 
    ungroup() %>% 
    mutate(Precovery = binconf(sum(recovered), ndraws(recovered), alpha = 1 - cl)) %>% 
    do.call(data.frame, .) # unpack col with nested data frame
  
  cols <- c(all = "slategray4", low = "firebrick1", med = "gold", high = "darkgreen")
  
  gg <- dat %>% 
    ggplot(aes(x = scenario, y = Precovery.PointEst, color = SAR, fill = SAR)) +
    geom_col(position = "dodge", color = NA, alpha = 0.5) +
    geom_pointrange(aes(ymin = Precovery.Lower, ymax = Precovery.Upper), linewidth = 1, 
                    position = position_dodge(width = 0.9)) +
    scale_x_discrete(labels = c(quote(H[0]), quote(H[max]))) + 
    scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
    labs(x = "Hatchery scenario", y = "Recovery probability") +
    facet_wrap(vars(recovery_pop), ncol = 3) + 
    theme_bw(base_size = 18) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank(), 
          strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)), 
          legend.box.margin = margin(0,-10,0,-15))
  
  return(gg)
}

# Probability of quasi-extinction under alternative scenarios =================

plot_PQE <- function(modH0, modHmax, fish_data_foreH0, fish_data_foreHmax, 
                     pop_names, QET, cl = 0.9) 
{
  year <- as.numeric(factor(fish_data_foreH0$year))
  fore_years <- sort(unique(year[fish_data_foreH0$forecast]))
  n_draws <- (sum(modH0@sim$n_save - modH0@sim$warmup) %/% 3) * 3
  
  drawsH0 <- as_draws_rvars(modH0, c("mu_MS","eta_year_MS","S")) %>% 
    subset_draws(iter = 1:n_draws) %>% 
    mutate_variables(SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[fore_years]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1)
  
  datH0 <- fish_data_foreH0 %>% 
    mutate(scenario = "H0", qnt_SAR = drawsH0$qnt_SAR, S = drawsH0$S)
  
  drawsHmax <- as_draws_rvars(modHmax,  c("mu_MS","eta_year_MS","S")) %>% 
    subset_draws(iter = 1:n_draws) %>% 
    mutate_variables(SAR_W_ESU = 100*rilogit(rlogit(mu_MS) + eta_year_MS), 
                     gmean_SAR_W_ESU = exp(rvar_mean(log(SAR_W_ESU[fore_years]))),  
                     q_SAR = quantile(gmean_SAR_W_ESU, (1:2)/3),
                     qnt_SAR = rfindInterval(gmean_SAR_W_ESU, q_SAR) + 1)
  
  datHmax <- fish_data_foreHmax %>% 
    mutate(scenario = "Hmax", qnt_SAR = drawsHmax$qnt_SAR, S = drawsHmax$S)
  
  dat <- rbind(datH0, datHmax) %>% arrange(scenario, pop, year) %>% 
    filter(pop_type == "natural" & forecast) %>% 
    left_join(pop_names) %>% 
    select(scenario, recovery_pop, year, qnt_SAR, S) %>% 
    group_by(scenario, recovery_pop, year) %>% 
    summarize(qnt_SAR = unique(qnt_SAR), S = rvar_sum(S)) %>% 
    mutate(S_low = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 1)),
           S_med = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 2)),
           S_high = subset_draws(S, iter = which(draws_of(qnt_SAR[1]) == 3)),
           S = subset_draws(S, iter = 1:(n_draws/3))) %>%
    rename(S_all = S) %>% 
    pivot_longer(cols = contains("S_"), names_to = "SAR", names_prefix = "S_", values_to = "S") %>%
    mutate(SAR = factor(SAR, levels = c("all","low","med","high"))) %>%
    group_by(scenario, recovery_pop, SAR) %>% 
    mutate(gmean4_S = c(rep(as_rvar(NA), 3), 
                        rvar_apply(array(4:n()), .margin = 1, 
                                   .f = function(i) rvar_mean(S[(i-3):i]))),
           .after = S) %>% 
    summarize(quasi_extinct = rvar_any(gmean4_S < QET, na.rm = TRUE)) %>% 
    ungroup() %>% 
    mutate(PQE = binconf(sum(quasi_extinct), ndraws(quasi_extinct), alpha = 1 - cl)) %>% 
    do.call(data.frame, .) # unpack col with nested data frame
  
  cols <- c(all = "slategray4", low = "firebrick1", med = "gold", high = "darkgreen")
  
  gg <- dat %>% 
    ggplot(aes(x = scenario, y = PQE.PointEst, color = SAR, fill = SAR)) +
    geom_col(position = "dodge", color = NA, alpha = 0.5) +
    geom_pointrange(aes(ymin = PQE.Lower, ymax = PQE.Upper), linewidth = 1, 
                    position = position_dodge(width = 0.9)) +
    scale_x_discrete(labels = c(quote(H[0]), quote(H[max]))) + 
    scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
    labs(x = "Hatchery scenario", y = "Quasi-extinction probability") +
    facet_wrap(vars(recovery_pop), ncol = 3) + 
    theme_bw(base_size = 18) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank(), 
          strip.background = element_rect(fill = NA),
          strip.text = element_text(margin = margin(b = 3, t = 3)), 
          legend.box.margin = margin(0,-10,0,-15))
  
  return(gg)
}

# Helper functions ============================================================

vquantile <- function(x, ...) as.vector(quantile(x, ...))
rlogit <- rfun(qlogis)
rilogit <- rfun(plogis)
rfindInterval <- rfun(findInterval)
