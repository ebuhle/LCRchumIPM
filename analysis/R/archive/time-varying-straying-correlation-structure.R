library(corrplot)

mod <- fit_Ricker
dd <- stan_data(mod$stan_model, SR_fun = mod$SR_fun, ages = mod$ages,
                fish_data = fish_data, fecundity_data = fecundity_data)

# posterior mean zeta_D (not monitored by default)
zeta_D <- stan_mean(fit_Ricker, "zeta_D")
zeta_dat <- data.frame(year = sapply(strsplit(names(zeta_D), "\\[|,|\\]"), 
                                     function(x) as.numeric(x[2])),
                       location = sapply(strsplit(names(zeta_D), "\\[|,|\\]"), 
                                         function(x) as.numeric(x[3])),
                       origin = sapply(strsplit(names(zeta_D), "\\[|,|\\]"), 
                                       function(x) as.numeric(x[4])),
                       zeta_D = zeta_D) %>% 
  arrange(origin, location, year) %>% 
  mutate(origin = sort(unique(fish_data$pop))[dd$which_O_pop[origin]],
         location = sort(unique(fish_data$pop))[dd$which_D_pop[location]],
         year = sort(unique(fish_data$year))[year])

zeta_mat <- matrix(zeta_dat$zeta_D, nrow = 27)

# zeta_D time series
dev.new()
gg <- zeta_dat %>%
  ggplot(aes(x = year, y = zeta_D)) +
  geom_line(color = "slategray4") +
  labs(x = "Year", y = bquote(zeta[D])) +
  facet_grid(rows = vars(location), cols = vars(origin)) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = NA),
        strip.text = element_text(margin = margin(b = 3, t = 3, l = 3, r = 3)),
        text = element_text(size = 9), axis.title = element_text(size = 16))
show(gg)

# zeta_D cross-correlations
dev.new()
par(mfrow = c(2,2))
for(j in 1:4)
  corrplot(cor(zeta_mat[, 11*(j - 1) + 1:11]), method = "ellipse", diag = FALSE, 
           title = levels(fish_data$pop)[dd$which_O_pop[j]], mar = c(0,0,2,0))

# model-estimated cross-correlations
R_D <- stan_mean(mod, "R_D")
R_dat <- data.frame(origin = sapply(strsplit(names(R_D), "\\[|,|\\]"), 
                                    function(x) as.numeric(x[2])),
                    location_row = sapply(strsplit(names(R_D), "\\[|,|\\]"), 
                                          function(x) as.numeric(x[3])),
                    location_col = sapply(strsplit(names(R_D), "\\[|,|\\]"), 
                                        function(x) as.numeric(x[4])),
                    R_D = R_D) %>% 
  arrange(origin, location_col, location_row) %>% 
  mutate(origin = sort(unique(fish_data$pop))[dd$which_O_pop[origin]],
         location_row = sort(unique(fish_data$pop))[dd$which_D_pop[location_row]],
         location_col = sort(unique(fish_data$pop))[dd$which_D_pop[location_col]])

dev.new()
par(mfrow = c(2,2))
for(j in 1:4) {
  R_mat <- R_dat %>% filter(origin == unique(origin)[j]) %>% 
    .$R_D %>% matrix(ncol = 11)
  corrplot(R_mat, method = "ellipse", diag = FALSE, 
           title = unique(R_dat$origin)[j], mar = c(0,0,2,0))
}


# For comparison: age-at-return probabilities
rcor <- rfun(cor)
dr <- as_draws_rvars(mod, c("R_p","p")) %>% 
  mutate_variables(alr_p = sweep(log(p[,1:2]), 1, log(p[,3]), "-"),
                   cor_alr_p = rcor(alr_p))

dr$cor_alr_p # cross-correlations of states
dr$R_p       # model-estimated cross-correlations


