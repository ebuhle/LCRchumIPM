library(scatterplot3d)

dr <- as_draws_rvars(fit_Ricker, c("S", "M"))

dat <- fish_data %>% 
  mutate(S = dr$S, M = dr$M) %>% 
  filter(grepl("Grays", pop) & pop_type == "natural") %>% 
  select(pop, year, S_obs, tau_S_obs, S, M_obs, M) %>% 
  mutate(pop = substring(pop, 7, 8)) %>% 
  group_by(pop) %>% mutate(S_obs = lag(S_obs), S = lag(S)) %>% 
  pivot_wider(names_from = "pop", 
              values_from = c("S_obs","tau_S_obs","S","M_obs","M")) %>% 
  as.data.frame()

# 3D scatterplot: MS and WF spawners vs MS + WF smolts (removing CJ)
windows()
plt <- scatterplot3d(dat$S_obs_MS/1e3, dat$S_obs_WF/1e3, 
                     (dat$M_obs_MS - dat$M_obs_CJ)/1e6, 
                     type = "h", pch = 16, angle = 60, y.margin.add = 0.5,
                     xlab = bquote("Spawners MS (" * 10^3 * ")"), ylab = "",
                     zlab = bquote("Smolts MS + WF (" * 10^6 * ")"))

plt$points3d(median(dat$S_MS)/1e3, median(dat$S_WF)/1e3, 
             median(dat$M_MS + dat$M_WF)/1e6,
             type = "h", pch = 23, col = "slategray4", bg = "white")

text(9.5, 1, bquote("Spawners WF (" * 10^3 * ")"), srt = 65)

# states only: proportion smolts MS / (MS + WF) vs. total spawners MS + WF
windows()
plot(median(dat$S_MS + dat$S_WF)/1e3, median(dat$M_MS / (dat$M_MS + dat$M_WF)),
     xlab = bquote("Spawners MS + WF (" * 10^3 * ")"), ylab = "Smolts MS / (MS + WF)",
     las = 1, pch = 23, col = "slategray4", bg = "white")

# bivariate posterior of psi for Grays MS and WF
windows()
pairs(qlogis(as.matrix(fit_Ricker, c('psi[13]','psi[14]'))))

# check S_obs_MS + S_obs_WF for lognormality
gg <- dat %>% 
  select(year, S_obs_WF, tau_S_obs_WF, S_obs_MS, tau_S_obs_MS) %>% 
  na.omit() %>% group_by(year) %>% 
  reframe(S_obs_WF = rlnorm(10000, log(S_obs_WF), tau_S_obs_WF),
          S_obs_MS = rlnorm(10000, log(S_obs_MS), tau_S_obs_MS)) %>% 
  ggplot(aes(sample = log((S_obs_WF + S_obs_MS)))) +
  geom_qq_line(distribution = qnorm) + 
  geom_qq(distribution = qnorm, pch = ".", col = "blue") +
  labs(x = "Normal quantiles", y = "log(S_obs_WF + S_obs_MS) quantiles") + 
  facet_wrap(vars(year), scales = "free") + 
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = NA),
        strip.text = element_text(margin = margin(b = 3, t = 3, l = 1, r = 1)),
        text = element_text(size = 9), axis.title = element_text(size = 16))

gg

