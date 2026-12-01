library(bayesplot)
color_scheme_set('viridis')

png(filename = here('analysis', 'results', 'archive',
                    'traceplot-bimodal-time-varying-straying.png'), 
    width = 7, height = 7, units = 'in', res = 300, type = 'cairo-png')
mcmc_trace(fit_Ricker$stanfit, 
           pars = c('psi[12]', 'Mmax[12]', 'psi[13]', 'Mmax[13]', 
                    'psi[14]', 'Mmax[14]', 'sigma_M', 'sigma_MS'),
           transformations = list(`Mmax[12]` = "log",`Mmax[13]` = "log", `Mmax[14]` = "log"),
           facet_args = list(ncol = 2))
dev.off()

png(filename = here('analysis', 'results', 'archive',
                    'pairs-bimodal-time-varying-straying.png'), 
    width = 10, height = 10, units = 'in', res = 300, type = 'cairo-png')
pairs(fit_Ricker$stanfit, 
      pars = c('psi[12]', 'Mmax[12]', 'psi[13]', 'Mmax[13]', 
               'psi[14]', 'Mmax[14]', 'sigma_M', 'sigma_MS'),
      log = c(2,4,6), cex.axis = 1.5)
dev.off()

