# The Quick start example repeated on 200 simulated panels (seeds 1 to 200),
# with 60 and with 240 units: how often the 95% intervals contain the true
# effects, and how often the placebos reject at 5% when there is no
# pre-trend. Run by the docs (chapters 02 and 11); not part of the package.
quick_sim <- function(n_units, seeds = 1:200) {
  truth <- c(0.5, 1.0, 1.2, 1.0, 0.8)
  do.call(rbind, lapply(seeds, function(s) {
    p <- didgpu_simulate_panel(n_units = n_units, n_periods = 12,
                               frac_treated = 0.6, min_treat_period = 4,
                               max_treat_period = 9, tau_profile = truth,
                               sigma = 0.4, seed = s)
    f <- didgpu(p, "Y", "unit", "period", "D", effects = 5, placebo = 3,
                graph_off = TRUE)
    t <- didgpu_tidy(f)
    e <- t[t$kind == "effect", ]
    pl <- t[t$kind == "placebo", ]
    data.frame(units = n_units,
               intervals_covering = sum(e$conf.low <= truth & truth <= e$conf.high),
               placebos_significant = sum(pl$p.value < 0.05),
               joint_placebo_rejects = f$results$p_jointplacebo < 0.05)
  }))
}
sims <- rbind(quick_sim(60), quick_sim(240))
summary_tab <- do.call(rbind, lapply(split(sims, sims$units), function(x) {
  rate <- function(v) mean(v)
  data.frame(units = x$units[1],
             coverage = mean(x$intervals_covering) / 5,
             any_placebo_significant = rate(x$placebos_significant >= 1),
             two_or_more_significant = rate(x$placebos_significant >= 2),
             joint_test_rejects = rate(x$joint_placebo_rejects),
             joint_test_sim_se = sqrt(rate(x$joint_placebo_rejects) *
                                      (1 - rate(x$joint_placebo_rejects)) / nrow(x)))
}))
summary_tab
