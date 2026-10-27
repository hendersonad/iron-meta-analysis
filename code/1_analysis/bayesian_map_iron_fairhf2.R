library(RBesT)
library(meta)
library(ggplot2)
library(forcats)
library(stringr)
library(flextable)
library(magick)
library(dplyr)
library(bayesplot)
library(tidybayes)
library(cowplot)
library(eaf)
library(grid)
library(here)
library(brms)
library(scales)
library(ggsci)


fs::dir_create(here("output/fairhf2"))
fs::dir_create(here("brmsfits/fairhf2"))

source(here::here("code/0_dataprep/iron_data_fairhf2.R"))
iron_rec_cnpt |> select(starts_with("n")) |> summarise(across(everything(), sum))
iron_rec_cnpt

# plot the estimates ------------------------------------------------------
all_iron_estimates <- bind_rows(
  iron_rec_cnpt, iron_rec_hfh, iron_tte_cvd, iron_tte_acm, iron_tte_cnpt
  ) |>
  mutate(outcome = factor(
    outcome, 
    levels = c(
      "Total HFH and CV death",
      "Total HFH",
      "Time to CV death or HFH",
      "Time to CV death",
      "Time to death"
      )
    )
    )

all_estimates <- ggplot(all_iron_estimates, aes(x = estimate, xmin = lci, xmax = uci, y = fct_rev(trial), group = trial)) +
  geom_vline(xintercept = 1, lty = 1, alpha = 0.1) +
  geom_linerange() +
  geom_text(aes(label = formatC(lci, format = "f", width = 3, flag = "0", digits = 2), x = lci), nudge_y = -0.2, size = 7, size.unit = "pt") + 
  geom_text(aes(label = formatC(uci, format = "f", width = 3, flag = "0", digits = 2), x = uci), nudge_y = -0.2, size = 7, size.unit = "pt") + 
  geom_text(aes(label = formatC(estimate, format = "f", width = 3, flag = "0", digits = 2), x = estimate), nudge_y = 0.2, size = 7, size.unit = "pt") + 
  geom_point(size = 1.5, pch = 16) +
  facet_wrap(~outcome, ncol = 1) +
  scale_x_continuous(limits = c(0.11, 2.5), breaks = c(0.5, 1.0, 2.0), transform = "log") +
  labs(y = "", x = "RR/HR*", caption = "* RR for recurrent events, HR for time to first") +
  ggthemes::theme_few(base_size = 7) +
  theme(plot.title = element_text(hjust = 0, face = "bold"),
        plot.title.position = "plot",
        strip.text = element_text(hjust = 0))

ggsave(all_estimates, filename = here::here("output/fairhf2/fig1_trial_estimates.pdf"), width = 3  , height = 8, units = "in")
ggsave(all_estimates, filename = here::here("output/fairhf2/fig1_trial_estimates.tiff"), width = 3  , height = 8, units = "in")

meta::metagen(
  TE = iron_tte_cvd$lrr,
  seTE = iron_tte_cvd$sd,
  studlab = iron_tte_cvd$trial,
  n.e = iron_tte_cvd$n_trt,
  n.c = iron_tte_cvd$n_placebo,
  #control=list(maxiter=100),
  method.tau = "PM",
  sm = "HR",
  hakn = FALSE
)

# Frequentist meta analyses -----------------------------------------------
do_frequentist_style <- function(
    input_data = data.frame(),
    label = "an estimate"
){
  freq_eff <- meta::metagen(
    TE = input_data$lrr,
    seTE = input_data$sd,
    studlab = input_data$trial,
    n.e = input_data$n_trt,
    n.c = input_data$n_placebo,
    control=list(maxiter=100),
    method.tau = "REML",
    sm = label
  )
  
  filename = here::here("output/fairhf2", paste0("frequentist_meta_", deparse(substitute(input_data)), ".pdf"))
  
  pdf(file = filename, width = 9 , height = 7)
    meta::forest(
      freq_eff,
      layout = "JAMA",
      rows.gr = 5,
      print.tau = TRUE,
      print.tau.ci = TRUE
    )
    grid.text(input_data$outcome[1], x = 0.16, y = 0.7, just = "left", gp = gpar(fontsize = 16, fontface = "bold"))
  dev.off()
  
  freq_eff
}

freq_rec_cnpt <- do_frequentist_style(iron_rec_cnpt, label = "RR")
freq_rec_hfh <- do_frequentist_style(iron_rec_hfh, label = "RR")
freq_tte_cvd <- do_frequentist_style(iron_tte_cvd, label = "HR")
freq_tte_acm <- do_frequentist_style(iron_tte_acm, label = "HR")
freq_tte_cnpt <- do_frequentist_style(iron_tte_cnpt, label = "HR")

# funnel plot  ------------------------------------------------------------
# Plot
funnel_data <- all_iron_estimates |> 
  mutate(
    reff_est = case_when(
      outcome == "Total HFH and CV death" ~ freq_rec_cnpt$TE.fixed,
      outcome == "Total HFH" ~ freq_rec_hfh$TE.fixed,
      outcome == "Time to CV death or HFH" ~ freq_tte_cnpt$TE.fixed,
      outcome == "Time to CV death" ~ freq_tte_cvd$TE.fixed,
      outcome == "Time to death" ~ freq_tte_acm$TE.fixed
    )
  ) |> 
  mutate(logeff = log(estimate)) 

funnel_plot <- funnel_data |> 
  ggplot(aes(y = sd, x = logeff, fill = outcome, colour = outcome)) +
  ggokabeito::scale_color_okabe_ito() +
  ggokabeito::scale_fill_okabe_ito() +
  geom_point(size = 2, pch = 21, alpha = 0.6) +
  geom_segment(aes(x = 0, y = 0, xend = 0, yend = sd), lty = 1, col = "#33333350") +
  geom_segment(aes(x = reff_est, y = 0, xend = reff_est, yend = sd), lty = 2) +
  geom_segment(aes(x = reff_est, y = 0, xend = reff_est + sd * 1.96, yend = sd), lty = 2) +
  geom_segment(aes(x = reff_est, y = 0, xend = reff_est - (sd * 1.96), yend = sd), lty = 2) +
  #geom_text(aes(label = trial), col = 1, vjust = "inward", hjust = "inward", check_overlap = TRUE, size = 6, size.unit = "pt") +
  ggrepel::geom_text_repel(aes(label = trial), col = 1, size = 2) +
  scale_y_reverse() +
  facet_wrap(~outcome, ncol = 1, scales = "free_y") + 
  ggthemes::theme_few(base_size = 9.5) +
  labs(y = "Std. Err.", x = "(log) effect estimate (RR/HR)", colour = "") + 
  theme(legend.position = "none")

funnel_plot
ggsave(funnel_plot, filename = here("output/fairhf2/fig4_funnelplot.pdf"), width = 3, height = 8)
ggsave(funnel_plot, filename = here("output/fairhf2/fig4_funnelplot.tiff"), width = 3, height = 8)

# Bayesian meta analyses with brms --------------------------------------------------
## prior quanitle for treatment effect
exp(qnorm(mean = 0, sd = 1.5, p = c(0.025, 0.25, 0.5, 0.75, 0.975)))

## random effects
do_ranef_brms <- function(dataset = iron_data, tauprior = "string", savename = "temp"){
  random_model <- brms::bf(lrr | se(sd) ~ 1 + (1 | trial), family=gaussian)
  
  intercept_prior <- set_prior("normal(0, 1.5)", class = "Intercept")
  random_prior <- prior_string(tauprior, class = "sd", group = "trial", lb = 0)
  
  fit_name <- paste0("brmsfits/fairhf2/fairhf2_normalprior/", savename)
  brm(
    random_model,
    dataset,
    prior = intercept_prior + random_prior, 
    sample_prior="yes",
    cores = 4,
    chains = 4, 
    control = list(adapt_delta = 0.99),
    iter = 4000, 
    warmup = 2000, 
    seed = 4767,
    refresh = 1000, 
    file = fit_name
  )
}

do_bayesian_taus <- function(input_data){
  name <- stringr::str_replace_all(stringr::str_to_lower(input_data$outcome[1]), " ", "_")
  ranef_brms_0pt5 <- do_ranef_brms(dataset = input_data, "normal(0, 0.5)", savename = paste0(name, "_0.5"))
  ranef_brms_0pt125 <- do_ranef_brms(dataset = input_data, "normal(0, 0.125)", savename = paste0(name, "_0.125"))
  ranef_brms_0pt05 <- do_ranef_brms(dataset = input_data, "normal(0, 0.05)", savename = paste0(name, "_0.05"))
  
  return(list(
    ranef_brms_0pt5 = ranef_brms_0pt5,
    ranef_brms_0pt125 = ranef_brms_0pt125,
    ranef_brms_0pt05 = ranef_brms_0pt05
  ))
}
datasets <- list(
  iron_rec_cnpt,
  iron_rec_hfh,
  iron_tte_cnpt,
  iron_tte_cvd,
  iron_tte_acm
)
bayesian_fits <- purrr::map(datasets, .f = do_bayesian_taus)

bayes_rec_cnpt <- bayesian_fits[[1]]
bayes_rec_hfh <- bayesian_fits[[2]]
bayes_tte_cnpt <- bayesian_fits[[3]]
bayes_tte_cvd <- bayesian_fits[[4]]
bayes_tte_acm <- bayesian_fits[[5]]

# combine the brms estimates ----------------------------------------------
combine_brms_out <- function(model_list){
  model1 <- model_list$ranef_brms_0pt5
  model2 <- model_list$ranef_brms_0pt125
  model3 <- model_list$ranef_brms_0pt05
  
  draws1 <- as_draws_df(model1)
  draws2 <- as_draws_df(model2)
  draws3 <- as_draws_df(model3)
  
  ## get tau estiamtes
  bayes_est <- dplyr::bind_cols(
    tau = paste0("Tau scale = ", c(0.5, 0.125, 0.05)),
    dplyr::bind_rows(
      as.data.frame(median_qi(exp(draws1$b_Intercept))),
      as.data.frame(median_qi(exp(draws2$b_Intercept))),
      as.data.frame(median_qi(exp(draws3$b_Intercept)))
    )
  ) |> 
    janitor::clean_names()
  rownames(bayes_est) <- NULL
  
  ## export estimates of tau
  tau_est <- dplyr::bind_cols(
    tau = paste0("Tau scale = ", c(0.5, 0.125, 0.05)),
    dplyr::bind_rows(
      median_qi(draws1$sd_trial__Intercept),
      median_qi(draws2$sd_trial__Intercept),
      median_qi(draws3$sd_trial__Intercept)
    )
  ) |> 
    janitor::clean_names()
  rownames(tau_est) <- NULL
  
  bind_rows(bayes_est, tau_est) |> 
    mutate(parameter = c(rep("beta", 3), rep("tau", 3))) |> 
    rename(estimate = y, lci = ymin, uci = ymax)
}

bayes_estimates <- purrr::map(bayesian_fits, combine_brms_out) 

outcome_vector <- rep(levels(all_iron_estimates$outcome), each = 3)
all_bayes_estimates <- bind_rows(bayes_estimates) |> 
  filter(parameter == "beta") |> 
  mutate(outcome = factor(outcome_vector, levels = levels(all_iron_estimates$outcome))) |> 
  janitor::clean_names()

# main plot for abstract --------------------------------------------------
plot_results <- function(df, freq_fit, bayes_fit, rr_or_hr){
  title_lab <- ifelse(rr_or_hr == "HR", "Hazard", "Rate")
  x_lab <- ifelse(rr_or_hr == "HR", "HR", "RR")
  
  freq_ef <- dplyr::bind_cols(
    lab = c("Common effect", "Random effect"),
    estimate = exp(c(freq_fit$TE.fixed, freq_fit$TE.random)),
    lci = exp(c(freq_fit$lower.fixed, freq_fit$lower.random)),
    uci = exp(c(freq_fit$upper.fixed, freq_fit$upper.random))
  )
  
  
  do_plot <- function(gg_in, col = 1, tt, xlab, ...){
  
    gg_in + 
      geom_vline(xintercept = 1, alpha = 0.4, lty = 3) + 
      geom_linerange(color = col) +
      geom_point(size = 1.5, pch = 16 , color = col) +
      labs(y = "", x = xlab, title = tt) +
      scale_x_continuous(limits = c(0.149, 2.5), breaks = c(0.5, 1.0, 2.0), transform = "log") +
      ggthemes::theme_few(base_size = 10) +
      theme(plot.title = element_text(hjust = 0, face = "bold"),
            plot.title.position = "plot")
  }
  
  panel_a <- do_plot(ggplot(df, aes(x = estimate, xmin = lci, xmax = uci, y = forcats::fct_rev(trial))),
                     col = "gray60", tt = paste0("Data: ", title_lab, " ratio and 95% CI of each trial"), xlab = paste(x_lab, "(95% CI)"))
  panel_b <- do_plot(ggplot(freq_ef, aes(x = estimate, xmin = lci, xmax = uci, y = forcats::fct_rev(lab))), tt = "A. Frequentist meta-analysis", xlab = paste(x_lab, "(95% CI)"))
  panel_c <- do_plot(
    ggplot(bayes_fit, aes(x = estimate, xmin = lci, xmax = uci, y = tau))  +
      # some manipulation to make hte y axis ticks have nice greek letters
      scale_y_discrete(
        labels = c(
          expression(tau[sigma]==0.05),
          expression(tau[sigma]==0.125),
          expression(tau[sigma]==0.5)
        )
      ),
    tt = "B. Bayesian meta-analysis with different\npriors for between-trial heterogeneity", 
    xlab = paste(x_lab, "(95% CrI)"))
  
  # grob the table 
  data_subset <- select(df, result = trial, estimate, lci, uci)
  freq_subset <- select(freq_ef, result = lab, everything())
  bayes_subset <- select(bayes_fit, result = tau, estimate, lci, uci)
  
  make_table <- function(datain){
    datain |>
      mutate(across(where(is.numeric), ~formatC(.x, format = "f", digits = 2, width = 4, flag = "0"))) |> 
      mutate(txt_result = paste0(estimate, " (", lci, " - ", uci, ")")) |> 
      select(Source = result, `RR (95% CI or CrI)` = txt_result) |> 
      flextable::flextable(cwidth = 1.5) |>
      flextable::align(align = "right", j = 2, part = "all") |> 
      flextable::gen_grob(fit = "auto", just = "centre")
  }
  a <- make_table(data_subset) 
  b <- make_table(freq_subset) 
  c <- make_table(bayes_subset)
  
  abstract <- cowplot::plot_grid(
    a, b, c,
    ncol = 1, 
    align = "v",
    rel_heights = c(4, 2, 3)
  )
  plot_data <- function(datain){
    datain |> 
      mutate(across(where(is.numeric), ~formatC(., format = "f", digits = 2, width = 4, flag = "0"))) |> 
      mutate(txt_result = paste0(estimate, " [", lci, "; ", uci, "]")) |> 
      select(Source = result, `RR (95% CI or CrI)` = txt_result) |> 
      ggplot(aes(x = 1, y = forcats::fct_rev(Source), label = `RR (95% CI or CrI)`)) +
      xlim(c(0.9, 1.2)) +
      geom_text(size = 12, size.unit = "pt") +
      theme_void(base_size = 10)
  }
  a <- plot_data(data_subset)
  b <- plot_data(freq_subset)
  c <- plot_data(bayes_subset |> mutate(result = forcats::fct_rev(result)))
  
  plot_combined <- cowplot::plot_grid(
    panel_a, a,
    panel_b, b,
    panel_c, c,
    ncol = 2,
    align = "h",
    rel_heights = c(4, 2, 3),
    rel_widths = c(6, 4)
  )
  
  just_the_pooled_numbers <- cowplot::plot_grid(
    # to leave space for a title later
    #cowplot::plot_grid(
      NULL, NULL, 
      panel_b + theme(plot.title.position = "panel", plot.title = element_text(size = 10, face = "plain")) + scale_x_continuous(limits = c(0.495, 1.4), breaks = c(0.5, 0.8, 1.0, 1.25), transform = "log"), 
      b,
      panel_c + theme(plot.title.position = "panel", plot.title = element_text(size = 10, face = "plain")) + scale_x_continuous(limits = c(0.495, 1.4), breaks = c(0.5, 0.8, 1.0, 1.25), transform = "log"), 
      c,
      ncol = 2,
      align = "h",
      rel_heights = c(0.25, 2, 3),
    # ),
    # cowplot::plot_grid(
    #   NULL, 
    #   b,
    #   c,
    #   ncol = 1,
    #   align = "v",
    #   rel_heights = c(0.25, 2, 3)
    # ),
    # ncol = 2,
    #align = "h",
    rel_widths = c(4, 6)
  ) 
  
  return(list(panel_a, a, panel_b, b, panel_c, c, abstract, plot_combined, just_the_pooled_numbers))
}
plot_rec_cnpt <- plot_results(df = iron_rec_cnpt, freq_fit = freq_rec_cnpt, bayes_fit = bayes_estimates[[1]]|>filter(parameter == "beta"), rr_or_hr = "RR")
plot_rec_cnpt[[9]]
plot_rec_cnpt[[8]]

plot_rec_hfh <- plot_results(df = iron_rec_hfh, freq_fit = freq_rec_hfh, bayes_fit = bayes_estimates[[2]]|>filter(parameter == "beta"), rr_or_hr = "RR")
plot_tte_cnpt <- plot_results(df = iron_tte_cnpt, freq_fit = freq_tte_cnpt, bayes_fit = bayes_estimates[[3]]|>filter(parameter == "beta"), rr_or_hr = "HR")
plot_tte_cvd <- plot_results(df = iron_tte_cvd, freq_fit = freq_tte_cvd, bayes_fit = bayes_estimates[[4]]|>filter(parameter == "beta"), rr_or_hr = "HR")
plot_tte_acm <- plot_results(df = iron_tte_acm, freq_fit = freq_tte_acm, bayes_fit = bayes_estimates[[5]]|>filter(parameter == "beta"), rr_or_hr = "HR")

## plots for HFA slides with zoomed numbers
ggsave(plot_rec_cnpt[[9]] + labs(title = "Total HFH and CV death"), filename = here::here("output/hfa_figures/primary_pooled.pdf"), width = 6, height = 4, units = "in")
ggsave(plot_tte_cvd[[9]], filename = here::here("output/hfa_figures/cvd_pooled.pdf"), width = 6, height = 4, units = "in")

## output all the total estimate panels
ggsave(plot_rec_cnpt[[8]], filename = here::here("output/fairhf2/fig2a_forest_rec_cnpt.pdf"), width = 3, height = 4, units = "in")
ggsave(plot_rec_hfh[[8]], filename = here::here("output/fairhf2/fig2b_forest_rec_hfh.pdf"), width = 3, height = 4, units = "in")
ggsave(plot_tte_cnpt[[8]], filename = here::here("output/fairhf2/fig2d_forest_tte_cnpt.pdf"), width = 3, height = 4, units = "in")
ggsave(plot_tte_cvd[[8]], filename = here::here("output/fairhf2/fig2d_forest_tte_cvd.pdf"), width = 3, height = 4, units = "in")
ggsave(plot_tte_acm[[8]], filename = here::here("output/fairhf2/fig2e_forest_tte_acm.pdf"), width = 3, height = 4, units = "in")

# for abstract submission
ggsave(plot_rec_cnpt[[8]], filename = here::here("output/fairhf2/iron_abstract_combined_bigchronictrials.jpeg"), width = 820*0.5 , height = 1080*0.5, units = "px", scale = 2)

cowplot::plot_grid(
  plot_rec_cnpt[[9]], 
  plot_rec_hfh[[9]],
  plot_tte_cnpt[[9]],
  plot_tte_cvd[[9]],
  plot_tte_acm[[9]],
  labels = levels(all_iron_estimates$outcome), label_size = 8, hjust = -0.1,
  ncol = 2
) 
ggsave(filename = here::here("output/fairhf2/fig2_all_forest.pdf"), width = 10, height = 10, units = "in")
ggsave(filename = here::here("output/fairhf2/fig2_all_forest.tiff"), width = 10, height = 10, units = "in")


# summarising tau estimates -----------------------------------------------
number_to_character_output <- function(df){
  cols <- c("estimate", "lci", "uci")
  
  df |> 
    mutate(across(
      all_of(cols),
      ~ formatC(
        .x,
        digits = 2,
        width = 4,
        format = "f",
        flag = "0"
      )
    )) |>  
      mutate(
        summ = paste0(estimate, " (", lci, "-", uci, ")")
      ) |> 
      select(
        1, summ
      )
}
merge_bayesian_estimates <- function(listin){
  number_to_character_output(listin |> filter(parameter=="beta")) |> 
    bind_cols(
      number_to_character_output(listin |> filter(parameter=="tau"))[2]
    ) 
} 

outcome_vector <- rep(levels(all_iron_estimates$outcome), each = 3)
bayes_results_table <- purrr::map(bayes_estimates, merge_bayesian_estimates) |> 
  bind_rows() |> 
  janitor::clean_names() |> 
  rename(trt_effect = summ_2, tau_estimate = summ_3) |> 
  mutate(outcome = outcome_vector)

# summarising the frequentist fits ---------------------------------------
all_freq_results <- function(freq_fit){
  freq_trt <- dplyr::bind_cols(
    lab = c("Common effect", "Random effect"),
    estimate = exp(c(freq_fit$TE.fixed, freq_fit$TE.random)),
    lci = exp(c(freq_fit$lower.fixed, freq_fit$lower.random)),
    uci = exp(c(freq_fit$upper.fixed, freq_fit$upper.random))
  ) |> 
    number_to_character_output()
  
  freq_tau <- dplyr::bind_cols(
    lab = c("Common effect", "Random effect"),
    estimate = c(freq_fit$tau, freq_fit$tau),
    lci = c(freq_fit$lower.tau, freq_fit$lower.tau),
    uci = c(freq_fit$upper.tau, freq_fit$upper.tau)
  ) |> 
    number_to_character_output() 
  
  freq_trt |> 
    bind_cols(
      freq_tau[2]
    )
}

freq_summ <- purrr::map(list(freq_rec_cnpt, freq_rec_hfh, freq_tte_cnpt, freq_tte_cvd, freq_tte_acm), all_freq_results) |> 
  bind_rows() |> 
  janitor::clean_names() |> 
  rename(tau = lab, trt_effect = summ_2, tau_estimate = summ_3) |> 
  mutate(outcome = rep(levels(all_iron_estimates$outcome), each = 2)) |> 
  mutate(
    tau_estimate = ifelse(tau == "Common effect", "", tau_estimate)
  )

# the mega-output table ---------------------------------------------------
bayes_gt <- bayes_results_table |> 
  bind_rows(freq_summ) |> 
  tidyr::pivot_longer(cols = c(trt_effect, tau_estimate), names_to = "estimate", values_to = "value") |> 
  tidyr::pivot_wider(names_from = tau, values_from = value) |> 
  mutate(
    estimate = factor(estimate, labels = c("Tau", "Average treatment effect")),
    outcome = factor(outcome, levels = levels(all_iron_estimates$outcome))
    ) |> 
  gt::gt()

bayes_gt |> 
  gt::gtsave(here::here("output/fairhf2/table2_bayesian_results.docx"))

# exploring predictions with different tau  -------------------------------
new_trial <- data.frame(trial="newstudy", sd = 100000)

num_to_printchar <- function(x){
  formatC(x, digits = 2, width = 3 , flag = 0, format = "f", big.mark = ",")
}

forestplot_bayesmeta <- function(brms_object, fillcol, rawdata = iron_data){
  set.seed(1342)
  
  # Study-specific effects are deviations + average
  out_r <- spread_draws(brms_object, r_trial[trial,term], b_Intercept) |> 
    mutate(b_Intercept = r_trial + b_Intercept) 
  
  # Pooled effect
  out_f <- spread_draws(brms_object, b_Intercept) |> 
    mutate(trial = "Pooled")
  
  # Predicted effect in 1000 new studiess
  out_predict <- posterior_linpred(brms_object,
                                   newdata = new_trial,
                                   # apply inverse link function
                                   transform = FALSE, 
                                   # allows new studies
                                   allow_new_levels = TRUE,
                                   # and samples these according to the model
                                   sample_new_levels = "gaussian",
                                   ndraws = 1000
  ) |> 
    as.data.frame() |> 
    rename(b_Intercept = V1) |> 
    mutate(trial = "Predicted")
  
  # Combine Pooled and study-specific effects' data frames
  out_all <- bind_rows(out_r, out_f, out_predict) |> 
    ungroup() |>
    mutate(b_Intercept = exp(b_Intercept)) |> 
    # Ensure that Pooled effect is on the bottom of the forest plot
    mutate(trial = str_replace_all(trial, "\\.", " ")) |> 
    # tidybayes garbles names so fix here
    mutate(trial = factor(trial, levels  = c("Predicted", "Pooled", "FAIR-HF2", "HEART-FID", "IRONMAN", "AFFIRM-AHF", "CONFIRM-HF", "FAIR-HF"))) 
  
  # Data frame of summary numbers
  out_all_sum <- group_by(out_all, trial) |> 
    median_qi(b_Intercept) 
  
  # Add predictive probability of RR < 1
  post_pred_prob <- out_predict |> 
    mutate(rr_lt_1 = b_Intercept < 0) |> 
    summarise(post_pred_prob = round(100*sum(rr_lt_1)/n(), 0)) |> 
    mutate(trial = "Predicted")
  
  # Draw plot
  out_all |> 
    ggplot(aes(b_Intercept, trial)) +
    # Pooled
    geom_vline(xintercept = pull(out_all_sum[out_all_sum$trial == "Pooled", "b_Intercept"]), linewidth = 0.7, lty = 1) +
    # Zero
    geom_vline(xintercept = 1, linewidth = .25, lty = 2) +
    stat_dots(data = ~filter(.x, trial == "Predicted"), col = fillcol, fill = fillcol) +
    stat_halfeye(data = ~filter(.x, trial != "Predicted"), .width = c(.8, .95), fill = fillcol) +
    # Add text labels
    geom_text(
      data = mutate(out_all_sum, across(where(is.numeric), num_to_printchar)), 
      aes(label = str_glue("{b_Intercept} ({.lower}, {.upper})"), x = 1.15),
      hjust = 0,
      position = position_nudge(y = .4)
    ) +
    # Observed as empty points
    geom_point(
      data = rawdata |> mutate(trial = str_replace_all(trial, "\\.", " ")), 
      aes(x=estimate), position = position_nudge(y = -.2), shape = 1 
    )  +
    scale_x_continuous(limits = c(0.25, 3), breaks = c(0.5, 1.0, 2), transform = "log") +
    labs(x = "RR", y = "") +
    ggthemes::theme_few()
}

pal_cols <- ggsci::pal_jama("default")(3)
fp1 <- forestplot_bayesmeta(bayesian_fits[[1]]$ranef_brms_0pt5, fillcol = pal_cols[1], rawdata = iron_rec_cnpt) + labs(title = bquote(tau[sigma] == 0.5))
fp2 <- forestplot_bayesmeta(bayesian_fits[[1]]$ranef_brms_0pt125, fillcol = pal_cols[2], rawdata = iron_rec_cnpt)  + labs(title = bquote(tau[sigma] == 0.125))
fp3 <- forestplot_bayesmeta(bayesian_fits[[1]]$ranef_brms_0pt05, fillcol = pal_cols[3], rawdata = iron_rec_cnpt)  + labs(title = bquote(tau[sigma] == 0.05))

plot_grid(
  fp1, fp2, fp3, ncol = 3
)
ggsave(here::here("output/fairhf2/fig3_iron_tau_forestplots.pdf"), width = 14, height = 4.5, units = "in")
ggsave(here::here("output/fairhf2/fig3_iron_tau_forestplots.tiff"), width = 14, height = 4.5, units = "in")

# summarising bayesian posterior probabilities ----------------------------
post_prob <- function(brmsfit, threshold){
  spread_draws(brmsfit, b_Intercept) |>
    summarise(mean(b_Intercept < threshold))
}

post_prob(bayesian_fits[[1]]$ranef_brms_0pt5, 0)
post_prob(bayesian_fits[[1]]$ranef_brms_0pt125, 0)
post_prob(bayesian_fits[[1]]$ranef_brms_0pt05, 0)

post_prob(bayesian_fits[[1]]$ranef_brms_0pt5, log(0.9))
post_prob(bayesian_fits[[1]]$ranef_brms_0pt125, log(0.9))
post_prob(bayesian_fits[[1]]$ranef_brms_0pt05, log(0.9))

post_prob(bayesian_fits[[1]]$ranef_brms_0pt5, log(0.8))
post_prob(bayesian_fits[[1]]$ranef_brms_0pt125, log(0.8))
post_prob(bayesian_fits[[1]]$ranef_brms_0pt05, log(0.8))

get_posterior_probs <- function(model_list){
  tau5 <- as_draws_df(model_list$ranef_brms_0pt5)$b_Intercept |> exp()
  tau125 <- as_draws_df(model_list$ranef_brms_0pt125)$b_Intercept |> exp()
  tau05 <- as_draws_df(model_list$ranef_brms_0pt05)$b_Intercept |> exp()

  thresholds <- c(1, 0.9, 0.8)
  
  calc_post_probs <- function(effect){
    tibble(avg_effect = effect) |> 
      summarise(
        `1`   = 100*mean(avg_effect < 1),
        `0.9` = 100*mean(avg_effect < 0.9),
        `0.8` = 100*mean(avg_effect < 0.8),
        .groups = "drop"
      ) |>
        tidyr::pivot_longer(everything(), names_to = "threshold", values_to = "post_prob")
  }
  bind_rows(
    mutate(calc_post_probs(tau5), model = "tau5"),
    mutate(calc_post_probs(tau125), model = "tau125"),
    mutate(calc_post_probs(tau05), model = "tau05")
  )
}

bayes_posterior_probs <- purrr::map(bayesian_fits, get_posterior_probs)

outcome_vector_postprob <- rep(levels(all_iron_estimates$outcome), each = 9)

all_bayes_estimates_postprob <- bind_rows(bayes_posterior_probs) |> 
  mutate(outcome = factor(outcome_vector_postprob, levels = levels(all_iron_estimates$outcome))) |> 
  janitor::clean_names() |> 
  tidyr::pivot_wider(names_from = threshold, values_from = post_prob) |> 
  dplyr::select(outcome, everything()) |> 
  dplyr::arrange(model, outcome)

gt::gt(all_bayes_estimates_postprob) |> 
  gt::gtsave(here::here("output/fairhf2/table9_bayesian_posterior_probs.docx"))


# focus on predictions and tau 0.125 --------------------------------------
brms_object <- bayesian_fits[[1]]$ranef_brms_0pt125
fillcol <- pal_cols[2]

# Study-specific effects are deviations + average
out_r <- spread_draws(brms_object, r_trial[trial,term], b_Intercept) |> 
  mutate(b_Intercept = r_trial + b_Intercept) 

# Pooled effect
out_f <- spread_draws(brms_object, b_Intercept) |> 
  mutate(trial = "Pooled")

# Predicted effect in 100 new studiess
set.seed(1342)
out_predict <- posterior_linpred(brms_object,
                                 newdata = new_trial,
                                 # apply inverse link function
                                 transform = FALSE, 
                                 # allows new studies
                                 allow_new_levels = TRUE,
                                 # and samples these according to the model
                                 sample_new_levels = "gaussian",
                                 ndraws = NULL) |> 
  as.data.frame() |> 
  rename(b_Intercept = V1) |> 
  mutate(trial = "Predicted")

# Combine Pooled and study-specific effects' data frames
out_all <- bind_rows(out_r, out_f, out_predict) |> 
  ungroup() |>
  mutate(b_Intercept = exp(b_Intercept)) |> 
  # Ensure that Pooled effect is on the bottom of the forest plot
  mutate(trial = str_replace_all(trial, "\\.", " ")) |> 
  # tidybayes garbles names so fix here
  mutate(trial = factor(trial, levels  = c("Predicted", "Pooled", "FAIR-HF2", "HEART-FID", "IRONMAN", "AFFIRM-AHF", "CONFIRM-HF", "FAIR-HF"))) 

# Data frame of summary numbers
out_all_sum <- group_by(out_all, trial) |> 
  median_qi(b_Intercept)

# Add predictive probability of RR < 1
post_pred_prob <- out_predict |> 
  mutate(rr_lt_1 = b_Intercept < 0) |> 
  summarise(post_pred_prob = round(100*sum(rr_lt_1)/n(), 0)) |> 
  mutate(trial = "Predicted")

# Draw plot
pooled_avg <- pull(out_all_sum[out_all_sum$trial == "Pooled", "b_Intercept"])
orange_summ <- out_all |> 
  ggplot(aes(x = b_Intercept, y = trial)) +
  # Zero
  geom_vline(xintercept = 1, linewidth = .25, lty = 2) +
  stat_halfeye(
    data = ~mutate(.x, b_Intercept = ifelse(trial == "Predicted", NA, b_Intercept)),
    .width = c(0), col = NA, fill = fillcol, normalize = "all", height = 0.75) +
  stat_dots(
    data = ~filter(.x, trial == "Predicted"), 
    col = fillcol, fill = fillcol) +
  # Add text labels
  geom_text(
    data = mutate(out_all_sum, across(where(is.numeric), num_to_printchar)) |> 
      filter(trial %in% c("Predicted", "Pooled")), 
    aes(label = str_glue("{b_Intercept} ({.lower}, {.upper})"), x = 1.15),
    hjust = 0,
    position = position_nudge(y = .4)
  ) +
  # Observed as empty points
  geom_pointrange(
    data = iron_rec_cnpt |> mutate(trial = str_replace_all(trial, "\\.", " ")), 
    aes(xmin=lci, x = estimate, xmax = uci), position = position_nudge(y = -.2), 
    shape = 1, linetype = "dashed", size = 0.4
  )  +
  scale_x_continuous(limits = c(0.18, 2), breaks = c(0.5,0.8, 1.0, 1.25), transform = "log") +
  labs(x = "RR", y = "") +
  ggthemes::theme_few()

orange_summ
ggsave(orange_summ, filename = here::here("output/fairhf2/fig3_orange_summary.pdf"), width = 6.5, height = 4.5, units = "in")
ggsave(orange_summ, filename = here::here("output/fairhf2/fig3_orange_summary.tiff"), width = 6.5, height = 4.5, units = "in")

## without Predicted
pooled_avg <- pull(out_all_sum[out_all_sum$trial == "Pooled", "b_Intercept"])
orange_summ_nopredict <- out_all |> 
  filter(trial != "Predicted") |> 
  ggplot(aes(x = b_Intercept, y = trial)) +
  # Zero
  geom_vline(xintercept = 1, linewidth = .25, lty = 2) +
  stat_halfeye(
    data = ~mutate(.x, b_Intercept = ifelse(trial == "Predicted", NA, b_Intercept)),
    .width = c(0), col = NA, fill = fillcol, normalize = "all", height = 0.75) +
  stat_dots(
    data = ~filter(.x, trial == "Predicted"), 
    col = fillcol, fill = fillcol) +
  # Add text labels
  geom_text(
    data = mutate(out_all_sum, across(where(is.numeric), num_to_printchar)) |> 
      filter(trial %in% c("Pooled")), 
    aes(label = str_glue("{b_Intercept} ({.lower}, {.upper})"), x = 1.15),
    hjust = 0,
    position = position_nudge(y = .4)
  ) +
  # Observed as empty points
  geom_pointrange(
    data = iron_rec_cnpt |> mutate(trial = str_replace_all(trial, "\\.", " ")), 
    aes(xmin=lci, x = estimate, xmax = uci), position = position_nudge(y = -.2), 
    shape = 1, linetype = "dashed", size = 0.4
  )  +
  scale_x_continuous(limits = c(0.18, 2), breaks = c(0.5,0.8, 1.0, 1.25), transform = "log") +
  labs(x = "RR", y = "") +
  ggthemes::theme_few()

orange_summ_nopredict
ggsave(orange_summ_nopredict, filename = here::here("output/fairhf2/fig3_orange_summary_nopredict.pdf"), width = 6, height = 4.5, units = "in")

## without Predicted
pooled_avg <- pull(out_all_sum[out_all_sum$trial == "Pooled", "b_Intercept"])
orange_summ_nopredict <- out_all |> 
  filter(trial != "Predicted") |> 
  ggplot(aes(x = b_Intercept, y = trial)) +
  # Zero
  geom_vline(xintercept = 1, linewidth = .25, lty = 2) +
  stat_halfeye(
    data = ~mutate(.x, b_Intercept = ifelse(trial == "Predicted", NA, b_Intercept)),
    .width = c(0), col = NA, fill = fillcol, normalize = "all", height = 0.75) +
  stat_dots(
    data = ~filter(.x, trial == "Predicted"), 
    col = fillcol, fill = fillcol) +
  # Add text labels
  geom_text(
    data = mutate(out_all_sum, across(where(is.numeric), num_to_printchar)) |> 
      filter(trial %in% c("Pooled")), 
    aes(label = str_glue("{b_Intercept} ({.lower}, {.upper})"), x = 1.15),
    hjust = 0,
    position = position_nudge(y = .4)
  ) +
  # Observed as empty points
  geom_pointrange(
    data = iron_rec_cnpt |> mutate(trial = str_replace_all(trial, "\\.", " ")), 
    aes(xmin=lci, x = estimate, xmax = uci), position = position_nudge(y = -.2), 
    shape = 1, linetype = "dashed", size = 0.4
  )  +
  scale_x_continuous(limits = c(0.18, 2), breaks = c(0.5,0.8, 1.0, 1.25), transform = "log") +
  labs(x = "RR", y = "") +
  ggthemes::theme_few()

orange_summ_nopredict
ggsave(orange_summ_nopredict, filename = here::here("output/fairhf2/fig3_orange_summary_nopredict.pdf"), width = 6, height = 4.5, units = "in")


## without Predicted
pooled_avg <- pull(out_all_sum[out_all_sum$trial == "Pooled", "b_Intercept"])
data_only <- out_all |> 
  filter(trial != "Predicted") |> 
  ggplot(aes(x = b_Intercept, y = trial)) +
  # Zero
  geom_vline(xintercept = 1, linewidth = .25, lty = 2) +
  stat_halfeye(
    data = ~mutate(.x, b_Intercept = ifelse(trial == "Predicted", NA, b_Intercept)),
    .width = c(0), col = NA, fill = "white", normalize = "all", height = 0.75) +
  stat_dots(
    data = ~filter(.x, trial == "Predicted"), 
    col = fillcol, fill = fillcol) +
  # Observed as empty points
  geom_pointrange(
    data = iron_rec_cnpt |> mutate(trial = str_replace_all(trial, "\\.", " ")), 
    aes(xmin=lci, x = estimate, xmax = uci), position = position_nudge(y = -.2), 
    shape = 1, linetype = "dashed", size = 0.4
  )  +
  scale_x_continuous(limits = c(0.18, 2), breaks = c(0.5,0.8, 1.0, 1.25), transform = "log") +
  labs(x = "RR", y = "") +
  ggthemes::theme_few()

data_only
ggsave(data_only, filename = here::here("output/fairhf2/fig3_dataonly.pdf"), width = 6, height = 4.5, units = "in")


out_all |> 
  filter(trial != "Predicted") |> 
  ggplot(aes(x = b_Intercept, y = trial)) +
  # Zero
  geom_vline(xintercept = 1, linewidth = .25, lty = 2) +
  stat_halfeye(
    data = ~mutate(.x, b_Intercept = ifelse(trial == "Predicted", NA, b_Intercept)), 
    .width = c(0), fill = fillcol) +
  # Add text labels
  geom_text(
    data = mutate(out_all_sum, across(where(is.numeric), num_to_printchar)) |> 
      filter(trial %in% c("Pooled")), 
    aes(label = str_glue("{b_Intercept} ({.lower}, {.upper})"), x = 1.15),
    hjust = 0,
    position = position_nudge(y = .4)
  ) +
  # Observed as empty points
  geom_pointrange(
    data = iron_rec_cnpt |> mutate(trial = str_replace_all(trial, "\\.", " ")), 
    aes(xmin=lci, x = estimate, xmax = uci), position = position_nudge(y = -.2), 
    shape = 1, linetype = "dashed", size = 0.4
  )  +
  scale_x_continuous(limits = c(0.18, 2), breaks = c(0.5,0.8, 1.0, 1.25), transform = "log") +
  labs(x = "RR", y = "") +
  ggthemes::theme_few()

ggsave(here::here("output/fairhf2/fig3_orange_summary_nopredicted.pdf"), width = 6, height = 4.5, units = "in")

out_all |> 
  filter(trial != "Predicted") |> 
  ggplot(aes(x = b_Intercept, y = trial)) +
  # Zero
  geom_vline(xintercept = 1, linewidth = .25, lty = 2) +
  stat_halfeye(
    data = ~mutate(.x, b_Intercept = ifelse(trial == "Predicted", NA, b_Intercept)), 
    .width = c(0), fill = "white", col = "white") +
  # Observed as empty points
  geom_pointrange(
    data = iron_rec_cnpt |> mutate(trial = str_replace_all(trial, "\\.", " ")), 
    aes(xmin=lci, x = estimate, xmax = uci), position = position_nudge(y = -.2), 
    shape = 1, linetype = "dashed", size = 0.4
  ) +
  scale_x_continuous(limits = c(0.18, 2), breaks = c(0.5,0.8, 1.0, 1.25), transform = "log") +
  labs(x = "RR", y = "") +
  ggthemes::theme_few()

ggsave(here::here("output/fairhf2/fig3_orange_summary_dataonly.pdf"), width = 6, height = 4.5, units = "in")




# Draw plot
pooled_avg <- pull(out_all_sum[out_all_sum$trial == "Pooled", "b_Intercept"])
out_all |> 
  filter(trial %in% c("Predicted", "Pooled")) |> 
  ggplot(aes(x = b_Intercept, y = trial)) +
  # Zero
  geom_vline(xintercept = 1, linewidth = .25, lty = 2) +
  stat_halfeye(
    data = ~mutate(.x, b_Intercept = ifelse(trial == "Predicted", NA, b_Intercept)), 
    .width = c(0), fill = fillcol) +
  stat_dots(
    data = ~filter(.x, trial == "Predicted"), 
    col = fillcol, fill = fillcol) +
  # Add text labels
  geom_text(
    data = mutate(out_all_sum, across(where(is.numeric), num_to_printchar)) |> 
      filter(trial %in% c("Predicted", "Pooled")), 
    aes(label = str_glue("{b_Intercept} ({.lower}, {.upper})"), x = 1.15),
    hjust = 0,
    position = position_nudge(y = .4)
  ) +
  scale_x_continuous(limits = c(0.18, 2), breaks = c(0.5,0.8, 1.0, 1.25), transform = "log") +
  labs(x = "RR", y = "") +
  ggthemes::theme_few()

ggsave(here::here("output/fairhf2/fig3_orange_summary_predicted_pooled.pdf"), width = 6, height = 2.5, units = "in")


# check prediction interval method makes sense ----------------------------
model <- bayesian_fits[[1]]$ranef_brms_0pt125
draws <- as_draws_df(model)
mu    <- draws$b_Intercept
tau   <- draws$sd_trial__Intercept

set.seed(1342)
pred_log <- posterior_linpred(model,
                              newdata = data.frame(trial = "newstudy", sd = 0),
                              transform = FALSE,
                              allow_new_levels = TRUE,
                              sample_new_levels = "gaussian",
                              ndraws = NULL)[, 1]   # all draws, in the same order as draws

dev <- pred_log - mu        # the new-trial deviation from the mean, per draw

# 1. Deviation should be N(0, tau^2) draw by draw, so dev / tau should be ~ N(0, 1)
sd(dev / tau)               # expect ~1
mean(dev / tau)             # expect ~0

# 2. Pooled check against the mixture formula
sd(pred_log)                # observed predictive SD
sqrt(var(mu) + mean(tau^2)) # expected from the mixture
