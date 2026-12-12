## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## ----setup--------------------------------------------------------------------
library(EDI)
set.seed(20261117)

n = 50
X = data.frame(
  age = round(rnorm(n, 45, 12)),
  bmi = round(rnorm(n, 27, 4), 1)
)
true_effect = 2

## ----design-------------------------------------------------------------------
des = DesignFixediBCRD$new(n = n, response_type = "continuous", verbose = FALSE)
des$add_all_subjects_to_experiment(X)
des$assign_w_to_all_subjects()
w = des$get_w()                                  # 0/1 treatment vector
table(w)

y = 10 + true_effect * w + 0.1 * X$age - 0.3 * X$bmi + rnorm(n, sd = 3)
des$add_all_subject_responses(y)

## ----inference----------------------------------------------------------------
inf = InferenceContinOLS$new(des, verbose = FALSE)
inf$num_cores = 1L

inf$compute_estimate()
inf$compute_asymp_confidence_interval(alpha = 0.05)
inf$compute_asymp_two_sided_pval()

## ----rand---------------------------------------------------------------------
inf$set_seed(1)
inf$compute_rand_two_sided_pval(r = 200, show_progress = FALSE)

## ----suite--------------------------------------------------------------------
suite = InferenceSuite$new(des)
res = suite$run_all_inference(screen = TRUE, plots = FALSE, num_cores = 1L,
                              methods = c("wald", "score", "lik_ratio"), max_secs_per_class = 15)

## ----helper-------------------------------------------------------------------
fixed_design = function(response_type, make_y) {
  des = DesignFixediBCRD$new(n = n, response_type = response_type, verbose = FALSE)
  des$add_all_subjects_to_experiment(X)
  des$assign_w_to_all_subjects()
  y = make_y(des$get_w())
  if (is.list(y)) do.call(des$add_all_subject_responses, y) else des$add_all_subject_responses(y)
  des
}

## ----tour-incidence-----------------------------------------------------------
des_inc = fixed_design("incidence", function(w) rbinom(n, 1, plogis(-0.5 + 1.2 * w)))
inf_inc = InferenceIncidExactFisher$new(des_inc, verbose = FALSE)
inf_inc$compute_exact_two_sided_pval_for_treatment_effect()
inf_inc$compute_exact_confidence_interval(alpha = 0.05)

## ----tour-count---------------------------------------------------------------
des_cnt = fixed_design("count", function(w) rnbinom(n, size = 2, mu = exp(1 + 0.5 * w)))
inf_cnt = InferenceCountNegBin$new(des_cnt, verbose = FALSE)
inf_cnt$num_cores = 1L
inf_cnt$compute_score_confidence_interval(alpha = 0.05)

## ----tour-proportion----------------------------------------------------------
des_prp = fixed_design("proportion", function(w) {
  mu = plogis(-0.3 + 0.6 * w)                    # mean proportion by arm
  rbeta(n, 10 * mu, 10 * (1 - mu))
})
inf_prp = InferencePropBetaRegr$new(des_prp, verbose = FALSE)
inf_prp$num_cores = 1L; inf_prp$set_seed(1)
inf_prp$compute_bootstrap_confidence_interval(alpha = 0.05, B = 501, show_progress = FALSE)

## ----tour-survival------------------------------------------------------------
des_srv = fixed_design("survival", function(w) {
  t_event = rexp(n, exp(-2 - 0.7 * w)); t_cens = rexp(n, 0.05); cens = t_cens < t_event
  list(ys = ifelse(cens, NA, t_event), y_Ls = ifelse(cens, t_cens, NA), y_Rs = ifelse(cens, Inf, NA))
})
inf_srv = InferenceSurvivalCoxPHRegr$new(des_srv, verbose = FALSE)
inf_srv$num_cores = 1L
inf_srv$compute_lik_ratio_confidence_interval(alpha = 0.05)
inf_srv$compute_lik_ratio_two_sided_pval()

## ----tour-ordinal-------------------------------------------------------------
des_ord = fixed_design("ordinal", function(w) as.integer(cut(0.8 * w + rlogis(n), c(-Inf, -1, 0, 1, Inf))))
inf_ord = InferenceOrdinalPropOddsRegr$new(des_ord, verbose = FALSE)
inf_ord$num_cores = 1L; inf_ord$set_seed(1)
inf_ord$compute_rand_two_sided_pval(r = 200, show_progress = FALSE)

