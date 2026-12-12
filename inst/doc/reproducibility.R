## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", eval = FALSE)

## ----seed-fixed-vs-sequential, eval = TRUE------------------------------------
library(EDI)
set.seed(1)
n = 20
X = data.frame(x1 = rnorm(n), x2 = rnorm(n))

# Fixed design: the seed is applied at the start of every draw.
fixed = DesignFixedBernoulli$new(n = n, response_type = "continuous", seed = 42, verbose = FALSE)
fixed$add_all_subjects_to_experiment(X)
a = fixed$draw_ws_according_to_design(1)
invisible(runif(3))                    # unrelated random-number use in between
b = fixed$draw_ws_according_to_design(1)
identical(a, b)                        # the second call re-seeds and repeats the first draw

# Sequential design: each assignment is seeded from (seed, subject index).
enroll_all = function(extra_draws = 0) {
  des = DesignSeqOneByOneBernoulli$new(n = n, response_type = "continuous", seed = 42, verbose = FALSE)
  for (i in 1:n) {
    invisible(runif(extra_draws))      # random-number use between assignments
    des$add_one_subject_to_experiment_and_assign(X[i, , drop = FALSE])
  }
  des$get_w()
}
identical(enroll_all(), enroll_all(3)) # three runif() draws before each assignment: same allocation

# The session's own stream is untouched by seeded assignments.
set.seed(7); u_alone = runif(2)
set.seed(7); u_around = c(runif(1), {enroll_all(); runif(1)})
identical(u_alone, u_around)

## ----seed-sequential-reload, eval = TRUE--------------------------------------
des = DesignSeqOneByOneBernoulli$new(n = n, response_type = "continuous", seed = 42, verbose = FALSE)
for (i in 1:10) des$add_one_subject_to_experiment_and_assign(X[i, , drop = FALSE])
trial_file = tempfile(fileext = ".rds")
saveRDS(des, trial_file)
for (i in 11:n) des$add_one_subject_to_experiment_and_assign(X[i, , drop = FALSE])
uninterrupted = des$get_w()

set.seed(999)                          # stands in for a new session's state
resumed = readRDS(trial_file)
for (i in 11:n) resumed$add_one_subject_to_experiment_and_assign(X[i, , drop = FALSE])
identical(resumed$get_w(), uninterrupted)

## ----seed-sequential-unseeded-reload, eval = TRUE-----------------------------
set.seed(42)
des0 = DesignSeqOneByOneBernoulli$new(n = n, response_type = "continuous", verbose = FALSE)
for (i in 1:10) des0$add_one_subject_to_experiment_and_assign(X[i, , drop = FALSE])
trial_file0 = tempfile(fileext = ".rds")
saveRDS(list(design = des0, rng = .Random.seed), trial_file0)
for (i in 11:n) des0$add_one_subject_to_experiment_and_assign(X[i, , drop = FALSE])
uninterrupted0 = des0$get_w()

set.seed(999)                          # a new session's state
saved = readRDS(trial_file0)
assign(".Random.seed", saved$rng, envir = globalenv())
for (i in 11:n) saved$design$add_one_subject_to_experiment_and_assign(X[i, , drop = FALSE])
identical(saved$design$get_w(), uninterrupted0)

## ----seed-inference, eval = TRUE----------------------------------------------
saved$design$add_all_subject_responses(rnorm(n))
inf = InferenceAllSimpleMeanDiffPooledVar$new(saved$design, verbose = FALSE)
inf$set_seed(3)
p_first = inf$compute_rand_two_sided_pval(r = 199, show_progress = FALSE)
ci_first = inf$compute_bootstrap_confidence_interval(B = 499, type = "percentile",
                                                     show_progress = FALSE)

# A fresh object with the same seed, after unrelated random-number use.
invisible(runif(10))
stream_before = .Random.seed
inf2 = InferenceAllSimpleMeanDiffPooledVar$new(saved$design, verbose = FALSE)
inf2$set_seed(3)
inf2$clear_randomization_cache()       # force a fresh draw of the permutations
identical(p_first, inf2$compute_rand_two_sided_pval(r = 199, show_progress = FALSE))
identical(ci_first, inf2$compute_bootstrap_confidence_interval(B = 499, type = "percentile",
                                                               show_progress = FALSE))
identical(stream_before, .Random.seed) # the caller's stream was not touched

