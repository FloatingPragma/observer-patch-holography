# Do the count and the placement of positive signs both transfer?

**1 · 2a · 2b.** Exactly one fresh Thread sphere at L3, seed
1513001. Retain it unconditionally and do not pool it with the
[earlier L3](RESULTS.md). Run the same complete two-order
settlement. Home 0 uses the supplied $\pi/(6\log3)$ reference
interval per active origin write and the first 22 active labels,
checking the delivery at 1279. Use exactly the [same selection
and dephasing alternative](PHASE_PLAN.md), including all releases
with charged motion on at least two earlier writes. Report
whole-history error but require both forecast implementations to
agree within $10^{-7}$ on every release through 22. Keep the
comparisons conditional on the exogenous settings, with independent
signs given the settings. No parameter fit or additional stimulus.

Use **two separate checks**. A success on one cannot replace a
failure on the other. Before attaching the signs, compute both
probability forecasts. Apply $10^{-7}$ adverse probability
padding throughout. This is an allowance for numerical uncertainty,
not a formal bound on floating point arithmetic.

1. Under retention, convolve the Bernoulli laws of the individual
   reports. Report the smaller inclusive tail doubled and capped
   at 1. Flag a count discrepancy at 0.01 if even its upper
   bound falls below 0.01. If the interval straddles the
   threshold leave the count undecided. Otherwise report
   compatibility. A compatible count does not validate calibration.
2. Condition each model on the total number of positive signs.
   Compare their probabilities of the observed locations, using
   a two-sided likelihood ratio threshold of 200 as in the first
   test. Require the adverse log bound to exceed $\log 200$ in
   one direction, otherwise leave open. Report the unconditional
   ratio and number without like-charge meetings for context only.

For the tails shift all positive probabilities up and down,
clipping to the unit interval. For the conditional probability of
one pattern the worst inputs decrease each observed sign's
probability. This follows by dividing every competing pattern
probability by that of the observed pattern. Each factor that
changes is a failure to success odds ratio for matching the
observed sign. Reverse the shifts for an upper bound. If a
needed probability vanishes under padding leave that comparison
undecided. Report no combined significance or physical identity.
