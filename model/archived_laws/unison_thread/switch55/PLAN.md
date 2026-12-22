# Can one changing hand period be distinguished?

**2a · 2b.** Use only the delivered active history of the ordinary
L3-1643001 sphere at 397, checked against 440 at seal. No new
settlement. Use [the original archive](../one_write/large.json).
This is a retrospective test. The earlier [return study](../route_hand/README.md)
used some signs in these archives. The ordinary 397 itinerary and
the absence of a sign on 55 at 397 are known.

Before computing any realized ratio here, an inspection of the
trigger mask and conditional probabilities found 50 signs on 54,
51 on 55, 512 distinct first readings by 75 from the 1,280 hands
present at the start of 55. The 512 give an expected nominal
log advantage of 42.51 over a common stop on 55. Independent
link calculations differed by up to 3.75e−8 in probability. The
two readings at 397 alone have expected optimal classification
success 57.0% under equal priors. These design calculations used
no sign values for scoring. They motivated retaining the earlier
75-write horizon and comparing only the common turn on 55.

Use the earliest release on each of these hand lineages through
75. Condition on all supplied settings, opening contrasts,
pulses, gains, appointments and link calibration. Keep every turn
except the free advance at write 55 fixed at nominal. Test a
**common** pair of phases on all hands that write. Keep the
stationary component fixed and vary the triplet tangent and
doublet phases over their whole torus. No other rates fitted.
Nominal means the phases of the registered hand per reference tick.
Zero turns off just this free advance. Report local signs,
contributions from releases on 55, and cumulative log ratios as
diagnostics. The single primary sample is all 512.

Use the nominal likelihood as the fixed numerator. Exclude a
candidate when its likelihood is at most one hundredth of that
numerator. Invert the same rule for a conditional 99% confidence
set, enclosing cells throughout the torus by a uniform
log-likelihood upper bound. Limit the finest side to 2π/1024.
Report the induced duration projection on [0,12] nominal ticks,
the first triplet turn. Check long-duration near-aliases.
Treat calibration, numerical error and past reuse separately.
Require two probability calculations and a uniform discrepancy
check over phases, with 0.000001 probability allowance. If the
check fails, keep the result unresolved. No post-selection of
a shorter sign history to recover a positive result.
