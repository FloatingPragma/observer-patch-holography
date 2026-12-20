# Which source can 14 locate?

20 December 2026, before these settlements. The three-coordinate
reduction of [the first remote experiment](chain.py) suggests a
specific observer ambiguity. On the L0 sphere there are 24 edges
touching neither 4 nor 14. At 14 the imaginary loop and outward
electric means during the hold have 42 distinct patterns for the 48
possible signed impulses. In particular edge 5 (1–5) and edge 11
(12–17) at the same sign should agree there, although on the supplied
round chart their midpoints are antipodes. Adding the imaginary loop
at corner 6 from neighbor 13 should give 46 patterns, adding corner 4
from 10 as well should give 48. This is identifiability of means.
Noise can obscure even distinct means.

**1 · Actual repair.** Keep the [remote preparation](REMOTE_PLAN.md)
through write 25. Assign the two highest ballots to the new source
ends, with the higher ballot at the lower address. Keep the remaining
ballots in the same relative order. Keep the same two probes. Release
on 26, require consent, full replay under the opposite order and
20 agreeing receiver commitments. Use default_rng with keys
[202612208, n, stream] where stream 0 supplies detector draws and 1
supplies offers and meter errors. Use n = 0,...,255 for independent
starts. Select one signed impulse per n from a uniform integer in
[0,48) on stream 2, in rising edge order and then sign −,+.
Also run one common-error sweep of all 48 settings with n=256 to
verify the actual aliases and the resolution control. Do not count
those 48 as independent samples. Fix q=+1 at 4 on even n, −1 otherwise.

**2a · Hidden location.** Use the same local channels and periods as
the remote test. Predict all signed means before decoding, using fixed
incidence and the three-coordinate recurrence. Include all locations,
including sources touching a corner of 14. Give the classifier only
the readings, absent any appointment, contact, sign, name, preparation
or seed information. Rank by squared error with equal weight, rounding
the score to ten decimal places to break numerical ties by list order.
Score signed and unsigned location of the winning template. Report
one-history accuracy for 14 alone, with 6, with 6 and 4, and with all
12 loop locations plus only 14's electric readings. Test the local and
two-added signed classifications separately against chance 1/48 at
one-sided p < 0.005. Test whether adding both loops improves the
signed decision by one-sided paired exact test at 0.01. No pooling
of repetitions for these comparisons. Also compare the two-added
joint log score against erasing the impulse and against assigning
each source its antipode with the closer sign (choose using predicted
means alone). Report likelihood ratios against ln 100.

**2b · Agreement and control.** Each home uses the registered
$\pi/(6\log 3)$ per active write. Align delivered loop reports by
origin, corner and write, counting each report once. Require the
coupled local readings to differ by the predicted means to within
$10^{-8}$ on every setting and the ambiguous pair to separate at
the two additional corners. Distinguish resolving an edge address
from inferring a physical range. No marker radius, orbital dynamics
or clock redshift is assumed.
