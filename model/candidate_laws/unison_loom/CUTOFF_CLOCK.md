# How much time can one origin spend before a return?

**2a · A conditional clock exclusion.** Under the
[four-label premises](CUTOFF.md#2b--four-labels-suffice-to-exclude-a-plane)
and the calibrated hand model, identifying the optical clock
directly with hand modular flow performs poorly. The pooled
log likelihood advantage of the smaller spheres' calibration
is at least 45.99 natural log units. An independent continuous
bound gives 46.05. Restricting the comparison to home 0 or to
hands without a swap leaves the test inconclusive.

[Addresses and probabilities](cutoff_origin.json) · [Reader](cutoff_origin.py)
· [Independent checks](test_cutoff_clock.py) · [Plan](CUTOFF_PLAN.md)
· [Finite inequalities](Cutoff.lean)

## 2b · Bound one clock without synchronizing the others

Use the notation of the [placement proof](CUTOFF.md).
At any n from 2 onward, take j to be the first neighbour
in i's stored parent list. Let u and v be the respective
opposites of i and j. Two packets suffice.

| Packet | Reaches | Misses |
| --- | --- | --- |
| j at n−1 | i at n | v at n+1 |
| u at n | v at n+1 | i at n+2 |

Then \(C_i(n+2)-C_i(n)<r_i+r_j-d-g\).
The right side is at most \(2d_{iv}\), by the triangles
through v and i. This first comparison does not require the
measured packets to be returned unchanged.

Write M for the largest parent lag, 23, and L for the last
active label. From \(k=L-2M\) home i can get a commitment
to v and back by L. Every import bounds a travel cost
from above by the available optical interval. The sum gives
\(2d_{iv}\le T_i(L)-T_i(k)\). This holds for a relay chain
with waiting. A recorded payload can take longer than a direct
flight.

Take \(l=\min(k,52)\), \(N=\lfloor l/2\rfloor\).
Sum the two-label bounds starting at 2, 4, through 2N.
The self import at l+1 bounds \(T_i(l)\) from above by
\(C_i(l+1)\), and \(C_i(2)\le T_i(2)\). Thus

\[
 T_i(l)-T_i(2)<N[T_i(L)-T_i(k)].
\]

In an expanding flat de Sitter chart let z be the limiting
optical time. By \(l\le k\) the remaining optical time
at 2 is less than \((1+N)[z-T_i(l)]\). For a comoving
origin this means \(H\Delta\tau<\log(1+N)\).
See the [spacetime paper's paired clock](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
and [calibration](MODULAR_CLOCK.md). Identifying the two
modular parameters directly means
\(H\Delta\tau=2\pi\Delta u\) and the analyser phase
is \(\log(3)\Delta u\). The allowed *total* absolute
phase for disjoint intervals is at most
\(\log(3)\log(1+N)/(2\pi)\). Each interval can take
either orientation. The test therefore tolerates variable
speeds of the hand within that bound.

| Settlement | l | k | N | Radians available per origin | Signs | Lower log advantage |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| L2-6093 | 52 | 119 | 26 | 0.5763 | 1,263 | 7.51 |
| L2-7093 | 41 | 41 | 20 | 0.5324 | 1,259 | 18.97 |
| L2-8093 | 20 | 20 | 10 | 0.4194 | 728 | 19.49 |
| L2-9093 | — | — | — | — | 0 | Return window too short |

Values in the last column are rounded down individually.
Using 24 as the last eligible sign instead gives a summed
advantage above 47. This reuses the same histories.

## 2a · What entered the likelihood

Start with the recorded opening comparisons, load changes,
addresses and hand signs. Use the [specified analyser](CLOCK_FIT.md)
and reconstruct transport from these settings. The alternative
predicts phase 0.525344 radians per write, fitted on L1.
This gives about 0.47819 modular units per write under the
chosen reference. The instrument did not measure that increment
on every write. A hand may arrive at another home on its final
write. Charge the interval to its reset origin and take the
outcome at the receiving address. Use only complete disjoint
intervals from label 2 through l.

For each sign the predicted probability is
\(a+\Re(b e^{-i\phi})\) with the appropriate sign convention.
Each row in the [evidence](cutoff_origin.json) gives origin,
final write, interval length, receiver, plus flag, stayed flag,
then the offset and real and imaginary coefficients for plus.
The [second reconstruction](return_clock.py) agrees on the
reference probabilities to within five parts in ten billion
through 52. A probability allowance of \(10^{-7}\) on the
restricted side is a numerical sensitivity setting. It does
not bound a systematic error in the instrument model.

The [calculation](cutoff_clock.py) divides the available
phase into 128 cells. Maximize each sign probability over
its closed cell, charging only the lower endpoint against
the common budget. Dynamic programming maximizes the product
over those relaxed allocations. Independently, the
[dual bound](test_cutoff_clock.py) prices each radian and
uses midpoint derivative bounds over 256 cells. Giving
the whole allowance to *each* sign removes the exclusion.
Preservation of the budget across resets is essential.

At a fixed design, conditional on settings and the reset
protocol, the reference likelihood divided by the supremum
under the restriction is bounded by the ratio to the true
likelihood if the restriction holds. That ratio has expectation
at most one. Log 20 is a one-sided 5% reference for a fixed
comparison. The 11 signs originating at 0 give 2.63, and the
60 unmoved signs give −7.90. These are retrospective experiments
on reused data with no correction for selecting among questions.
The conclusion depends on transported hands, the stipulated
instrument and the physical meaning of the missing receptions.
The fitted clock in [the event chart](CUTOFF.md) leaves the
conversion between u and H free. All three scale histories
then give the same conditional sign probabilities.

## Earlier tests with stronger assumptions

The [six-packet search](cutoff_paths.py) was the starting point.
A committed packet is either included by a target label or absent
then. For a physical lower bound assume its absence forbids
arrival by the common cutoff. In order, X reaches A at s and
misses B at u, Y reaches B at u and misses A at v, P reaches
A at v and misses Q at z, A at l reaches Q at z. A at k
reaches B, which can return a commitment to A by f.
Here \(l\le k\). This avoids timing self storage.

Subtracting each hit from its paired miss bounds the corresponding
cutoff difference. Sum these and subtract the cost AQ.
By [elapsed](Cutoff.lean) the early elapsed optical interval
is less than the late return interval plus

\[
 \Delta=(XB-XA-AB)+(YA-YB-BA)+(PQ-PA-AQ).
\]

Each two-letter term denotes that delivery's cost. Fixed
shortest distances give \(\Delta\le0\). Allowing total excess
up to a fraction \(\rho\) of the remaining optical time at s
gives the phase limit \(\log(3)\log(2/(1-\rho))/(2\pi)\).
There is no such bound for unconstrained routing.

| Absences treated as limits | Windows with signed launches | Hand signs | Lower log advantage at zero excess |
| --- | ---: | ---: | ---: |
| [Parent ancestry alone](cutoff_paths.json) | 1,175 | 2,836 | 280.35 |
| [Appointments or loop copies](cutoff_channels.json) | 987 | 1,452 | 124.66 |
| [Appointments followed by loop copies](cutoff_response.json) | 856 | 640 | 10.23 |
| Extra shared step before appointments | 26 | 10 | 0.63 |
| Universal consent allowed | 0 | 0 | No test |

The windows are chosen by availability of the launches,
preferring longer early spans then larger gaps. The
[sign reversal check](cutoff_replay.py) changes only a
committed sign in a copy, recomputes all affected hashes
and checks the first difference. This verifies 3,808 distinct
launches and 10,349 target checks for the first row.
[Receipt](cutoff_replay.json) · [Sensitivity](cutoff_clock.json).
A reversal tests ancestry. Hand signs have no feedback into
the later force. Allowing 95% excess in the first row gives
7.00 and 99% gives an inconclusive result. The auxiliary
matched triples in the search include earlier launches
overlapping the early clock span and are outside this
nonoverlap argument.

These tests share many signs. Their values cannot be added.
The placement in this study assumes only the opposite
absences. None of these stronger menus is required of it.
Without any physical absence bound one can always shrink
the sites until all direct trips fit the shortest active
interval, then store and forward only one parent layer
per write. The same ancestry survives with arbitrarily
rapid expansion on a finite sample.
