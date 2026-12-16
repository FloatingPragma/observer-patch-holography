# A gravity control at equal exterior frequency

**2a · The five-answer entropy grows by .314993 nats at fixed
mean log exterior multiplicity.** A two-source lottery fixes the
chance of an outside answer before the four inside frequencies are
compared. On the uniform reference the same detector admits an exact
entropy balance at fixed material area. These tests separate a
change in frequencies from a change in the number of available
outside answers.

[Same seven exterior frequencies and a delayed signal](phase_exterior.md) ·
[Terminal bins](matched_outside_input.json) · [Results](matched_outside.json) ·
[Calculation](matched_outside.py) · [Controls](test_matched_outside.py)

## Reproduce the two surface measurements

Use the [eleven-home guide](../row_04/rail_tag.md) and its calibrated
[exterior readers](../row_27/rail_match.md) at Level 202 r3000, seed
2026120202, release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. The surface reconstruction team's
16 December signal file supplied the G trials at two and three
complete returns. Its digest matches the field calibration. The
J and D comparison below uses new calculated probabilities.

Use one positive and ten vacancies with one external third at
G (1597177767). Give each sharp launch its unique balanced tree
flux. Hold the faces. Stop without intermediate readings after
ten or fifteen continuing material writes, including waits.
Allow three field writes at the stop. P and Q independently
decode the signed terminal bin. Group outcomes as G, A, B, J
and outside. The seven outside names are C, D, E, H, K, L, F.

There are 134,217,728 trials per receiver and stop. Conditional on
the bin calibration, a union bound over 44 one-home frequencies and
two second-return outside indicators gives an absolute allowance
.000213 at failure probability at most .0005. The largest discrepancy
from the registered prediction is below .000062. Intervals below
propagate those sampling errors through each entropy term.

## Why the original comparison balances

Let q denote the five frequencies, u = (1,1,1,1,7)/11, H their
Shannon entropy and Q(q) = q₅ ln 7 the mean log number of exterior
completions in the register. The uniform launch gives u because
the squared amplitudes of a unitary have unit row and column sums.
For every distribution on these reports,

    H(q) + Q(q) = ln 11 − D(q ∥ u).

Expand the logarithms in relative entropy D to verify the identity.
Consequently every probability-preserving tangent at u gives
H′ = −Q′. This [finite first-law balance](shared_ceiling.md)
already holds with all eleven positions and their ruler fixed.

| G launch at two returns compared with u | P | Q receiver |
|---|---:|---:|
| Outside frequency | .187454 | .187506 |
| Entropy gain, nats | .38393–.38537 | .38399–.38544 |
| Mean log multiplicity loss, nats | .87312–.87396 | .87302–.87386 |

The gap .48876 in the calculated trial is the relative entropy.
In a proposed bound Q₀−Q₁ ≤ η(A₀−A₁)+b the unchanged material
ruler therefore requires **b ≥ .87302** on the simultaneous
intervals. Taking b below .3834 on this evidence would exclude
a measured alternative by assumption. This is a bound on a
particular interpretation of the ruler.

## An independent test at fixed outside weight

Let pᵢ be the predicted outside probability after two returns from
home i. A lottery launches at D (1597177739) with probability

    α = (pG−pJ)/(pD−pJ) = .11110792,

and at J (1597177432) otherwise. The schedule, exterior and detector
stay fixed. No individual inside frequency enters α. The three
outside probabilities are .18749627, .09374883 and .93750000 for
G, J and D respectively. Even the fixed choice 1/9 keeps the
multiplicity change below .000006 nat in the calculation.

| Stop at two returns | G | A | B | J | Outside |
|---|---:|---:|---:|---:|---:|
| J or D | .471497 | .004010 | .070061 | .266936 | .187496 |
| G | .324074 | .130840 | .232591 | .124999 | .187496 |

On replacing a fraction x of the lottery by G launches, Q is
constant, while H′(0) = .833750 and H(1)−H(0) = .314993 nats.
The G samples against the calculated lottery give .31422–.31573.
The lottery leaves room under the entropy ceiling. A positive slope
at that reference does not establish stationarity.

**Reachability control.** L has probability .036077 under the
lottery and zero from G at two returns. Along G–A–B–C–D–L the
contacts occur at writes 2,3,1,2,1 within a return. Two decreases
force a third return. Both receivers then see L with frequency
above .0156. The seven outside labels are available to the
instrument. Only six have nonzero probability on the earlier G
launch. Every interior mixture 0 < x < 1 retains all seven.

**2b · Remaining comparison.** An independent boundary measurement
on the same matched launches must establish the proper volume,
the physical area response and the appropriate regional entropy.
A fixed alphabet cannot establish those from the five frequencies.
The [signed work experiment](contact_transfer.md) uses a separate
inventory and cannot supply this launch's stress by substitution.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.matched_outside` from the repository root.
