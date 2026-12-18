# How the matched hand test works

[Conclusion and example](GAP_CLOCK.md) · [Data](gap_clock.json)
· [Reader](gap_clock.py) · [Checks](test_gap_clock.py)

## 1 · Select by address

Use the four complete L2 [archives](manifest.json), SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
Verify both active commitments and rebuild the parents and roots.
Use all hand intervals from a recorded reset after initialization
through label 24. This is the existing [phase window](CLOCK_FIT.md).
No sign value, simulated link trajectory, scheduler time or
fitted bearing enters the matching rule.

An interval is indexed by origin A, reset label s and positive
number of increments G. For every distinct B find the first
ancestry lag d. Seek all triples

\[
             (A,s,G),\quad (B,s+d,G),\quad (A,s+2d,G).
\]

The parent set at each write contains self and the three
neighbours' preceding versions. Thus the shortest number of
references gives the first outward lag. The [tests](test_gap_clock.py)
also propagate marks from every selected origin and check both
returns, the two resets and the absence of an intervening sign.
Labels identify the events. There is no global time origin here.

| L2 | Triples | Distinct signs | Hands without a swap | Disjoint triples |
|---|---:|---:|---:|---:|
| 6093 | 327 | 410 | 8 | 94 |
| 7093 | 232 | 372 | 8 | 92 |
| 8093 | 266 | 367 | 11 | 85 |
| 9093 | 359 | 436 | 18 | 100 |

Select disjoint triples within each history by decreasing dG,
then decreasing d, then increasing s, A and B. Pass over any
triple that would reuse a sign. The resulting counts at G of
1, 2, 3 and 4 are 357, 11, 1 and 2. This favours long gaps on
long routes without optimizing over sets. The two examples
starting at 0 are a separate overlapping comparison. At g of
0.1 and f of 1 their return signs give a log gain of −0.19,
compared with 53.37 across the disjoint sample.

In the data each sign row gives origin, trigger write, age,
final home, plus bit and no-swap bit. Triples list zero-based
indices into that history's sign array. The three coefficients
are the offset and real and imaginary parts of the interference
amplitude in the [record analyser](clock_fit.py). The signs
are observations. The coefficients are calculated from the
registered instrument, assignments, opening contrasts and
transfers. The [ordered multiplication check](test_clock_fit.py)
tests this response.

## 2a · What the signs measure

Condition on the preparation and transactions, including the
reset pattern. Hand results have no feedback on the transaction
sequence. Every observed hand resets, including after a swap.
Under the sign instrument the selected outcomes are conditionally
independent. At assigned duration u and angular frequency
\(\theta\), the probability of plus is

\[
             p=A+\Re(B e^{-i\theta u}).
\]

The [L1 calibration](modular_clock.json) fixes the reference
frequency at 0.525344 radians per write on a branch without
additional turns. Rescaling by the supplied log odds of three
gives the modular units. The reference predicts all three
durations as G. For each of the 1,585 distinct signs once,
its log likelihood exceeds that of zero turn by 54.27 nats,
half turn rate by 9.95 and double rate by 80.18. Here a nat is
one unit of natural log likelihood. The 45 hands with no swap
give **−2.76**, −2.01 and 8.24 respectively. Every triple uses
at least one transported hand. The first contrast relies on the
calibrated transport. A stationary subset alone does not repeat it.

For probabilities p from the reference and q from a rival,
sum \(\log(p/q)\) on plus and \(\log((1-p)/(1-q))\) on minus.
The stored expected gains replace each summand by its mean
under p. Its variance is \(p(1-p)\) times the squared difference
of its two possible values. Variances add over distinct reports.

## 2b · Compare proper gaps

Take a stationary sequence of comoving light legs and proper
waits as in [the gap equation](GAP_CLOCK.md). The main test
uses both endpoint signs from the **same origin** in each
triple. Supply the emitted gap G. In the alternative clock
reading, let the oscillator count physical time on the return
interval and let the sign probability respond to that duration,
including the known analyser rotations. This is an empirical
alternative to a fixed turn at every write. A measured trip lag
2d supplies the label for the trial flight F of 2df. No evidence
here fixes the conversion f. Each route is tested locally.
Passing all such checks would still leave consistency of their
placement in a single spatial chart to establish.

At each rate 0.01, 0.03, 0.05, 0.1 and the direct L1 conversion,
test f of 0, 0.25, 0.5 and 1. A negative or zero remaining
budget rules out a finite arrival before comparing signs.
For the supplemental relay score use the extra hypothesis of a
return along the same path with immediate reflection. The first
leg's duration J satisfies

\[
          e^{-gJ}=(1+e^{-gF})/2.
\]

This halves the conformal distance. Splitting the first proper
duration equally would be inconsistent with expansion. The
endpoints alone need no such split. Stable waiting elsewhere
can be included in the clock map. The equal-gap limit f of
zero is a numerical control that assigns no duration to travel.

**Frequency uncertainty.** The fixed comparison uses the same
L1 turn for the two clocks. The two endpoints of its reported
outer interval and a shift by one full turn are included as
sensitivity checks, holding the trial rates fixed. Then give
the competing model a free common frequency from zero to
\(4\pi\) and keep the reference fixed. Integer ages alone have a
full-turn ambiguity. Noninteger times in a competing prediction
can break that alias. No bound is claimed beyond these two turns.

For each frequency cell centre and sign, let p be the probability
of the recorded sign and c be B on plus and −B on minus. The
second derivative of p in magnitude is at most \(|c|u^2\).
Use the tangent bound on log and Taylor's bound on p. With cell
radius h, the joint log likelihood is bounded above by its
centre value plus

\[
         h\left|\sum p'/p\right|
                +\frac{h^2}{2}\sum |c|u^2/p .
\]

Start with 4,096 cells per turn. Double until the best sampled
value and the upper bound differ by less than 0.005 nats per
turn. Use a numerical margin of 0.00000001 nats. These are
floating point bounds. The checks independently reconstruct the
trigonometric score, optimize inside the best sampled cell and
test explicit comoving paths with delays.

For a fixed conditional probability law P and a normalized
reference Q frozen on other histories, the probability under
P that \(\log(Q/P)\ge a\) is at most \(e^{-a}\). A lower bound
against every member of a frequency band therefore tests the
whole specified band. This compares fixed physical hypotheses
with a single reference. It gives no population estimate over
new settlements. No correction covers all exploratory questions.

## Order of the checks

The opening comparison motivated repeated launches. Count
matches first, then select by addresses, check the fixed L1
frequency and vary it. After seeing the sensitivity to the
endpoint frequencies, bound both whole turns. The first
calculation divided the proper duration equally between the
legs. The published results use the corrected conformal split
and show the endpoint test separately. These histories have
been used before. No prospective validation is claimed.

From the repository root run

```sh
python -B -m model.candidate_laws.unison_loom.gap_clock
python -B -m pytest -q model/candidate_laws/unison_loom/test_gap_clock.py
cd Lean
lake env lean ../model/candidate_laws/unison_loom/GapClock.lean
```
