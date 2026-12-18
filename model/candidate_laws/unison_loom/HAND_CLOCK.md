# Which clock predicts the hand signs?

**2a · Observer measurements.** The separate hand detector strongly
distinguishes a fixed turn per active write from a turn scaled by the
[loop height](LAPSE.md). Most readings involve carriage. **Among hands
that stayed at one home the height comparison is unresolved.**

**2b · Agreement.** Homes 0 and 79 on L1, or 0 and 319 on L2, agree on
the [active records](manifest.json). They can repeat this comparison
after receipt. An active write counts three local appointments at the
origin. It provides no conversion to elapsed proper time.

[Calculation](hand_clock.py) · [Counts and conditional scores](hand_clock.json)
· [Independent serial checks](test_hand_clock.py)

## Hold out the signs

Use the eight existing settlements through active write 24, including
each earlier stop. This is the [previous numerical forecast window](RESULTS.md).
This retrospective test reuses outcomes examined for other questions.
No sign fits a rate, selects a corner or sets a cut. For each home use
its least numbered incident hexagon, extending [home 0's convention](TICK.md).
Several homes can use the same corner.

From the paired opening differences and contact receipts the
[reader](reader.py) predicts the complex doublet trace before each
update. Write \(h\) for half its absolute value. This is a predicted
response with a [separate detector check](LAPSE.md). Under the
[ruler identification](RULER.md) of a fixed reference and radius \(r\)
it would give \(h=\sqrt{1-r^2}\). Actual loops vary. No observer is
assumed to remain at fixed radius.

The incoming hand at each home rotates its last two components by
\(\exp(-i\pi d/6)\) before its contacts. The [declared law](law.py)
sets \(d=1\). Replace this increment alone. Keep all turns at contacts,
carriage, link transports, read bases and resets. The home holding a
hand **before** the crossings supplies its increment. Only load changes
trigger the final sign measurement. Both outcomes reset the hand.

The alternatives use \(h\), \(h^2\), zero, or the actual zero-or-one
increment of the [noisy counter](tick.py) from that corner's records.
Only the last uses measured loop reports. An additional retrospective
control divides \(h\) by its mean over all home-writes of that settlement
in the window. It matches total phase across homes, can exceed one and
does not give a local clock available in advance.

## Can the detector tell?

For every trigger let \(p_i,q_i\) be the respective forecasts for plus
under the written turn and an alternative. Under the independent
instrument law, conditioning on contrasts, transactions and loop
readings leaves independent sign draws. Signs affect neither the loop
evolution nor the stop, and the reset forgets both outcomes. Thus the
conditional log score gain for the written turn is

\[
 G=\sum_i \bigl(y_i\log(p_i/q_i)+(1-y_i)\log[(1-p_i)/(1-q_i)]\bigr),
\]

with \(y_i=1\) for plus. Substitute \(p_i\) or
\(q_i\) for \(y_i\) to get the corresponding mean. For either vector
\(u\), the variance is
\(\sum_i u_i(1-u_i)(\operatorname{logit} p_i-\operatorname{logit} q_i)^2\).
The JSON also gives minus the log of the product of
\(\sqrt{p_iq_i}+\sqrt{(1-p_i)(1-q_i)}\). The product bounds the sum
of the two error probabilities for choosing the larger likelihood,
since the smaller of two probabilities never exceeds their geometric
mean. These are conditional design comparisons of fixed alternatives.
They do not require a normal approximation.

| Alternative | L1 gain | L2 gain | L2 mean ± SD under written turn | L2 without 6093 |
|---|---:|---:|---:|---:|
| Height | 43.10 | 198.06 | 212.58 ± 21.82 | 162.92 |
| Squared height | 54.93 | 304.62 | 292.96 ± 25.12 | 243.60 |
| Zero | 110.50 | 592.28 | 549.12 ± 34.21 | 449.00 |
| Height at equal total phase | 25.11 | 134.06 | 135.79 ± 17.72 | 112.36 |
| Counted tick | 68.22 | 325.22 | 303.92 ± 25.81 | 259.82 |

Gains are in nats for 984, 5,272 and 3,919 signs respectively.
For the L2 height comparison the alternative predicts
−212.33 ± 21.47 and the error bound is \(\exp(-51.45)\).
The four individual L2 gains range from 35.14 to 60.42.
L1-9092 gives −0.08. These comparisons share signs.

Every crossing changes both endpoint loads and therefore triggers
resets. A hand with no crossing on the measured write remained at its
home since its last reset or preparation. On these **176 L2 signs**
the height gain is **−1.06** against conditional expectations
1.69 ± 1.80 and −2.04 ± 2.37. On the 48 L1 signs it is −0.07.
At home 0 alone, including carriage, the 19 L2 signs give +0.70.
The detector loses most of its discrimination on these subsets.

## Scope for de Sitter holography

This tests a specific coupling to an existing independent detector.
The ordinary increment was supplied by Loom. Changing this turn
leaves the loop and gate comparisons unchanged. Nothing here makes
the ordinary turn universal proper time or excludes other clock
assignments. A stationary comparison requires repeated matched
locations, a shared reference and independent signal or clock returns.

The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
also needs separate field evidence. The two powers of the height here
are rival rates. They do not establish the value and normal derivative
spectra of **lem:two-readings**, the suppression of higher connected
correlations in **prop:history-filter**, or the local reconstruction
in **prop:seam-diamond**. Even such a reconstruction would need its
clock and spatial readings identified on those same records for
**thm:fisher-static-patch**.

~~~sh
python -B -m model.candidate_laws.unison_loom.hand_clock
python -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_hand_clock.py
~~~
