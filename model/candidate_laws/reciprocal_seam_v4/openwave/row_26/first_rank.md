# When the GH label resolves a third direction

**2a · Observer measurements.** On the [nine named holders](spot_metric.json),
A through I compare the terminal position of one marker with the disclosed
source choice at G,H. For one fixed marker species, separate position bins
and the [calibrated focus](spot_metric.py) at its centre, the extra Fisher
information from disclosure has rank zero through cut 8, two at cuts 9–11
and three at cut 12. Launch is at cut 1. Cut 12 follows eleven matched updates on fresh
replicas with no intervening read. These are prepared comparisons on the
registered contacts, with cut numbers labelling the common protocol.
They supply neither elapsed proper time nor an area in the consensus geometry.

## Why the early bound holds for any coherent focus

Let the unprobed GH odd rate be \(s=1/3\). Prepare equal numbers of the
two arms \(s\pm h\), \(h=1/24\), by setting the initial odd fraction to
\(2(s\pm h)-1/3\) in the uniform even and odd sectors. G alone is uniformly
mixed on three colours in either arm. Write the position probabilities as
\(P_i\pm hQ_i\), and \(r_i=Q_i/P_i\) on their support. The probability
of the plus arm given position \(i\) is \((1+hr_i)/2\). The information
gained by disclosure is the conditional Bernoulli Fisher matrix

\[
 F_{\rm disclosed}-F_{\rm hidden}
 =h^2\sum_i \frac{P_i}{1-h^2r_i^2}\,dr_i\,dr_i^T.
\]

Thus only score gradients determine rank. [The source calculation](source_metric.py)
uses this quantity divided by \(h^2\), with its continuous limit at zero.
Launch normalization cancels from each score.

Fix a tag and an arbitrary pure superposition on ABCDF independent of the
source. Other holders outside GH carry colour 3 when unmarked. The electric
phase depends only on marker location, since the background colours carry
equal charge. The first DG comparison at 3 sees only the G marginal.
Until DG at 8, marker positions on the left cannot see GH correlations.
On the right the mark can arrive only at G, then split at GH4 and GI5,
each time into an empty marker output. Its probabilities there are also
independent of the source through cut 8. After DG8, only D,G,H,I can have
sensitive positions through cut 11. The only other update outside
that set before cut 11 is BC10. Neither B nor C has received the return. These causal statements also follow from the
[independent propagation check](test_spot_paths.py).

Two complex launch amplitudes suffice for all four sensitive outputs.

* Let \(u\) be the incoming D amplitude at cut 2. E starts without a marker.
  DE2 therefore feeds both D and E from this single input.
* On the complementary branch the marker is on A,B,C,F at cut 3.
  Until CD6 those sites evolve separately from D,E,G,H,I. This branch
  has a common background on the latter sites even when D and G exchange.
  Its only entry into that region before cut 12 comes from C at cut 6,
  with amplitude \(v\).

By linearity each output vector there, for any initial GH colour word,
is \(uU_i+vV_i\) with fixed vectors independent of the focus. Each score
is a ratio of Hermitian quadratic forms in this pair. It depends on the
single complex ratio \(v/u\), or the reciprocal near \(u=0\). At regular
points its differential has at most two real directions. The same pair
works across these stops and both tested GH fluxes at fixed tag, since
changing that flux adds only a common electric phase on the left.
This argument uses a coherent launch. A mixed preparation can vary the
full normalized two-mode density. CD11 admits an additional input from
C and releases the restriction at cut 12.

## What the observers can check

[Interval propagation](first_rank.py) uses 128-bit Arb arithmetic on
the port calibration, the dyadic pilot and all even and odd GH launches.
The D,G minor on the third and first focus coordinates has magnitude
above 0.027 at each of cuts 9–11. At cut 12 the determinant of the C,D,G
score gradients is −0.293877, −0.677394, +0.165009 and +0.124191 in order
of (tag, initial GH flux) = (4,0), (4,6), (5,0), (5,3).
The [receipt](first_rank.json) checks the signs with independent absolute
errors of \(10^{-5}\) per reconstructed gradient entry.

A second check uses only two arm frequencies per position at 13 settings.
Multiply by the calibrated squared launch norm. Each resulting mass is
quartic along an axis, so the centre and offsets \((-2,-1,1,2)\times0.018\)
on each axis give the exact derivative with weights
\((1,-8,8,-1)/(12\times0.018)\). The mean gives the denominator of the
score. Divide the arm difference by \(2h\) for the numerator.
The derivative amplifies absolute mass error by less than 84, the arm
contrast by at most 24. At cut 12 the absolute determinant exceeds 0.08
even for \(10^{-6}\) error per calibrated mass, including any gain error.
This deterministic tolerance presumes the stated focus family. The
frequencies are calculated probabilities, with no sampling precision assumed.

## Why the report format matters

If A and D send one pooled label, its score at cut 10 is
\(Q_D/(P_D+P_A)\). The denominator contains independent launch information.
This label with G and H gives rank three in every panel. At cut 9 a fair
coin routing half the D reports into A also gives rank three from pooled A,
retained D and G. A separate control keeps the full positions and species
labels on tag 4 and 5 trials with zero GH flux. The D4,D5,G5 determinant
at cut 9 is 0.142698. No such comparison can distinguish the arms through
cut 8.

Pooling can reduce each of the disclosed and hidden Fisher matrices by
different amounts. Their difference has no corresponding monotonicity.
The third direction thus depends on the record being compared. Interpreting
it as a third physical distance requires an independent geometric calibration.

Run from the repository root

```sh
python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.first_rank
python -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_first_rank.py
```
