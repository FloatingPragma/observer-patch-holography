# Moving the sign and reading the interference

**Observer 1 sees a phase reversal when the order of two sets of
paid round trips is exchanged.** Every trip comes straight back along
the same contact. This rules out an explanation by enclosed area alone.
Adding a hold on the same contact before each move removes the
reversal. The [fixed-home test](INTERFERENCE.md) already gives an
internal mechanism for such a signal.

[Full channel calculation](retraces.py) · [Order test on four trips](SPLIT.md)
· [Independent polarization calibration](../frames/AXES.md)

## 2a · Preparation, clocks and outcomes

Use the [same two input preparations, terminal measurement and score
$Z$](INTERFERENCE.md#2a--two-readings-at-the-same-detector). Change
the intermediate offers. Each digit now sends the vacancy from
0 to its neighbour and back. Ports 0, 1, 5 mean neighbours 6, 1, 4.
Use load setting 1 out and 0 back. Each move is repeated through
joint readiness. The signed traveller takes two positive turns
in its own frame per trip. The displaced single is measured at
each move. Keep every refusal, work answer and phase reading.
No hand is reset.

* A is **5505500005005055550000**. Search on polarization alone,
  with the same axis reversal target below .001 in amplitude as
  [before](INTERFERENCE.md), using eleven trips on each side of
  the search and allowing only ports 5 and 0.
* B is **111**, an axial half-turn on its own contact.
* After AB or BA, or after two repetitions, send the double 2→1
  and cancel 0–1. Home 1 reports its final phase. Home 0 matches
  the departing and returning signs by the load and payment at
  each shared contact. Holders count ready replies on their own
  clocks, including a ready reply when the other waits.

Each outward leg reduces both prices from 3.5 to 3. The refund
restores both prices, the blank edge and the initial loads. All
settings are funded. Approval probability on every attempt is at
least $\exp(-7/16)$. These are supplied sequences of offers with
native replies. The reported numbers are calculated probabilities.

| Trips | $Z$ starting with A | $Z$ starting with B | Final polarization mismatch |
|---:|---:|---:|---:|
| 25 | −.04086848 + .07085895i | .04093213 − .07095109i | .0027364 rad |
| 50 | .00535516 + .00337638i | .00537273 + .00338317i | .0037484 rad |

The [frame calculation](INTERFERENCE.md#1--predict-the-sign-from-polarization-alone)
uses the measured hold matrices squared in the opposite sense.
The axial survival probability under A is $4.67990\,10^{-7}$.
The relative half-traces are −.999999064 and +.999998244.
The first measured complex ratio is −1.001365 − .000111i.
The second is 1.002920 − .000574i. The raw second-pass contrast
has magnitude only .00633. Claims about these small differences
use the finite calculation. No sampled run resolved them.

## 1 · What the first prediction missed

The polarization prediction multiplies the first order's $Z$ by
the ratio of upper amplitudes for the two orders. After 25 trips
this works within $2\,10^{-11}$. After 50 trips it predicts a ratio
of .998610 − .001255i, missing the complex second reading by
**.000027623**. The reason is measurable at home 1.

On a specified complete history the moving sign has a triplet
operator and a scalar times a doublet rotation. The readiness
and the incoming link are scalar on the doublet. Each displacement
is a product followed by an exchange, and the displaced single
receives a sharp tag. Its probabilities multiply the unnormalized
signal. The axial block B preserves the reference line $e_0$
and its orthogonal complement. In AB versus BA, one can move
the whole B record across A. Their peers are disjoint. Every
peer sees the same prior records, and the reference entry is
identical since B multiplies the reference by the same scalar
on either end.

In ABAB the B between the two A blocks has a fresh peer 1.
In BABA that middle B has a previously measured peer 1. A phase
answer 0 or 3 leaves a superposition of ground and upper scores.
It changes the distribution of waits on the next visit. Replacing
the inner B with a copy of the outer B can change the reference
entry, despite identical prices and numbers of questions approved.

### Two independent ways to recover the prediction

1. **Fixed score.** Start the single at 1 in $e_1$ instead of
   $e_3$. Throughout B its hand stays in the excited triplet
   plane. Only tags 1 and 2 occur there and both have the same
   readiness. Summing over its answers now gives the same B
   map on every visit. All trials count.
2. **Returned tag.** Prepare at 1 a uniformly chosen ray of its
   own phase analyser. Score the terminal difference times the
   indicator that its last single tag before 2→1 equals the
   preparation tag. Score zero on mismatches. Do not divide by
   the match rate. Moving the final B record to the front now
   permutes closed histories of the peer. The old last block's
   input tag becomes the new initial tag with the same weight
   $1/5$. All its other local weights are unchanged. The
   interior B stays the same, and the moved B multiplies the
   same ground entry at opposite ends.

| Calibration | Trips | A first | B first |
|---|---:|---:|---:|
| Fixed score | 25 | −.037525 + .071664i | .037585 − .071757i |
| Fixed score | 50 | .005665 + .003064i | .005661 + .003053i |
| Returned tag | 25 | −.023558 + .041967i | .023595 − .042021i |
| Returned tag | 50 | .002679 + .001617i | .002677 + .001611i |

In all four tests the independently predicted multiplier gives
the B-first contrast within $2\,10^{-11}$. Starting on the same
contacts and adding one hold before every leg cancels the doublet
turns. At 25 trips the original opening then gives
.000835 − .010206i for **both** orders. The control adds clock
ticks. On the uncorrected 50-trip control a residual .00000114
remains. Both calibrations remove it.

### Reproducing the calculation

The [checker](retraces.py) sums the three rejected joint readiness
outcomes as an entrywise geometric series on each pair. Their
combined multiplier has magnitude below .355. On approval use
the [full instrument](../../quantum/instrument.py) with all three
work answers and five phase tags. Carry the tag left at each of
the three neighbours separately, with one extra label for a fresh
hand. Check trace preservation on every input and each terminal
tag distribution, including the fully dephased control. Home 2
brings an upper double regardless of the old single at 1.
The last detector sums all 225 approved terminal branches.

## 2b · Which rotation?

A rule that transports a frame by a fixed map on a link and its
inverse on the immediate return has trivial transport on every
word here. A turn associated with each approval fits the data.
Directions and paid legs are fixed under the added holds, while
elapsed ticks can change. These observations establish an internal
phase response. To relate it to space one needs independently
measured bearings, lengths and a transport rule predicting a
second loop, including its reversal. No spatial spin or exchange
grade follows from these records.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.retraces
~~~
