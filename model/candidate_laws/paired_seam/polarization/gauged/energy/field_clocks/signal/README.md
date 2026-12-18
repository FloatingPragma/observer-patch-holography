# Can an observer predict a signal from beyond the next loop?

On three faces sharing links, yes. A receiver calibrates a
neutral matter instrument before opening the signal window.
This predicts which sign to read and the first appointment
at which the pulse separates from a blank. With three
disjoint faces the same procedure finds no crossing.

On Level 1, use observer 12 at one end and 25 at the other.
At the stronger interaction 12 books a comparison every
21 local ticks and 25 every 25 local ticks. The first
crossings occur at 105 and 125 respectively. The two
experiments have separate start flags. No shared time
origin or travel distance enters the prediction.

In a [second comparison](HANDS.md) the two observers
receive the readings of two spinning probes in place
of a duration. The same spin dynamics give a separate
[test of a charged transition](SPECTRUM.md).

Run the [field clock report](../README.md) and read the signal
and separated entries. The program uses the same settling,
archive digests and monitoring bounds. It gives the following
calculated resolutions for the stronger interaction. Each row
orders the receiving end first.

| Level | Receiver | Sender | Tick at crossing | Last sign | Minimum gap at last appointment |
| --- | ---: | ---: | ---: | --- | ---: |
| 1 | 12 | 25 | 105 | Y | 1.279 |
| 1 | 25 | 12 | 125 | Y | 1.188 |
| 4 | 768 | 12 | 105 | Y | 1.275 |
| 4 | 12 | 768 | 125 | X | 1.084 |

## 1 · What is free to change?

Use the pentagon through home 0. Take the first hexagon in
contact order sharing an edge with it. Cross to its opposite
edge for the third face. On Level 1 these are $(0,16,12,8,4)$,
$(0,3,1,18,19,16)$ and $(1,25,66,28,18)$. No contact joins
the two end faces. The [booking](operator.py) names the
first home of each end outside the middle face as receiver.
Each face has at least one edge belonging only to it.

Prepare the settled matter word and zero exterior flux.
Check all spectators. Inside, keep all three circulations
free. The three boundary cycles form a basis for the
divergence-free changes. Adding a face along one edge adds
one more edge than vertex and leaves a private edge to
read its label. There are $13^3=2197$ words. On a shared
edge the opposite orientations give price $f(u-v)$ for
the two labels $u,v$. Computing two independent face
prices would change the experiment.

Build the half prices and the equal magnetic shares $F_x$
on this basis. A frozen matter configuration contributes
the same $a=1+2\lambda S$ as in the
[single-face comparison](../README.md). Every excluded
face has at least two edges outside the active region,
since it shares at most one with each of three
faces. Two excluded faces can have at most one in common.
Their shifts therefore contribute only the usual scalar
from inverse pairs. Up to that scalar and other constant
terms the projected generator is

$$
 H=a\sum_x F_x-\frac{\lambda}{2}\sum_{xy}K_{xy}F_x F_y .
$$

## 2a · Calibrate without seeing a trip

Use three X reversals in neutral slot 8 at the receiving
home. As in the [matter clock](../README.md) form $B$
and the spin mate decrease $C$. They read $2tMa$ and
$4\lambda t M^2$, respectively, at the local tick $t$.
Measure the decrease $\delta_j$ in the ordinary reversal
when the end face alone carries label $j$. For a face of
length $L$ the two neighbouring shares give weight
$w=5/3$. Thus $\delta_j=2\lambda t M w f(j)$.

On two other copies hold the positive or negative
superposition of 0 and 1 on this face. The field share
has expectation $(f(1)\mp\beta/L)/2$, with $\beta$ the
coefficient of the magnetic term. The ordinary neutral
reversals $D_+,D_-$ distinguish the two signs.
The [reader](calibration.py) needs only these comparisons.

$$
 ta f(j)=\frac{B\delta_j}{w C},\qquad
 ta\beta=\frac{BL(D_+-D_-)}{w C},\qquad
 \frac{\lambda}{ta^2}=\frac{C}{B^2}.
$$

With those prices and magnetic shift the share is $ta F_x$.
The last coefficient converts the product of two such
shares into the quadratic term per tick. The two observers
compare their gear ratio four ways using the hand, first
price, magnetic term and inverse interaction coefficient.
The clocks must stay repeatable within each comparison.
The reader receives the reciprocal wiring and the matched
form of the interaction. Neither the bare coefficients nor
timings from an earlier signal enter. The calibration
uses the diagonal instrument including the stated rotated
basis choices, with the [phase error budget](../DETECTION.md).

## 2b · What both ends can test

Prepare the receiver's loop in the positive sum of 0 and 1
with the middle label zero. At its local launch the sender
chooses 0 or 3. Use a supplied common release for each
copy. Read the receiver's $X$ and $Y$ signs on separate
copies. The label is accessible on its private edge. The
rotation adds one circulation around its own perimeter.
Every other outcome and failed check scores zero.

At each end book eight local delays in equal increments.
Round $0.25/(ta f(1))$ to an integer tick using the centre
of the calibrated price. For each sign compare pulse to
blank. Mark the first appointment where the larger
absolute difference exceeds 0.38, requiring every earlier
interval below threshold. Preserve a tie as unresolved.
The level and coupling survey informed the choice of
threshold, grid and launch. This tests an implication
of the rule with those settings. It supplies no independent
fit to a physical propagation law.

For a separate binary message at the eighth appointment,
choose the better axis and the midpoint between its two
closest forecast endpoints. If the guaranteed difference
is $g$, Hoeffding gives decision error at most
$\exp(-N g^2/8)$ for $N$ independent, equally prepared
copies. The table allows 37 copies per direction for error
0.005 each conditional on calibration. Testing the whole
waveform instead requires 317199 repetitions per sign
for absolute error 0.008 at joint risk 0.005 across 64
means. The calibration has separate joint risk 0.005.

### Error control and falsification

* For maximum interval radii $r_f,r_\beta$, a share has
  norm error at most $e=1.5 r_f+0.6r_\beta$. Use $b$ from
  the same sum of maximum absolute values. For quadratic
  coefficient $q$ of radius $r_q$, the generator error per
  home is bounded by $e+r_q b^2+2q_{\rm high}be$. This uses
  the absolute row sum bound two on $K$. Sum over active
  homes and multiply by the delay to bound amplitude error.
* The [evolution](evolution.py) removes a common phase
  and takes steps of norm at most three. For Hermitian
  generators the integral Taylor remainder through degree
  28 costs at most $3^{29}/29!$ per step. With at most
  500 steps per bin, the accumulated truncation stays
  below $10^{-12}$ through eight bins. Check the Gram
  matrix and allow $10^{-6}$ for numerical amplitude
  error. A [second propagator](test_signal.py) checks
  the signs. The numerical estimates use floating point.
* The [comparison](experiment.py) includes the finite
  monitor bound for each delay. The held computation
  uses the actual law coefficients at each receiver's
  tick. Its intervals include two sampling radii to cover
  all compatible reports. No sampled runs are claimed.
* Turn off the magnetic term on the same registers. The
  middle label stays fixed. The end factors commute and
  have no cross term, so the pulse cannot change the remote
  score. Alternatively retain the shift and separate the
  faces while keeping their lengths and one contact
  between successive faces. The [commutation argument](../RELEASE.md)
  excludes a relay. Both controls lose the signal.
* [Unison Arc](../../../../../../unison/round_screen/README.md)
  compares pulse times during a recorded settlement. Here
  the comparison uses fresh monitored releases. The first
  threshold crossing depends on preparation and resolution.
  A causal front, a free clock and a distance in the
  reconstructed volume remain separate tests.
