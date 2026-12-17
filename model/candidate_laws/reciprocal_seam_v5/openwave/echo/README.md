# What the senders can learn from a return

**2a · Contact measurements.** Observer 0 and a second sender can each
tell which of two intermediate homes asked a question, by comparing how
soon their own return frequency changes. **2b · Shared comparison.** They
rank those homes in opposite orders. Counting visits to the sender's
contact yields reciprocal minimum delays on 15 homes. Three coordinates
are necessary and sufficient to represent those delays by sums of
absolute differences. Their physical length scale remains open.

## Which records are shared?

The Level 202 [manifest](../../cloud/receipts/level202-r13952/manifest.json)
has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [archive](../../cloud/receipts/level202-r13952/catalogue/central.json)
supplies enrolled contacts and their order. The [receiver panel](../../research/holography/receivers/central.json)
matches names to seven first-receipt counts. Add 1597150000 to the short
names below. C is observer 0. Its first home record is its own time zero.

| Isolated route | C | A | F | T | Successive release layers |
|---|---:|---:|---:|---:|---|
| 1 | 1118 | 1119 | 1117 | 1114 | CA, AF, FT |
| 2 | 1118 | 1113 | 1115 | 1114 | AF, then CA and FT together |

The three experiments below are **simulated follow-ups**. Each uses
fresh copies of one [isolated v5 tree](../../SPEC.md#release-and-detection)
with a fixed exterior. The experimenter supplies the stocks, initial
links and appointments. All primary offers record two singles and leave
the labels in place. Release starts a new count of matched continuing
writes, including waits. The senders need no synchronized origins.
An archived first receipt, an appointment priority and a release delay
answer different questions.

The sender places one marker among labels 1. On one copy the chosen
intermediate home or endpoint, called the mirror, asks whether the marker
is there at its first possible arrival. On another it stays silent.
The sender asks whether the marker is home at one selected stop per copy.
Every outcome counts. There is no conditioning on a hit. If the
uninterrupted return amplitude is $u$ and the part through a mirror hit
is $y$, the joint yes probability is $|y|^2$. With the mirror's answer
unread the home probability is $|y|^2+|u-y|^2$, compared with $|u|^2$
on the silent arm. A joint hit requires both records. A **reply** is
the first change detectable at home alone. Interference can erase that
change even when the joint hit is possible.

## 1. Two senders and a masked link

[Plan](PLAN.md) · [Experiment](compare.py) · [Readings](readings.json) · [Checks](test_compare.py)

Labels 4 and 5 give charge deficits $j=1,4$ in thirds relative to label 1.
Orient the links from C to T on both launches. Only AF starts with a
variable electric reading $E$. In each cell the first number is the
mirror's first arrival and the second the sender's first reply, in
continuing writes from release.

| Route | Sender | A | F |
|---|---|---|---|
| 1 | C | 1 → 4 | 2 → 7 |
| 1 | T | 5 → 9 | 3 → 6 |
| 2 | C | 2 → 4 | 3 → 6 |
| 2 | T | 3 → 6 | 2 → 4 |

All 144 comparisons across the two routes, senders, mirrors, deficits and
nine fields give this ordering. Outgoing probabilities exceed 0.24 and
the absolute first change exceeds 0.012. Asking one write early gives
no change. Removing the exchange term keeps the marker home.

The default projection puts A and F together on each route despite
different receipt counts. [Replies.lean](Replies.lean) proves that
strictly increasing clocks cannot reverse two fixed mirror delays at
one travel point. With a common unit let
$\Delta=(CF-CA)+(TA-TF)$ use the four reply times. Fixed additive
sender and mirror offsets cancel. If each time has error at most
$\epsilon$, at least one directed leg changes by at least
$\Delta/4-\epsilon$. Under reciprocal travel in a pseudometric the
triangle inequality gives that lower bound for **both** $d(A,F)$ and
$d(C,T)$, by grouping the differences either way. Counting every write
as one common unit would give 1.5 and 1 on the respective routes at
zero error. Port delays depending on both parties can evade this model.

[Ratio.lean](Ratio.lean) permits different constant write durations
$c,t$ at the two senders. If the **whole** route 1 times $4c,7c,9t,6t$
are twice distance plus nonnegative sender and mirror delays, then
$13d(C,A)\le20d(C,T)$. Equality occurs on the line at
$(A,C,T,F)=(-1,0,13/20,7/4)$ with $c=1/2,t=11/30$ and zero delays.
This bound uses the release origin and does not apply unchanged after
subtracting the first contact.

**Electrical prediction.** Divide the farther mirror's first arrival
probability by the nearer one's on separate copies. The shared first
hop cancels. The next hop has rate

$$
p(D)=g^2\frac{\sin^2\sqrt{g^2+D}}{g^2+D},\qquad
D_\pm=\left(\frac{j^2\pm2jE}{216}\right)^2,\qquad g=\pi/4 .
$$

The signs refer to C and T respectively. Half the change in the
generator's $E^2/108$ term gives the detuning. Invert the decreasing
first lobe on $0\le D\le1/4$. Use route 1 with $j=4$ and its zero-field
reference $D_0$. Then $E=(D_+-D_-)/(2D_0)$. C alone confuses $-6$ with
$2$ and $-4$ with zero. The second sender resolves the reflection.

After exploration at $0,\pm6$, all six masked settings $\pm2,\pm4,\pm5$
are recovered. Allowing absolute error $10^{-6}$ per input probability,
the compatible intervals about the computed rates have width below
0.045 and each contains one integer. For example $E=4$ gives
$[3.98427,4.01583]$ rounded outwards. Predicting
$p(D_0(1\pm2E)^2/256)$ on **route 2 with $j=1$** matches all twelve
held ratios within $10^{-13}$ numerically. The directions differ by
more than $5.9\times10^{-5}$ and reversing the field exchanges them.
The integer prior, charge table and turn calibration are supplied.
The inferred $E^2/18$ is one electric price. Total energy and rest mass
require further measurements.

## 2. A local visit clock

[Return plan](RETURN_PLAN.md) · [Experiment](pilot.py) · [Readings](pilot.json) · [Checks](test_survey.py)

A colour 2 pilot among labels 1 leaves every charge unchanged. From
either end of each of the six four-home arcs around C, A₁, F+, T, F−,
A₂, C, the home probability first returns to one at the twelfth period
when sampled at period ends. Every earlier positive period gives less
than 0.99. Each period includes one sender visit and either two or
three continuing writes. Extending the two C–T paths by A₀ (1106)
changes the period-12 probability to about 0.084. Twelve visits is a
calibration on the four-home family.

On fresh copies use label 5 and zero initial links. From the first
completed sender contact $s$, count visits to the first reply $r$ as
$(r-s)/L$, where $L$ is the number of writes per period. On a path
the outward and reverse waits between consecutive contacts add to one
period. The mirror's incoming link next fires one period later. This
puts the earliest joint return at one visit per link. All 52 mirror
tests, including the longer paths, show a sender reply at that same
stop with absolute change above 0.0607. In these units both original
routes give one visit to the nearer and two to the farther mirror.

## 3. Minimum delays and the integer chart

[Survey](survey.py) · [Readings](survey.json) · [Checks](test_survey.py)

With the same charge trial, use the opposite endpoint as mirror on
every ordered simple path in C's enrolled central component. All 678
paths have coincident first joint and first changed stops. The smallest
joint probability exceeds $5.69\times10^{-8}$ and the smallest absolute
home change exceeds 0.000216. These are computed probabilities. A
finite sample would need to resolve the relevant difference.

C to A₁ can take 1, 5 or 9 visits. Taking the minimum across separately
isolated routes gives 210 ordered readings, 105 reciprocal pairs and
264 shortest directed routes counting ties. This operation recovers
shortest contact lengths. It presumes no simultaneous cyclic release.

[Six.lean](Six.lean) proves that an exact real $\ell^1$ chart needs
at least three coordinates. The six unit steps close and every three
successive steps span distance three. Equality in the triangle
inequality forbids cancellation in any coordinate on such a triple.
Only opposite edges can share a coordinate. Three suffice for the
whole panel. Fix the six stations in cycle order at 000, 100, 110,
111, 011, 001. Searching integer points within each measured distance
of C and enforcing every pair leaves **16** charts. Home 1112 can be
$(0,1,2)$ or $(0,2,1)$.

**A separate inverse.** [STRIP.md](STRIP.md) and [its checks](test_strip.py)
connect the [seven first-receipt observers](../../research/holography/receivers/README.md)
to a different panel of seven travel sites, the cycle plus A₀.
One projection matches all 21 minimum distances there, placing A₀ at
$(0,-1/9,-8/9)$. For its coordinates $z$ restore the anchor and round
$(i,j,k)=18z$. The registered integer lift has a unique
$d=x_2-x_3\in[-5,2]$ congruent to $k-i$ modulo 8. Then

$$
x_1=(i+j+k)/18,\quad x_0=x_1+(9d+i-k)/8,\quad
x_2=x_0-i/9,\quad x_3=x_2-d .
$$

Maximum absolute differences from the original seven anchors return
their receipt counts. This uses the archived lift and its strip bound,
retaining names. Error below $1/36$ per restored coordinate suffices.
Another projection fits the same 21 lengths yet merges C and 1107,
whose C counts are 0 and 2. The travel data alone leave that ambiguity.
Neither inversion establishes a Euclidean ruler, universal clock rate
or spacetime curvature.

## Replay

From the repository root with the project Python dependencies installed,
run the receipt comparisons and the three Lean proofs. The Python
checks also propagate the four-home trials independently.

```sh
d=model/candidate_laws/reciprocal_seam_v5/openwave/echo
python -B -W error -m pytest -q -p no:cacheprovider --import-mode=importlib "$d"
cd Lean
for name in Replies Ratio Six; do
  lake env lean -DwarningAsError=true "../$d/$name.lean" || exit 1
done
```
