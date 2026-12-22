# Can observer 0 tell which route contains the stored work?

Two further comparisons use these same reports. The
[first incoming chain](ONSET.md) predicts the distribution of earliest
round trips. [Successive pentagon readings](PAYMENT.md) test whether
the payment current can source the measured field.

**Two clocks can disagree about a real source even when a blank
reproduces the entire timing distribution.** On the 20-home Duet
candidate, 0 can locate the written contact by its signed receipt.
With the energy analyser at cancellation, moving that writing at fixed
prices leaves every subsequent neutral timing distribution unchanged.
With the ordinary phase analyser a local clock responds. A blank with
the same two hand preparations reproduces the effect. The final law is
open.

[Duet rule](../../SPEC.md) · [Release](release.py) ·
[Delivered comparisons](returns.gz) · [Clock reader](reader.py) ·
[Calculations](analysis.py) · [Results](timing.json) ·
[Native control](native.py)

## 1 · What is fixed at publication?

Give 0 two loads, one neighbour $W$ no load and all others a single.
Choose $W$ from 1 and 6. Start with blank contacts and upper hands
$e_4$. Each price starts at six half units. Choose $C$ independently
from 1 and 6. Add twelve halves at $C$, moving this opening addition
to 0 when $C=W$ because the strict comparison exchanges the prices.

Book the strict 0–$W$ repair with the energy basis at both ends.
Then book one payment from $W$ to 0. Keep all retries. The last
payment starts 0's measurement. Every subsequent proposal is free.
Each launch now has singles, two extra halves at 0 and twelve at
$C$. The signed receipt has value $-1$ on 0–$W$ and zero elsewhere.
Its two faces have absolute contrast one. Neither can release work.

**Exact restriction on the signal.** All load comparisons remain
quiet, so the link phase on a moving hand never acts. A face stays
stable. A reserve question can change prices. On the upper plane
every readiness probability at price $q$ in half units is

$$
r(q)=\exp[(3+\sqrt5-q)/32].
$$

Quiet turns preserve that plane. Given prices, the conditional law
of all the next answers, payments and new prices is independent of
the writing. Induction gives equality on arbitrary histories after
the payment at fixed $C$. This includes any causal stopping rule
using those neutral records. It excludes the signed readings,
preparation history and controllers using either. The argument
does not apply across a new transfer of load or a paying face.

## 2a · What the two routes measure

0 looks for a report that reaches 13 through 1–2–9–18 and another
through 6–16–11–12. Each follows the reverse route back. Use the
first later load comparison with two ready answers on each leg.
The preceding receiver must be the next sender. Compare versions
only at that shared home. Include the return tick on 0's own clock.
These are chains of shared approvals. No physical light pulse or
carrier label is added to the law.

The outward and return comparisons on the first edge give the two
endpoints a common pair of events. Between these events, excluding
departure, the initially richer partner answered ready 24,560 times
in 35,763 questions. The other partner answered ready 29,722 times
in 30,645 questions. Across 512 independent launches the richer
route took $12.89\pm1.42$ extra ticks on average, with the standard
error calculated on paired differences. The other route returned
first 338 times. For a fair independent race the one-sided binomial
tail is $1.86\,10^{-13}$. No charge reversal or timing inference
enters that comparison.

| Written neighbour | Extra reserve | Raw first through 1 / 128 | Calibrated first through 1 / 128 | Raw mean ticks through 1 and 6 |
|---|---|---:|---:|---:|
| 1 | 1 | 47 | 73 | 74.84 and 63.41 |
| 1 | 6 | 85 | 67 | 62.60 and 71.57 |
| 6 | 1 | 38 | 65 | 78.80 and 60.71 |
| 6 | 6 | 82 | 71 | 63.12 and 76.22 |

### A calibration with a known answer

On every question retain a ready mark with independent probability
$.6/r(q)$. The minimum possible readiness exceeds .6. Keep an
approval for this second reader when both marks survive. Apply the
same retention to 0's ticks. This changes neither the proposals nor
the original reader. Both sets of observations end when the second
calibrated return arrives. Retaining a subset can only delay a path.

Conditional on any past, each participating home supplies a retained
mark with probability .6 independently. At each leg let
$b=.6^2(13/600)$ be the chance of progress per proposal and
$c=.6(11/80)$ the chance of a mark at 0. With $e=1$ for a leg
touching 0 and zero otherwise, a step's mark count has generating
function

$$
F_e(s)=\frac{b s^e}{b+(c-eb)(1-s)}.
$$

Sum the alternatives of a mark without progress, progress with its
required endpoint mark and a question with neither. The product
$F_1^2 F_0^8$ gives the complete count law with mean $10c/b=105.77$.
The two disjoint edge lists have equal next progress chances until
the race ends. Either first bearing has probability one half.

The largest absolute empirical CDF error is .1204. The largest bearing
error is .0704. Apply the [two-sided empirical CDF bound](https://doi.org/10.1214/aop/1176990746)
to the eight count distributions and four binary distributions. The
simultaneous 99% threshold is $\sqrt{\log(2400)/256}=.1744$.
This checks the supplied calibration. It could hide a timing effect
carried by the readiness itself.

### A bound on the unmodified returns

Relative to 0's face answers, by what constant factor $\theta$ could
the next requested load approval rate change after accounting for
the measured prices? Allow distinct factors for routes with and
without the writing. At each proposal before a route returns, let
$A$ mean a ready face answer at 0 and $B$ a mutual load approval
on the currently requested edge $i,j$. These are exclusive. Use
pre-comparison prices. Under this rate hypothesis

$$
X=B/(r_i r_j)-\theta(26/75)A/r_0
$$

has conditional mean zero. The load offer chance is $13/600$ and
the face chance at 0 is $1/16$. Their ratio is $26/75$. A common
change to both rates cancels. Only the successful legs need their
two prices. The face answers and their prices come from 0's own
tape through its return. No ordering between disjoint events is
needed to multiply the factors.

For $0\le\theta\le2$, both $1\pm.04X$ are nonnegative. For each
route class and each sign their product has expectation at most
one at the stop, by truncation and Fatou's lemma. Multiply across
independent launches. Reject a value when any product reaches 400
at the end. Markov's inequality and a union bound give simultaneous
99% coverage. This secondary test was set during generation before
reading the timing outcomes.

| Route | Approvals | Ready face answers | Ratio estimate | Interval |
|---|---:|---:|---:|---:|
| Written | 5,120 | 16,152 | .9832 | .9291 to 1.0403 |
| Other | 5,120 | 16,287 | .9743 | .9208 to 1.0308 |

The unit factor survives. The bounds concern one factor throughout
each route class. A localized change on one leg can be much larger.

## 2a · Why the ordinary phase instrument changes the answer

Use [3,072 further launches](native.gz), 512 for each choice of
$W$ and preparation. Remove the twelve extra halves. Start 0 on
$e_3$ and the remaining hands on $e_4$. Use the ordinary phase
detector at strict repair. After the same booked payment, compare
the first free answer of 1 and 6. The unused neighbour uses its
first ever question. Each sees price six on its own first question.

| Preparation | Ready at $W$ / 1,024 | Ready at the other home / 1,024 |
|---|---:|---:|
| Strict with phase detector | 936 | 1,001 |
| Blank with matched hands | 940 | 1,001 |
| Plain upper blank | 1,000 | 1,000 |

Let $s_h$ be the probability in component 3 of the upper hand
arriving at endpoint $h$ just before the phase detector. The two
strict outputs factor because the joint sign is scalar in this
sector. The work detector is scalar there too. The native phase
readout leaves $e_4$ with probability $1-s_h$ and a superposition
of $e_0,e_3$ with probability $s_h$. Summing the two latter tags
puts probability $s_h/2$ on the ground ray. The checker sums all
branches of the [independent instrument](../../quantum/instrument.py).

Start the matched blank on singles and give 0 and $W$ price seven
before their booked payment. Independently at both ends use $e_0$
with probability $s_h/2$ and $e_4$ otherwise. No writing is present.
To see why this works for the entire neutral future, every subsequent
filter and quiet turn preserves the lower and upper blocks. On the
upper block the effect of any fixed string of answers is scalar.
Off-block phases cannot change its probability. Thus replacing the
upper component by $e_4$ makes no difference. At the booked payment
the filters are diagonal. Summing all retries preserves the initial
populations since every component eventually pays. No selection on
the booked outcomes is allowed.

The first ready probability at $W$ is consequently
$r(6)[1-s_W(1-\exp(-\gamma/16))/2]$, with
$\gamma=(3+\sqrt5)/2$. It is .90766 and .90629 at the two ports.
The plain blank gives .97641. The two paired discordance tails
for a lower response at $W$ are below $4\,10^{-10}$. The plain
blank has 23 disagreements each way. All twelve marginal counts
pass both binomial tails at $.01/24$. The full timing equality
follows from the instrument argument. Only the first answers were
sampled in this second experiment.

## 2b · What remains open

A visible writing, a slower local clock and a delayed return can
coexist without extra gravitational delay. The neutral records
leave a surface relay and a local hand preparation viable. They
do not establish a common proper time, a physical range or a
mass. The [late phase question](../calorimeter/LATE.md) reads
information at the strict contact itself, outside this exclusion.

## Replay

The [manifest](manifest.json) has SHA-256
`3e65196da99e78be606ca63aeea9f85ec434c92df250b8bdad55007f1d8a7a6c`.
There are 1,350 booked and 751,383 free comparisons. Seeds are
`[2026122117,W,C,n]` with $0\le n<128$, appending the home number
plus one for the independent retention stream. The short trials
use `[2026122118,W,arm,n]` in table order starting at zero.
[The decoder](archive.py) verifies the signed and price reports
and reconstructs each original packet hash before scoring. The
address book comes from the independently published pulse. Both
experiments use five neighbour exchanges to deliver every tape.

~~~sh
python -B -m model.candidate_laws.duet.openwave.echo.release temp/duet-returns
python -B -m model.candidate_laws.duet.openwave.echo.archive temp/duet-returns
python -B -m model.candidate_laws.duet.openwave.echo.analysis
python -B -m model.candidate_laws.duet.openwave.echo.native --generate
~~~
