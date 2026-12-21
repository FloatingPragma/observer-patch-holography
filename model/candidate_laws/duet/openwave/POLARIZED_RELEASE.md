# What reaches listener 9 after a late choice

**A change of polarization changes how often 9 receives work.**
After the terminal tag is recorded, ordinary price-dependent payments
explain the entire effect. The [earlier quantum memory test](DELAYED_CHOICE.md)
ends at that tag.

[Protocol](polarized_release.py) · [All continuations](polarized_release.json.gz)
· [Rates and uncertainties](polarized_release.json).
Run `python -B -m model.candidate_laws.duet.openwave.polarized_release --replay`
at the repository root to reproduce the native draws.

## 2a · Payment and next tick

Replay the two recorded events of **every** primary trial, including
failed departures. Use fresh draws for each continuation. After 1's
first question prescribe reserve offers $1\to2$, $2\to9$, $9\to18$
on the participants' next questions. In a paired control reverse
the first offer only. Seed 20261221568 supplies independent streams
for the continuations. Both share the same 8,192 prefixes.

At its first question 9 records whether its reserve rose by a half.
At its second it records whether it was ready. Neither observation
requires the intermediate answer at 2 or the phase tag at 1. Each
archived offer gives the outcome, before and after reserves in half
units, then the two readiness answers in increasing home order.
Only later do the observers compare records against the input
bit and alignment. The addresses are deliberate settings.

| Trials | Bit zero paid | Bit one paid | Difference | Predicted | One-sided exact tail |
|---|---:|---:|---:|---:|---:|
| Aligned, all | 1,384/2,001 | 1,476/2,000 | .04635 | .05502 | .000658 |
| Aligned, cancellation | 1,384/1,720 | 1,476/1,726 | .05051 | .06444 | .000047 |
| Crossed, all | 1,445/2,050 | 1,523/2,141 | .00647 | .02751 | .335 |
| Crossed, cancellation | 1,445/1,755 | 1,523/1,818 | .01437 | .03222 | .136 |

None of the 1,173 trials without cancellation paid 9. The reversed
offer gave zero receipts on all 8,192 trials. The next ready count
was 2,302/2,364 without a receipt and 5,521/5,828 with one.
The difference .02645 compares with .03004 predicted. The exact
tail is $2.87\times10^{-8}$ or less.

These exploratory tails condition on both margins under equal
Bernoulli rates across independent trials. The chance of at least
the observed number of hits in the predicted higher group is a
hypergeometric tail. Even multiplying each by five for the five
comparisons leaves both aligned results and the tick comparison
below .005. The crossed effect remains unresolved. The separate
distribution-free 99% Hoeffding radii for the four gaps in table
order are .05147, .05546, .05030 and .05447 rounded up. These
more conservative intervals all include zero. The subsets overlap.

## 1 · How the tag affects the next two payments

The opening is the [two-contact comparison](DELAYED_CHOICE.md).
A successful move uses the two spare halves to write an edge.
Cancellation then removes two units of load cost, writes one unit
on 0–1 and leaves a half at each end. Without cancellation, neither
1 nor 2 can pay. A reversed offer also has an empty donor at 2.

Let $\gamma=(3+\sqrt5)/2$, $s=e^{(\gamma-3.5)/16}$,
$d=e^{(\gamma-3)/16}$ and $v=e^{-3.5/16}$. Conditional on
cancellation, the probability $h$ of tag 4 is the bit $x$ on
aligned trials and $1/4+x/2$ on crossed trials. Tag 4 leaves 1
on $e_4$, ready with probability $s$. Either other possible tag
leaves an equal mixture of scores zero and $\gamma$ for this
readout, ready with probability $(v+s)/2$. The payment to 2
also requires 2 ready at price 3. After receiving, 2 has price
3.5 and stays in the upper block. Its next payment succeeds with
probability $sd$. Consequently

$$
P(9\text{ receives}\mid\text{cancellation},a,b,x)
=d^2s\left[s-(1-h)(s-v)/2\right].
$$

Multiply by $s^2d^2$ to include failed launches and missed
cancellations. At its next question 9 is ready with probability
$d$ without the payment and $s$ with it.

## 2b · What the chain establishes

A recorded local tag, a classical random admission and two payments
suffice for the later records. The chain links polarization, cancellation
and a changed tick rate on the same histories. A [free first-receipt
test](FIRST_LIGHT.md) uses a different preparation. Neither comparison
identifies a free radiative mode, its mass, an electric species, photon
multiplicity, a metric delay or a common velocity. Those parts of
OW-08, 09, 27 and 29 remain open.
