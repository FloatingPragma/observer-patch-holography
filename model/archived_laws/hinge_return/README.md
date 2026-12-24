# Can repair change the delay that a neighbour hears?

**Archived on 24 December 2026.** No excitation that moves after release was shown on this law. See [the archive](../README.md#hinge).

[Plan and revisions](PLAN.md) · [Rule](kernel.py) · [Readers](read.py) · [Scorecard](SCORECARD.md)

**Yes, but the measured delay depends on the signal.** At home 0 on the 20-home screen, one reversal produces a late response of $1/4$ in each direction per unit incident change. A second reversal raises it to $8/25$. Differences between lanes still return immediately. The same records that establish local memory rule out reading this response as one common delay.

Hinge Return is an experimental change to [Hinge](../hinge/README.md). Hinge remains a leading candidate. Unison Spindle and Loom remain the reference and control. The final law is open. This test covers settlement and free packets. It makes no claim about issued questions, particles or gravity.

[Opposing probes](BEAM.md) on Level 3 separate a change of source from a hidden change off the direct route. A single comparison between receivers resolves the cases where either one alone cannot predict the other. The same two-dimensional screen predicts all the readings.

[Two instruments on one sphere](RATES.md) also disagree on a rate conversion. One reversal per home changes the long-wave rate by a factor of $6/7$ and the principal oscillation rate by about 0.770. [The extra oscillation](BANDS.md) splits linearly with spatial frequency. A separate smooth minimum has a different curvature from the one predicted using the signal speed.

## 1 · What changes at the home?

Keep the [corner commitments, release guards and reliable ordered lanes](../hinge/LOCAL_PROTOCOL.md). Supply the tree, opening, positive target votes and a fair order of service. Each incident reversal leaves one extra word at its home. Write $r$ for their number and $q=3+r$. A tree contains at most two sides of a triangle. Initially three entries equal $q$ and the $r$ extras equal zero. At each send, reflect all $q$ entries about their mean. Send the first three results across the original signed links. Keep the others for the next local operation. After launch each send consumes one new word from each neighbour.

The extra words and launch are choices. For real linear maps that preserve squared norm, commute with every permutation of the entries and fix the equal vector, there is just one alternative to doing nothing. The matrix has constant diagonal and constant off-diagonal entries. On the zero-sum subspace it acts by a real scalar of magnitude one. Choosing minus one gives exactly the reflection. The three external roles and the retained roles differ in routing after this step. With no reversals the result agrees with Hinge after dividing the latter's arrival $t$ by $3^t$, starting at one.

A corner reads the same signs as before. No packet value enters a guard. Thus Hinge's settlement and lane bounds still apply. Induct on the send number at each home. The launch uses frozen signs and count. The next step uses the previous local return and the next word on each ordered lane. Both are fixed by the preceding sends, independent of their interleaving. This proves agreement of the lane journals under fair service at fixed booking. Interleavings across lanes can differ.

## 2a · What the listeners recover

The first word to each neighbour has magnitude $6-q$ and reveals that direction's sign. Each retained word starts its return at 6. The launch balance is $3(6-q)^2+36r=3q^2$. Thereafter let $x_i$ be the incoming triple, $S$ its sum, $y_i$ the next reply after removing the measured sign, and $b$ the common retained input when present. Put $p=2/q$. Then

$$
u=x_i+y_i=p(S+rb),\qquad b'=u-b,\qquad
u_{t+1}=p(S_{t+1}+S_t)+(1-3p)u_t .
$$

The last identity eliminates the hidden word. Each listener and the home can compare one pair to read the same $u$. The [balance check](read.py) accumulates arriving squares minus returned squares from launch and compares the remainder after each send with $r(b')^2$. This identifies a conserved norm on this preparation. It supplies no calibration as heat, work or stress.

**A pulse with a known control.** The controller first runs seed 14130140 on Level 0 and uses the first delivered signs to prepare a settled blank. It reverses neither, either or both tree sides at home 0 toward homes 1 and 2. At each setting repeat the release with all three opening links of home 5 reversed. Each corner sees zero or two sign changes, so both releases make the same repairs. The signs differ only by a change of frame at 5. Align its received words by negating them in the second release. This also conjugates the local memory, initially zero. By linearity the difference isolates the input from 5. This comparison uses two preparations and a supplied correspondence.

For one incident unit at 0, homes 1 and 2 hear $p$ and home 5 hears $p-1$. The next response per lane is $2p-3p^2=4r/q^2$, equal to one minus the sum of the three prompt squares. In the extra control, reverse the emitter's side zero as well. Its measured second input is then $3/2$ of its first. Subtract that fraction of each prompt before reading the echo. The uncorrected second words differ in all three lanes. The [controlled results](receipts.json) give zero, $1/4$, $1/4$ and $8/25$ in both series. Normalized Hinge gives zero in all four ordinary controls.

**Correction.** The first attempt to read Hinge's control applied the variant's launch calibration to Hinge and stopped at an invalid magnitude. The comparison now uses just the first signs of the links. The preparations are unchanged. Only the variant uses $6-q$ to infer a count.

**A stronger control.** On Levels 1 and 2 the controller changes the opening around home 1, two links from home 0 via 3. There is one such two-link route and no three-link route. At 0, the local setup, first input and first output agree. The second input changes. The third input agrees again. For two reversals on Level 1 it reads $(49/12,3,7/12)$ in both releases. Yet the first listener's fourth receipt changes from $37/100$ to $-91/100$. No deterministic function of the fixed local setup, triplet number and current input alone can give both replies. The [paired records](forecast.json) retain the two single reversals, the empty relay and Hinge controls. An earlier input or another source of information could distinguish the releases.

## 2a · Predictions with two different information sets

* [Local prediction](replay.py) uses seed 14130141, root 7 and reversed priority. On Levels 0 through 2 the 420 homes use the first outgoing magnitude, first input and first reply. Supplying each next incoming triple gives all 7,560 subsequent words through receipt eight. The rule $y_i=pS-x_i$ without storage misses 3,345. The same preparations reproduced every word under shuffled service.
* [Whole screen prediction](forecast.py) uses seeds 14130152 and 14130153 with root 0 and default priority on the same levels. Fit each home's $q$ from $q(u_{t+1}-u_t)=2(S_t+S_{t+1}-3u_t)$ over the allowed counts. Use the first outgoing signs for orientation. The reader never looks up that home's first outgoing magnitude to choose its coefficient. Those words are still other homes' inputs. Among 840 home records, 19 have ties after three arrivals and none after four. The [forecast](forecast.json) from that prefix matches all 10,080 words at arrivals five to eight with no further inputs. A wrong first sign and a changed third receipt each break consistency. The counts measure exact comparisons on six bookings, with dependencies among the words.

## 2b · Does the relay give one time shift?

The [second reader](response.py) uses the difference of two incoming means and the difference of the following outgoing means from homes 1, 5 and 2. It divides the series by causal convolution, starting with their first nonzero change. It receives neither $q$ nor the emitter's tail. On [24 pairs](response.json) from seeds 14130140, 14130154 and 14130155, the first coefficient $a$ predicts all six remaining coefficients as $(1-a^2)(-a)^{n-1}$ for lags $n=1,\ldots,6$. After removing the mean, each of the three residual lanes returns minus its input with zero tail. Only two residuals are independent.

The extension beyond these observations follows from the recurrence. For unit delay $z=e^{-i\omega}$ the common component has transfer

$$
H(z)=\frac{a+z}{1+az},\qquad a=3p-1,\qquad
-\frac{d}{d\omega}\arg H=\frac{1-a^2}{1+2a\cos\omega+a^2}.
$$

With $r=0$ cancel the common factor first to get the identity. Otherwise the delay near zero frequency is $r/3$ and near alternating input it is $3/r$, in local packet intervals. Independently, for a unit common input at sign frequency $\sigma=\pm1$ the returning word satisfies $\sigma b=1+a-ab$. Stored squared norm divided by incoming squared norm is $rb^2/3$, giving the same two answers. These are calculations on the transfer. No two physical oscillators were measured.

**A constraint on alternatives.** If the three external directions can be permuted and every internal coordinate stays fixed under those permutations, a linear equivariant update cannot store any zero-sum input. Each row from external to internal entries must have three identical coefficients. Adding more such scalar registers cannot give all directions the same nonzero delay. More generally, an exact positive integer delay followed by an invertible linear response on arbitrary triples requires at least three independent real memory coordinates. After a single pulse the internal state must distinguish all three amplitudes when every later input vanishes. Hinge Return uses just one active common coordinate when coupled. The bound concerns this class of linear devices and arbitrary inputs. It does not assert that every triple occurs on a sphere.

Even a perfectly uniform relay delay would leave the [fixed link count bound](../hinge/packet_clock/README.md#2b--can-the-recovered-packet-counts-run-at-different-rates) intact. Independent elapsed time between shared events remains open. A different rate would have to be established with another reading or a change to the comparison. No use of scheduler time is needed.

## 2a and 2b · Which reports belong together?

**The home can recover the reply even when one neighbour gives a false history.** This is classical error correction on reports after delivery. A damaged transmission during the repair could change later replies.

In the [six runs](align.json) with seeds 14130156 and 14130157, root 0 and ordinary priority, the home keeps four intact consecutive incoming triples without their numbers. Each neighbour supplies six ordered receipts on its named link. At least two books contain the corresponding four replies with a fixed sign, in order. The [reader](align.py) knows the response equation. It tries both signs and all fifteen increasing placements in each book, even ones that skip words. For each placement it computes $u_t=x_{t,i}+s_i y_{j(t)}$ with $y$ now the reported signed receipt. It retains all counts and four-word sequences satisfying the recurrence. It uses no launch magnitude or clock origin to choose a count.

Read a result when exactly one pair of count and sequence occurs in at least two books. Each intact book contains the correct result. If each on its own rules out every other result, the three books carry a repetition code on this reading. After any one replacement, an alternative needs support from at least one of the intact books. That is impossible. The premise was checked separately on **all 840 home records**. The scorer uses triples two through five, replies three through six and the actual launch magnitude to check the answer. Given triples six and seven, all 5,040 oriented replies match. One synthetic book using another coefficient fails to change any answer in 2,520 trials. Two colluding books force a unique wrong answer at every home. The synthetic books test the reader locally. They need not occur in a full run. There is no guarantee for a faulty home, and no quantum error correction is inferred.

**How precise must the words be?** Bound the absolute error of each local word and each intact report by $\epsilon$. For every count, sign and placement, take the largest of the three adjacent residuals in absolute value, divided by the sum of absolute coefficients of one residual.

$
F=(6-q)u_t+qu_{t+1}-2(S_t+S_{t+1}),\qquad L=12+q+|4-q|.
$

In $F$ the two selected home words have coefficients $4-q$ and $q-2$. Four other home words each carry $-2$, and the two reported words carry signed coefficients of magnitude $6-q$ and $q$. Hence each score changes by at most $\epsilon$, even with correlated errors. Keep scores at most $\epsilon$. An exact zero always survives. A positive score greater than $2\epsilon$ cannot survive.

The [integer check](resolution.py) tries all 90 options per report. The smallest positive score across the six bookings is $2/675$. Thus for $\epsilon<1/675$ the surviving options in each intact book still imply exactly one count. Take the count supported by two books. Even with one entire report arbitrary this gives the original count. For the common reply, use the median of the three estimates per position, choosing any surviving option at that count in each book and an arbitrary placeholder for an empty book. Each intact estimate is within $2\epsilon$ of the original, so the median is too. This bound leaves placement ties intact. It concerns these releases and this reader. The [rounded comparison](resolution.json) keeps nine fractional bits, with error at most $1/1024$. All 2,520 intact reports still give the right count. This is a sufficient precision, with no claim of optimality or calibration of a physical detector.

**The reading and the event match are different questions.** On the original books, 55 of 2,520 reports allow more than one placement of that very same answer. The receipt lists these as home.lane. Asking for the preceding local triple gives $u_{t-1}=(qu_t-2(S_t+S_{t-1}))/(q-6)$. Require a matching earlier reply in the book. This additional check after seeing the ties resolves 54. On Level 2 at seed 14130156, home 257 received $-2$ three times in a row from 259. Two placements still survive.

**A check via two other neighbours.** Ask 257 for the six corresponding incoming triples. Its two other neighbours each show seven receipts. Use only those two books to infer 257's common replies, again allowing every sign and increasing match. The link reverses sign in the other direction. Each placement now predicts the value which 259 receives in return. Its alternatives for the first comparison are $-10/3$, $-2/3$ and $-58/27$. Only the last agrees. This additional test assumes intact cooperating records.

The [return test](witness.py) uses the one-for-one exchange on ordered lanes. Receipt $t$ at the home elicits a reply. The listener's response to that reply reaches the home at $t+2$. This identifies which four values to compare without supplying their positions in the listener's book. The first two overlap the original input window. Select matches there, then check the remaining two. The [results](witness.json) separate 54 of 55 original ties on the return alone. The exception, home 208 lane 0, differs from the exception for the preceding triple. Intersecting both checks separates all 55.

On fresh seed 14130158, root 7 and reversed priority, vary the start of the listener's book over the first three receipts as specified in the [plan](PLAN.md). The initial reading leaves 12 ties in 1,260 directed links. The return test gives all 1,260 placements before comparing the last two values. Both words agree on every link and adding one to the last word fails everywhere. This is a retrospective check with target words withheld. Other books can include later events. In intact consecutive journals the protocol already constrains the positions to be consecutive. The extra evidence here is the prediction of the values without requiring that constraint in the search. Neither these matches nor the two-packet exchange establish a duration.

## Reproduce

Run from the repository root with assertions enabled. [Tests](test_return.py) compare all six receipts with fresh releases and exercise wrong orientation, swapped and missing appointments, a tied reader and conservation failures.

~~~sh
python -B -m model.candidate_laws.hinge_return.replay
python -B -m model.candidate_laws.hinge_return.forecast
python -B -m model.candidate_laws.hinge_return.response
python -B -m model.candidate_laws.hinge_return.align
python -B -m model.candidate_laws.hinge_return.witness
python -B -m model.candidate_laws.hinge_return.resolution
python -B -m pytest -q model/archived_laws/hinge_return
~~~

Each digest covers eight full deliveries (nine for seed 14130158) in arrival, home and lane order as a compact JSON array of reduced rational strings encoded in UTF-8. The local protocol uses exact fractions. A second calculation settles the opening by the Hinge array implementation and checks the deliveries using integer numerators with denominator $30^t$. Both use the same screen and tree constructor. The checks are exact on the specified finite records. Uncertainty about their physical interpretation and other preparations remains.
