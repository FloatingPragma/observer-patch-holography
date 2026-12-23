# Can repair change the delay that a neighbour hears?

[Plan and revisions](PLAN.md) · [Rule](kernel.py) · [Readers](read.py) · [Scorecard](SCORECARD.md)

**Yes, but the measured delay depends on the signal.** At home 0 on the 20-home screen, one reversal produces a late response of $1/4$ in each direction per unit incident change. A second reversal raises it to $8/25$. Differences between lanes still return immediately. The same records that establish local memory rule out reading this response as one common delay.

Hinge Return is an experimental change to [Hinge](../hinge/README.md). Hinge remains the leading candidate. Unison Spindle and Loom remain the reference and control. The final law is open. This test covers settlement and free packets. It makes no claim about issued questions, particles or gravity.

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

## Reproduce

Run from the repository root with assertions enabled. [Tests](test_return.py) compare all three receipts with fresh releases and exercise wrong orientation, swapped and missing appointments, a tied reader and conservation failures.

~~~sh
python -B -m model.candidate_laws.hinge_return.replay
python -B -m model.candidate_laws.hinge_return.forecast
python -B -m model.candidate_laws.hinge_return.response
python -B -m pytest -q model/candidate_laws/hinge_return
~~~

Each digest covers eight full deliveries in arrival, home and lane order as a compact JSON array of reduced rational strings encoded in UTF-8. The local protocol uses exact fractions. A second calculation settles the opening by the Hinge array implementation and checks the deliveries using integer numerators with denominator $30^t$. Both use the same screen and tree constructor. The checks are exact on the specified finite records. Uncertainty about their physical interpretation and other preparations remains.
