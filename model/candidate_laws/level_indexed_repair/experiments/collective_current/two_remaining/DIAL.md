# Can the receipt dial run by itself?

**On two new bounded Level 202 openings, a freely running unitary
clock would need at least 773 and 765 distinct phases to reproduce
observer 0's three-position dial.** This is a lower bound under
repeatable contact delays, even allowing the delays to depend on
who paid at both ends. The issue is the long run of returns that
leave the dial unchanged, followed by a change.

Level-indexed repair v0.1 advances the dial on receipts. A driven
counter can do that with three positions. This test concerns an
alternative explanation in which the dial evolves autonomously in
the time measured by returns. Identifying either reading with proper
time and finding the final law remain open.

[Plan](PHASE_PLAN.md) · [Calculation](dial.py) ·
[New books](dial.json.gz) · [Independent check](three.py) ·
[Replay](dial_replay.py)

## 2a · What three observers can verify

Read the [supplied dial](../../../DETAILS.md#07--clocks-and-accessible-histories)
at intake completion. Its sector is the accumulated receipt count
modulo three. On seed 7482, observer 0 receives three payments in
each of its first 261 intakes. It then receives two and then three.
The last three readings are 783, 785 and 788 credits, in sectors
zero, two and two. The middle intake lacks the payment from 5.
On seed 7483 the same change starts twenty intakes earlier.

Read the issues and receipts on each directed contact by ordinal.
On both openings, from intake 27 through the first short intake k
at 0, the following exchanges hold.

* Intake j at 3 supplies intake j at 8. The return supplies intake
  j + 1 at 3.
* At 3 and 8 all the intakes needed for these exchanges have the
  same three bytes, `fb fc fd`. Each includes all five source labels
  on every receipt. Require a positive repeatable delay in each
  direction on these exchanges. The sum is one return U.
* Intake j at 3 also supplies intake j at 0, through j = k + 1.
  Require the delay on this contact to repeat when both intakes
  have those same three bytes. Leave the delay into k unrestricted.

It follows that, for every j from 27 through k − 1, the interval
at 0 from j to k + 1 is exactly (k + 1 − j)U. All these intervals
begin in sector zero and end in sector two. The comparison skips
the uncalibrated intake k. The calculation also works with 10 in
place of 8. The two checks share 0 and 3.

| Opening | First short intake k | Unequal readings separated by | Minimum phases |
| --- | ---: | --- | ---: |
| 7482 | 262 | Every 2 through 236 returns | 236 |
| 7483 | 242 | Every 2 through 216 returns | 216 |

This argument needs only the indicated repetitions. In particular
0 can count these comparison cycles by counting receipts from 3.
The two relays check that the return count continues when 5 misses
a payment. The records alone do not measure the steadiness of U.

## 2b · Using the full panel

Use the [same observer panel](../flight_clocks/contact_clocks/POINTER.md)
as the earlier dial comparison. Work separately within each opening.
No delay or clock unit transfers between levels or seeds. Give every
directed contact a distinct positive delay for each pair of endpoint
payer lists. Apply the [delay equations](TICKETS.md#why-the-delay-calculation-works)
with the first neighbour in 0's side list paying 0 and receiving
the return. Only use pairs of intakes at 0 with equal endpoint
types and an established equality of residuals in one component.

For each positive integer j, keep a witness if two such intakes
separated by j returns have different sectors. Use the longest
consecutive run of witnessed integers. Repeat fixing delays by
intake width instead of payer list, then allowing just one delay
per directed contact. The last two controls impose stronger
assumptions on delays and compare endpoints under the corresponding
coarser types.

| Preparation | Seed | Witnessed run with payer lists | Minimum phases | By widths | By contact |
| --- | ---: | --- | ---: | ---: | ---: |
| Whole Level 0 | 7481 | None | 1 | 1 | 66 |
| Whole Level 1 | 7481 | 2 to 126 | 126 | 127 | 276 |
| Whole Level 2 | 7481 | 2 to 860 | 860 | 910 | 1,284 |
| Bounded Level 202 | 7481 | 2 to 537 | 537 | 546 | 952 |
| Bounded Level 202 | 7482 | 2 to 773 | 773 | 774 | 890 |
| Bounded Level 202 | 7483 | 2 to 765 | 765 | 805 | 896 |

A bound of one is uninformative. Seed 7481 was exploratory.
Both further runs passed the prediction of at least 100 consecutive
witnesses. On 7482 the witness at 773 uses the first and 697th
intakes, credits 3 and 1,753. On 7483 the witness at 765 uses the
first and 720th, credits 3 and 1,745. This is a finite test on
the [bounded preparation](../../../opening.py) with an absorbing
edge. It provides no scaling law to a whole Level 202 sphere.

## Why the number of phases has a lower bound

Suppose one clock follows a unitary one-parameter group with a
fixed initial density matrix $\rho$. A fixed measurement reads the
sector. Require the same undisturbed orbit throughout the opening,
with certainty at each listed reading. Allow any hidden dimension.
Let V advance that clock by one measured return U.

Two different certain outcomes of the same measurement have
orthogonal supports. Indeed, the effect for the first outcome is
identity on the first support and zero on the second. Undoing
the common starting evolution therefore gives, at every witnessed
lag j,

$$
 0=\operatorname{tr}(\rho V^j)=\sum_{a=1}^D p_a z_a^j .
$$

Here the $z_a$ are the distinct eigenvalues of V occupied by the
clock and $p_a$ their positive weights summing to one. If D were
no larger than the length of the witnessed run, take D consecutive
equations beginning at lag r. The coefficient matrix is a Vandermonde
matrix times the invertible diagonal with entries $z_a^r$.
Distinct nonzero phases make it invertible. This would force every
weight to vanish. Thus m consecutive witnessed lags require at
least m + 1 phases. The lags may come from different pairs of
readings on the same orbit.

This includes a finite modular clock whose step acts by conjugation
with a power of its reference density on its support. Repeating
eigenvalues with extra degeneracy cannot supply the missing phases.
The result does not exclude a larger clock, changes of rate, a
payment-driven apparatus, or a readout that changes the subsequent
motion. Nor does it require a clock model to reproduce a journal
sector that an observer already knows is traffic dependent.

### Readout errors

Keep the exact time differences. Suppose instead each specified
sector has probability at least $1-\epsilon$, with
$0\le\epsilon\le 1/2$. For a witnessed pair, group outcomes by
whether they equal the first sector. Its probabilities p and q
satisfy $p\ge1-\epsilon$ and $q\le\epsilon$. Insert the corresponding
two effects, which sum to identity, between the two evolved copies
of $\sqrt{\rho}$. Cauchy–Schwarz bounds the absolute trace overlap by
$\sqrt{pq}+\sqrt{(1-p)(1-q)}\le2\sqrt{\epsilon(1-\epsilon)}$.

When the lags include 2 through N, use the Gram matrix of
$V^{2k}\sqrt{\rho}$ for $0\le k<m=\lfloor N/2\rfloor+1$ with
the Hilbert–Schmidt inner product. Its rank is at most D because
these matrices lie in the span of the D spectral projections each
multiplied by $\sqrt{\rho}$. Its trace is m. The squared trace
divided by the sum of squared entries bounds its rank from below.
Thus

$$
 D\ge \frac{m}{1+4(m-1)\epsilon(1-\epsilon)} .
$$

Even one percent error per specified reading requires at least
24 phases on each new full panel. This is a sensitivity test.
An error in a date, an error rate averaged over readings, or
a single sampled outcome per time needs a different analysis.

## Reproduce the comparison

All openings use stock four, placement one and ordinary priority.
The two new settlements have 13,267,746 and 13,271,784 journal
entries. The native replay checks the original and reversed
traversals and compares the arrays with the scalar executor.
The first two commands use only the Python 3.11 standard library.
The last also needs NumPy and a C compiler.

```sh
python -IBS dial.py
python -IBS three.py
python -IB dial_replay.py
```
