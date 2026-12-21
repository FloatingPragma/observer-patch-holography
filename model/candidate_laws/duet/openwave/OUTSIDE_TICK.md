# A clock response without a payment

Observer 15 can distinguish two preparations of a sign at 0 using just
its **second ready answer**. It starts counting at opening. Its first
question can come before the signs disappear. A turn on 6–15 and a
payment to 15 contribute with opposite signs. The turn alone carries
a signal even when 15 has received nothing.

[Calculation](outside_tick.py) · [Probabilities](outside_tick.json) ·
[Two listeners and late ticks](TWO_CLOCKS.md).

## 2a · One local bit per opening

On [Duet L0](../SPEC.md), use blank edges and price 3 throughout.
Put the double at 0 in $(e_1\pm i e_2)/\sqrt 2$ and the vacancy at
6 in $e_0$. Give the listener $r$ the ground ray $e_0$ and all other
singles $e_4$. Use a separate opening for each listener. Everything
after opening follows the ordinary lottery. Count **all** first
questions of $r$, including waits and every kind of offer. Score the
ready bit $Y$ of $r$ on its second question, before any ensuing change
of price. The sign convention is the supplied detector frame. Swapping
the names of the two score-one axes reverses this contrast.

| Listener | $+i$ minus $-i$ in $E[Y]$ | From first load with 6 | From first receipt at listener |
|---|---:|---:|---:|
| 15 | $-2.01112\times10^{-8}$ | $-4.43039\times10^{-8}$ | $+2.41926\times10^{-8}$ |
| 16 | $+2.47267\times10^{-8}$ | 0 | $+2.47267\times10^{-8}$ |
| 5 | $+2.73547\times10^{-10}$ | no contact | $+2.59121\times10^{-10}$ |
| 13 | below $10^{-12}$ in the calculation | no contact | below $10^{-12}$ |

Other first loads can also contribute through changes of the peer's
price. At 15 the two probabilities are .82948518118047 and
.82948520129171. These are predicted means across openings. One
reply cannot determine a preparation. The computed residual at 13 is
too small to interpret at the numerical tolerance used here.

To measure the load contribution itself, score
$1_{\{\text{first question is load with 6}\}}(Y-g)$, where $g$ is
readiness on the fresh ground ray. All first offers of this kind
count, even a blocked move or a waited reply. No payment to the
listener can precede this reading on these trials. Keep the original
opening denominator. For the receipt contribution use the indicator
of a first payment into the listener instead. The latter changes the
price and lowers readiness. The $+i$ launch causes fewer such payments
at 15, hence the positive entry in the last column.

## 1 · Summing earlier offers

In units of 1/600 the address weights are 13 per load pair, 1 per
directed reserve and 12.5 per face. The weight of questions touching
the listener is $a=82.5$. Write $p_k(Q)=\exp[(E_k-Q)/16]$ with
$E_k$ the hand score, and $(g,m,d)=(p_0,p_1,p_4)$ at price 3.

Until cancellation the two signed homes cannot trade with a single
at the floor. An earlier wait or a blocked comparison filters each
within one score, leaving its ray unchanged. Only 0–6 can release
work. Its two ready answers turn both loads into singles and give
each home a half unit. Reversing both signs reverses the signed edge
and gives the same maps on this blank contact. The unit edge cannot
fire a face. The cancellation is almost sure, and the chance it
precedes the listener's first question in the proposal sum is

$$
h=\frac{13gm}{a+13gm}=.1033681065\ldots
$$

This split sums histories. It requires no comparison of the order
of disjoint events in the observer records.

On a load question with peer $k$, let $t_k$ be the probability that
the listener's ground ray turns to score one when both answer ready
and both loads are single. The two native directions give the same
$t_k$. Ports 0 and 5 give $6(2-\sqrt3)/25$ and the axial port 1
gives zero. If the release is still pending, the mean second answer
is

$$
g+\frac{13}a g(m-g)d\sum_{k\sim r,\ k\notin\{0,6\}} t_k .
$$

If release came first, let $b_k$ be the peer's conditional readiness
just before the first question and $n_k$ its number of spare halves.
Now the mean is

$$
g+\frac{13}a g(m-g)\sum_{k\sim r}t_k E[b_k]
+\frac1a g\big(p_0(3.5)-g\big)\sum_{k\sim r}E[b_k 1_{n_k>0}].
$$

Average the two expressions with respective weights $1-h,h$.
The load term needs both parties ready. The payment term additionally
needs a funded donor. Faces and all other outcomes preserve the
listener's ground score and price. No unseen offer can change the
listener before its next question.

### How the expectations were evaluated

The [joint comparison instrument](../quantum/instrument.py) sums both
settings, both work answers and both sharp phase answers on 0–6.
Keep the joint weights of the resulting rays. Every later turn and
filter respects the triplet and upper doublet, with one upper ready
rate. At each endpoint it suffices to retain the triplet's $3\times3$
matrix and the upper population. Elsewhere every hand except the
untouched listener stays upper. There are 190 placements of the two
halves among the remaining 19 homes, allowing both on the same home.

Between release and the first question, sum every offer missing $r$.
Apply the readiness filters on both the ready and wait branches.
On both-ready load branches replace the filtered pair by its turned
output. On each funded, both-ready reserve branch move its weight
to the new placement. Stable faces only filter. Offers acting as the
identity can be removed from the race. For passive payments at most
two donors have three destinations each, so six slots, padded with
identity weight, suffice in addition to all offers touching 0 or 6.

With stopping probability $s$ in the reduced lottery and normalized
continuation $K$, use $s\sum_{\ell\ge0}(1-s)^\ell K^\ell$ on the
initial joint weights. The omitted mass per arm is below $10^{-16}$.
As a check for 15 and 16, keep **all** reserve addresses, evolve just
the signed difference and apply the whole ready effect. After 45
terms the omitted contribution to the contrast is bounded by
$h(1-s)^{45}<2.95\times10^{-11}$ since both tails have the same mass
and the score lies in $[0,1]$. The truncated values already have the
reported signs. These are tail bounds in exact arithmetic. Detector
identities are checked in floating point to $10^{-12}$ or tighter.

## 2b · An independently matched sequence

Observer 6 first records strict 0–6. Its later comparison with 15
is 15's first question and is a load. In between, exclude any
0–6 load or reserve question touching 6. Keep every other offer,
including any wait. The remaining 6–16 turns are axial and all
faces are stable. They preserve mean readiness at 6 when all answers
are retained. The order follows from the two shared records at 6.

In units of 1/1200 the first race touching 6 or 15 has weight 250.
After strict, the next race counts 165 for 15, 26 for 0–6 loads and
8 for reserve questions of 6 missing 15. The probability of this
match in either arm is $(26/250)gm(26/199)=.00994114905$.

A direct sum over the [executable detector](../candidate.py) for
every receiving tag, both settings and all four pairs of ready
and wait replies agrees with the [work-to-clock prediction](RELEASE_CLOCK.md).
The mean ready probabilities at 6 on the matched comparison are
.8555058113 and .8564453012. Each predicts
$g+g(m-g)t_6 E[b_6]$ for 15. This gives .8314677634 versus .8314704415,
a difference of $-2.67804\times10^{-6}$ per match, or
$-2.66228\times10^{-8}$ per opening scoring unmatched trials zero.

A sharp detector at 6 followed by local readiness and a quiet turn
accounts for this result. It gives neither an independent flight
time nor energy in an outgoing wave. [Late questions](LATE_PAIR.md)
test whether local memory can still be identified long after release.
For the open radiation and propagation premises see
[OW-08](ENCOUNTER.md) and [OW-29](TWO_CLOCKS.md#2b--scope-for-ow-08-and-ow-29).

From the repository root run
`python -B -m model.candidate_laws.duet.openwave.outside_tick`.
