# Can another home read the answer after the meeting?

The [two-bit experiment](TWO_BITS.md) asks for one of two bits after
the preparation. In this version both meeting answers are sealed.
Home 8 follows its first departure on its own question count. The
[checker](displaced.py) bounds the mean success probability from below
by 76.51% on the prepared opening, with all releases counted.

A tighter calculation below raises the lower bound to **77.37%**.
The [1,024 simulated releases](displaced.json.gz) give **836 correct
(81.64%)**. No launch is discarded. The result distinguishes two
classical symbols from three across the choice of measurement.
It leaves open how much of the record an effective field would carry.

## 2a · What home 8 sees

Use the four words, matching 13 approved holds on each contact,
one face question, the half payment, the two moves and the independent
choice of setting from [the original preparation](TWO_BITS.md).
Add a double at 8, also with upper ray $e_4$. Start with reserve 3
except at the following homes.

| Home | 0 | 1 | 2 | 3 | 4 | 8 | 17 | 18 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Reserve | 6 | 3.5 | 40 | 40.5 | 3.5 | 4.5 | 123 | 123 |

This redistributes the ordinary total reserve of 380. The added
double changes both the signed load and the energy compared with
the earlier passive experiment. No earlier question involves 8.
At the 3–4 cancellation the reserves at 3 and 8 are 6 and 4.5.
Only the double at 8 remains. All proposals from here on use
[ordinary Duet](../../candidate.py), including all refusals.

Home 8 counts its own questions, including face and reserve offers.
It guesses one **only** if its first departure is to 3 within 192
questions and the single it receives gives phase tag 4. Otherwise
it guesses zero. The input, setting and both meeting tags are
hidden. The move carries the single from
3 to 8. The observer at 8 uses the partner on that receipt. It
never consults a scheduler clock.

| Reading | Result |
|---|---:|
| Questions at 8 | 18,269 |
| First departures to 3 | 1,021 |
| First departures elsewhere | 3 |
| Timeouts | 0 |
| Total recorded proposals, including preparation | 314,304 |

The input $x$ is uniform on 00, 01, 10, 11. Setting $y$ chooses
the left or right bit with equal probability after both moves.
The fixed one-sided binomial bound against success at most 3/4
is $2.445\times10^{-7}$ rounded up. This uses all 1,024 trials.
Selecting only jointly funded encounters could leak input
information even if every input had the same admission rate.

## 1 · What crosses the choice

Let $p=p_{xy}$ be the [calculated probability of tag 4 at 3](TWO_BITS.md).
The altered prices change retries. In the upper doublet every retry
acts by a scalar. The ray left at 1 has had 13 inverse turns, and
0 receives the former hand at 4 after its 13 inverse turns and
the move. The other output at the meeting depends on the setting
but carries no further information about the order. Excluding the
preparation journals, the only remaining dependence on $x$ at fixed
$y$ is at 3. Averaging its unobserved tags gives

$$
p|4\rangle\langle4|+
(1-p)(|0\rangle\langle0|+|3\rangle\langle3|)/2.
$$

The equal probabilities of the two native superpositions cancel
their cross terms. Until the first departure, 3 stays single.
The triplet component cannot produce tag 4 at 8 on that departure.
In the doublet, changing orientation leaves the distribution of
every earlier question, price and approval unchanged. Each history
acts on that doublet by a unitary up to scalars. The work detector
also acts by a scalar there. Write $S_y$ for the doublet probability
of a timely departure to 3 and $q_y$ for the joint probability of
that event and tag 4 starting with $e_4$. The corresponding joint
probability from $e_3$ is $S_y-q_y$ by orthogonality. Thus

$$
P(1\mid x,y)=p q_y+(1-p)(S_y-q_y)/2,\qquad
C_y=(3q_y-S_y)/2.
$$

For a fixed question the constant part drops out because the
target bit is balanced. The advantage over 1/2 is the earlier
advantage times $C_y$. The earlier advantage is positive for each
question and averages .3386193145. A control randomizing the
doublet orientation at 3 preserves its sector, clocks and prices
but gives $C_y=S_y/4$. That control can score at most **58.47%**.

The [one-bit bound and three-symbol construction](TWO_BITS.md)
apply **before the setting is chosen**. With independent shared
randomness, three classical symbols suffice to sample the flag
that 3 had tag 4. Otherwise sample its two possible collapsed rays
with equal probability. Ordinary conditional simulation now gives
the whole subsequent history. Two symbols cannot exceed 75%
without extra access to the input, for example through timing or a
journal. Once the setting is known, the flag alone plus independent
randomness suffices for the order dependence. This experiment does
not measure a three-symbol transmission from 3 to 8.

## 2a · A bound with no selection on the outcome

Consider the upper doublet at 3. On the ordered edge (3,8), choice
0 holds and choice 1 moves. Write $P$ for the positive turn on 3
during the move. Before any departure, only face 0 can pay, at
most once and for one unit. The field on 3–8 remains blank. Given
a funded, approved load on that edge the two choices are fair.
For a unit doublet ray $v$ define

$$
F(v)=\sum_{k\ge0}2^{-k-1}
\left(\tfrac32|\langle4|P^{1-k}v\rangle|^2-\tfrac12\right).
$$

Averaging the move payoff and $F(P^{-1}v)$ after a hold preserves
$F(v)$. The payoff for absent or wrong-edge departure is zero.
For $c=\cos(\pi/6)$ the weighted cosine of $(1-k)\pi/6$ equals
$(2c-1/2)/(5-4c)$. The transverse squared component of the port
axis is $(1+1/\sqrt5)/2$. Hence $F(e_4)=.8926363678$.

Stop this calculation on departure, timeout or a flag below.
The flags bound errors in the proof. **The detector never uses them.**
Before stopping, at most two approved reserve events touch 2 or 4.
At most two net halves have moved from 8 to 3 and at most three
the other way. Consequently the prices at 3 and 8 stay at least
3.5 and their sum is at most 12.5. Their move is funded. With
$\gamma=(3+\sqrt5)/2$ its probability per proposal is at least
$\alpha=(13/1200)\exp((2\gamma-12.5)/16)$.

| Flag or timeout | Upper probability |
|---|---:|
| Approved load or reserve between 8 and 17 or 18, or outward reserve from either neighbour on its other edges | .004429 |
| Third approved reserve touching 2 or 4 | .012211 |
| Net halves sent 8→3 reach +3 or −4 | .001902 |
| 192 questions at 8 before a move or flag | .000053 |

The first rate is bounded by $b=(17/300)e^{(\gamma-123)/16}$,
and the second by $a=e^{(\gamma-39)/16}/50$ per occurrence.
Competing with the move gives $b/(b+\alpha)$ and
$[a/(a+\alpha)]^3$. For internal reserve events the two directions
and the move have conditional weights 2, 2 and 13, sharing the
same approvals. A first bound flags any third reserve, at cost
$(4/17)^3$. For the tighter bound use the smaller root
$r=(17-\sqrt{273})/4$ of $17r=2+2r^2$. The probability of hitting
a boundary at distance $m$ before a move is at most $r^m$ by
one-step conditioning on these weights. Other stops only shorten
the walk. Add $r^3+r^4$. The timeout bound uses the probability
$165/1200$ of a question at 8, giving $(1-1200\alpha/165)^{192}$.

An approved quiet turn on 3–2 or 3–4 has a fair sign given the
past. Averaging its opposite rotations changes the Bloch vector
by at most $1-c$. The slope of $F$ has norm at most $3/4$.
Summing the possible losses before stopping costs at most

$$
L=\tfrac34(1-c)(13/300)e^{(\gamma-39)/16}/\alpha=.06513001\ldots
$$

The geometric average in $F$ leaves the axial part intact and
multiplies the transverse length by $1/\sqrt{5-4c}$. Thus multiply
$L$ by $\eta=\sqrt{t+(1-t)/(5-4c)}=.864594\ldots$ where
$t=(1-1/\sqrt5)/2$. These are conditional bounds at the current
question. Future funding may depend on the past. The range of the
payoff is $[-1/2,1]$, so each flag costs at most 1.5 in contrast.
The first calculation with $L$ and the third-reserve flag gives
.76511518. With the two refinements the mean success is at least

$$
\tfrac12+.3386193145
\left(F(e_4)-\eta L-\tfrac32\sum_i \Pr(\text{flag or timeout }i)\right)
\ \ge\ .77375
$$

using the unrounded bounds in the [interval calculation](displaced.py).
For example, the first rate counts load and reserve on two edges
at $2(0.65+0.10)/30$ plus four outward reserve directions at
$4(0.10)/60$. The second counts reserve proposals on six edges
at $6(0.10)/30$. Each requires a reply at the stated high price.
There is no time conversion from proposal counts to elapsed seconds.

## 2b · Compare the signed records after scoring

The [secondary check](hold_return.py) now opens 3's sealed tag.
In 508 cases 3 had tag 4 and the first departure from 8 went to 3.
The observed turns in order, including any quiet turns at 3,
predict 38.12 misses with conditional standard deviation 5.39.
There were 30. In the 357 cases without a quiet turn on an outside
edge of 3, only the number $k$ of approved holds on 3–8 matters.
The predicted miss probability is

$$
\frac{1+1/\sqrt5}{2}\sin^2((k-1)\pi/12).
$$

One hold exactly undoes the subsequent move's turn. All 83 such
returns reproduced tag 4, compared with 12 misses in the other
274. A constant miss rate gives conditional probability .03945
of zero in the one-hold group given 12 total misses. This is a
follow-up using the same records. The observation counts approved
contacts. A rigid period on an independently calibrated clock,
spin, a free radiation signal and its speed remain open.

## Replay

Run from the repository root. The first command repeats the full
native simulation using independent streams for input, setting and
law with seed tuple (202612220927, trial index, stream index). It
compares the uncompressed archive byte for byte. Omit the switch to
check the stored records and bounds only.

~~~sh
python -m model.candidate_laws.duet.openwave.radar.displaced --regenerate
python -m model.candidate_laws.duet.openwave.radar.hold_return
~~~

Each row stores kind, address, choice, ready mask and outcome, followed
by any work and phase readings in the [native order](order_clock.py).
The primary reader validates the prefix and passes only the question
count, departure partner and received tag to the guess function.
