# Two fresh probes read an earlier cancellation

**Changing the first pair reverses a prediction for the second
pair's phase product.** Each detector by itself has exactly the same
conditional distribution. A second preparation removes the change
while retaining a nonzero correlation. The effect reads a deposited
signed edge. It need not carry a phase answer from the earlier pair.

[Calculation](second_phase.py) · [20 detector comparisons](second_phase.json) ·
[Direct draws](second_sample.py) · [Scores](second_sample.json) ·
[Raw replies](second_sample.json.gz) · [Other routes](ROUTE_PHASE.md).
From the repository root use `python -B -m model.candidate_laws.duet.openwave.second_phase`
or replace the last component with `second_sample` to score the
archive. Add `--replay` to that command to regenerate the draws.

## 2a · Two records at the third ready tick

Use the twenty-home sphere with blank edges, loads $(1-e,1+e)$ at
0 and 1, loads $(1-t,1+t)$ at 5 and 6, and singles elsewhere.
Use $e=+1,-1$ or a blank $e=0$, and $t=\pm1$. Reserve starts at
3, except for $P=3.5$ or $4$ at 5 and 6, and 3.5 at 0 and 1 in
the blank. Start all other hands in $e_4$. At 5 and 6 supply

$$
 (e_0+u z e_3)/\sqrt2,\qquad (e_0+w e_3)/\sqrt2 .
$$

Choose $z$ uniformly among the four fourth roots of unity. Use
$w=z$ for the same rotation, $w=\bar z$ for opposite rotations and
an independent uniform $w$ for the control. Hide these random choices
from the readers. Set $u=1,i$ for calibration and reserve
$u=(3+4i)/5$ as a further comparison. The preparations and relative
axes are supplied. Make no later intervention on the probes.

Match these local questions under the ordinary lottery, requiring
both ready at each. Count all work and phase answers.

1. The first question of both 0 and 1 is their common load
   comparison, setting 0. They become singles with reserve 3.5.
   The blank has a quiet question. The other openings cancel a
   pair and write $e$ on the shared edge.
2. On their next questions, 0 admits the probe from 6 and 1 admits
   the probe from 5. These are the first questions at 6 and 5.
   For $t=1$ the settings are 1 and 0 respectively. Reverse both
   for $t=-1$. Either arrival order counts. Each move costs one
   unit. The probes now have reserves $P-1/2$ at both receivers.
3. On their third questions 0 and 1 compare loads again, with
   setting 0 or 1 as specified. Record the change $R$ in their
   summed reserve. For each phase tag record $X=1$ on 0, $-1$
   on 3 and zero otherwise. Form $Y=X_0X_1$ on a strict repair.
   For an unconditional score give every other opening zero.

The edge changes to $e-t$ on success. The two disappearing loads
return two units, so

$$R=2+e^2-(e-t)^2=1+2et.$$

For $P=3.5$ and $e=-t$ this would take the reserves below the
floor. All four such comparisons are refused, even when both ready.
Another route can still allow cancellation, as the
[face control](SECOND_MEETING.md) shows.

### Conditional mean of the product

At $P=4$, $t=1$ and final setting 0 the following predictions
average over all hidden rotations. The last column uses $u=i$.

| $e$ | $R$ | Same, $1$ | Same, $i$ | Same, $(3+4i)/5$ | Opposite, $i$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | .250402 | −.023311 | .131593 | −.127708 |
| 1 | 3 | .200449 | −.151871 | −.001227 | −.127708 |
| −1 | −1 | .225038 | .112261 | .224832 | −.127708 |

The independent control gives zero. Identical single-detector
marginals refer to the final work and phase readings conditional
on a match. Prices and credits are separately informative.

## 1 · Why the two preparations disagree

Before the final measurement propagate the two unit-phase inputs
through the successful filters, port turns and swaps. Omit the
signed link and joint sign for this reference calculation. For the
resulting normalized vectors $v_h$ at the receiving homes put

$$
\eta=(2+2\sqrt{22})/15,\qquad
c_h=2\eta\,\overline{\phi_h v_{h0}}v_{h3},\qquad
\phi_0=1,\quad\phi_1=i.
$$

The [work meter](STRICT.md) supplies $\eta$. The blank crossings at
entry measure the departing singles. Each probe carries its own
ray for every answer of that single. On the final exchange the
probe from 5 is read at 0, that from 6 at 1. The adjoint link at
0 and forward link at 1 give complex responses

$$
a=c_0uz\,e^{i e\theta},\qquad b=c_1 w\,e^{-i e\theta}.
$$

Use $\theta=5/18$ radians from the [independent 9–18
comparison](WORK_PHASE.md). The coupling is a declared part of Duet.

The strict contact changes the sign of the doublet–doublet term.
On the two detected axes this takes the product of two Pauli X
observables to the product of two Pauli Y observables. Thus the
conditional mean is $\operatorname{Im}a\,\operatorname{Im}b$.
Other levels contribute zero to this contrast. Deleting just that
joint sign would give $\operatorname{Re}a\,\operatorname{Re}b$.
The uniform average gives

$$
 C_{\rm same}(u)=\tfrac12\operatorname{Re}
 (u c_0\bar c_1 e^{2i e\theta}),\qquad
 C_{\rm opposite}(u)=-\tfrac12\operatorname{Re}(u c_0 c_1).
$$

Deleting the joint sign preserves the first reading and reverses
the second. The second preparation therefore tests a part of the
instrument that the first one misses. For each mode set
$F=C_{\rm blank}(1)-i C_{\rm blank}(i)$. Substitute the measured
$e=(R-1)/(2t)$ into the exponential for the same rotation. For
opposite rotations keep $F$ unchanged. The real part after multiplying
by $u$ predicts the remaining settings, including the held phase.

The checker also compares **every** terminal work and phase
probability against the independent control. Let $p_{kj}$ be the
probability of work label $k$ on level $j$, and let
$d_k=\sqrt{p_{k0}p_{k3}}/\eta$. At work labels $k,l$ and phase
labels $x,y$ the entire conditional difference is

$$
 \Delta P_{klxy}=C(u)d_kd_l X(x)X(y)/4 .
$$

Summing out either phase, or merging its two nonzero tags, erases
the difference. A [separate preparation](SECOND_WITNESS.md)
tests a bound for a specified separable model of the two detectors.
A shared classical sampler at this one contact can still reproduce
the tables. There is no test here of spacelike separation.

## 2b · What was matched, and what was sampled?

For a pending home set $S$ let $q(S)$ be $6.5/600$ divided by the
proposal probability of touching $S$. Unrelated proposals sum out.
For the two disjoint arrival orders the probability of the required
addresses and settings alone is

$$
 q(0156)^2\,[q(015)+q(016)]\,q(01)=3.866518\,10^{-6}.
$$

Here digits name homes. The first work and phase table is summed
jointly with the two next ready probabilities. The remaining factors
are the incoming probes' ready probabilities and those of both
probes at the last meeting. The full matching probability is
$1.829618\,10^{-6}$ per written opening in the table and
$1.736279\,10^{-6}$ for the blank. The two orders have equal
weight. No common elapsed time is assigned to them.

### Direct simulated readings

For the $u=i$ column above, **fix the four addresses and settings**
and randomize the order of the two arrivals fairly. Run the native
comparison instrument including waits. Each of six independent arms
has 4,096 attempts, seeds 20261221401 through 20261221406 in table
order. A wait ends the attempt and scores zero per attempt. The
archive stores rotation indices, order, then the readiness answers,
work labels and phase tags at each question.

| Rotation | $e$ | Matches | Predicted if matched | Measured if matched | Per attempt |
|---|---:|---:|---:|---:|---:|
| Same | 1 | 1987 | −.15187 | −.16558 | −.08032 |
| Same | −1 | 1900 | .11226 | .10000 | .04639 |
| Opposite | 1 | 1969 | −.12771 | −.12900 | −.06201 |
| Opposite | −1 | 1942 | −.12771 | −.13028 | −.06177 |
| Independent | 1 | 1918 | 0 | .00365 | .00171 |
| Independent | −1 | 1929 | 0 | .01711 | .00806 |

For $b(n)=\sqrt{2\log(6000)/n}$, Hoeffding bounds with a union
bound cover 30 comparisons simultaneously at 99%. Use $b(4096)/2$
for the match fraction, $b(4096)$ for the per-attempt mean and
$b(n)$ for the product and two local means conditional on the
$n$ matches. All pass. The first two conditional intervals exclude
zero on opposite sides. These draws check a simulated detector on
specified contacts. The free match probability above comes from
the lottery calculation. Neither result establishes a photon,
a propagation speed or the electric identity of the signs.
