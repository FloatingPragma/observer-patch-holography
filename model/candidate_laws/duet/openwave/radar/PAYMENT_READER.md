# Fifteen polarization moments from neutral payments

**Observer 1 can reconstruct the six mean polarization components and
nine pair correlations of a repeatedly prepared mixture of two upper
hands.** It uses the first paid bit and mean ready count on a common face.
The terminal tags and terminal setting can all stay hidden. This is an
identifiability result at probability resolution. The worst error gain
exceeds 35,000 for the decoder used here.

[Payment calibration](TIMED_PAIR.md) · [Native replay](payment_reader.py) ·
[Rank certificate](payment_rank.py) · [Free sample comparison](FREE_INPUTS.md)

## 1 · Which preparation survives the meeting?

Use the [same two moves and meeting](TIMED_PAIR.md) with a double at 0
and a vacancy at 2. Supply two upper rays in the frame with the intended
movement undone, described by unit Bloch vectors $x,y$. Repeat the same
unknown mixture for every choice of holds. Ask for $n$ approved holds on
0–4 and $m$ on 2–3 before their respective moves. Retry each controlled
question through approval. Upper readiness is scalar, so refusals cannot
filter the polarizations. Each carrier sees $n+2$ or $m+2$ jointly approved
contacts through the strict meeting, plus its own ready replies on
partner waits. Require both displaced tags 4 as before. Their joint
probability depends on the holds but is at least .5507 on the panels
below and independent of $x,y$. Use a fair shared strict setting. After
the meeting restore the ordinary lottery.

## 2a · What the clock determines

The unknowns are $X=E[x]$, $Y=E[y]$ and $C=E[xy^T]$. For upper port pulses
$U_j$, define $a(n,t)$ by

$$
U=U_1^t U_5^n,\qquad U^\dagger\operatorname{diag}(-1,1)U=a(n,t)\cdot\sigma.
$$

For strict sense $t=\pm1$ at 4 use $a=a(n,t)$ and $b=a(-m,-t)$.
The swap puts the first report at 3. Its T,D weights are
$\ell+d(a\cdot x)$ with $\ell=(1,3)^T/4$ and $d=(-1,1)^T/4$.
For either calibrated payment table $F$ the predicted reading is the
average over the two senses of

$$
\ell^TF\ell+(d^TF\ell)a\cdot X+(\ell^TFd)b\cdot Y
 +(d^TFd)a^TCb.
$$

Use all nine pairs from $\{0,4,8\}^2$ for first success and mean ready
count. These 18 numbers determine exactly 14 components. The two tables
are symmetric under the contact reflection interchanging 3 and 4. The
determinant of their single and pair coefficients is about .00011337.
The remaining ambiguity exchanges a bias along the port-5 axis $u$,
the unit vector along $((1-\sqrt5)/2,0,1)$. Shifting $X$ by $\lambda u$
and $Y$ by $-\lambda u$ at fixed $C$ cancels because the averaged
projections of $a,b$ on $u$ agree for all holds. This happens for
realizable preparations. Give rays $iu,ju$ for $i,j=\pm1$ probabilities
$[1+\lambda(i-j)]/4$ for $|\lambda|\le1/2$.

### One more paid bit breaks the ambiguity

On the zero-hold panel, register the following addresses from the ordinary
future. The first question at 3 after the meeting is a quiet 3–8 load
comparison, either sense. Its next question is also 4's first, on face 0.
This has probability $(26/250)(25/250)=.0104$. Keep every answer to
3–8, including failures. The only outcome used is whether 1 reports
payment on that face question. Before it, no other transfer can draw
on 3 or 4 and no other home has spare reserve.

Write $r=(e^{-3.5/16},e^{(\gamma-3.5)/16})^T$,
$p=e^{(\gamma-3)/16}$ and let $M$ be one minus the squared ground
amplitude of the port-0 triplet turn. Joint approval rotates the triplet
at 3. The resulting table is

$$
F'=p^3 r' r^T,\qquad
r'_T=r_T+p r_T^2 M(e^{1/16}-1),\qquad r'_D=r_D .
$$

The slope on the missing direction has magnitude .00042422. The resulting
19 by 15 slope matrix $A$ has a checked left inverse. With the calibrated
entries enclosed to $2\,10^{-10}$ and independent 160-bit interval
arithmetic for the pulses, a trial inverse $L$ obeys
$\|I-LA\|_\infty<.0001$ and $\|L\|_\infty<35059$.
Thus $(LA)^{-1}L$ has gain below 35063. Removing one row loses at most
one rank, proving the preceding count. At fixed exact calibration, errors
of at most one part in a million in each statistic can cost .0351 in a
moment. The calculation gives no such sampling precision.

## 2b · Comparisons on other settings

Observer 1 needs the others' reports to register the preparation and the
extra pair of addresses. It counts only its own face-ready marks.
The [replay](payment_reader.py) uses four pairs of normalized vectors
listed in MIX with weights 1, 2, 3 and 4 tenths. It sums the native
terminal branches and uses the same calibrated future responses.
The extra paid probability is .772843267. Decoding those probabilities
and predicting three unused hold pairs gives the following results.

| Holds | First pays | Mean ready | Pays before transfer | First if shuffled |
|---|---:|---:|---:|---:|
| 1, 2 | .775846263 | 1.267438584 | .648591740 | .775957419 |
| 5, 3 | .777580484 | 1.264713066 | .648772014 | .777625809 |
| 9, 7 | .788487715 | 1.245648339 | .649947465 | .788620937 |

The shuffle replaces $C$ by $XY^T$. All nine predictions agree with
the branch calculation. The script also tests revealing the strict sense,
and supplying consecutive 3→8 reserve and face questions. The reserve
variant requires that extra schedule since a further transfer from 8
could intervene. Neither variant enters the rank certificate.

This measures correlations of a supplied ensemble. It cannot distinguish
mixtures with the same moments, establish entanglement, or turn a neutral
receipt into a measurement of photon spin or direction in 3+1 dimensions.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.payment_reader
python -B -m model.candidate_laws.duet.openwave.radar.payment_rank
~~~
