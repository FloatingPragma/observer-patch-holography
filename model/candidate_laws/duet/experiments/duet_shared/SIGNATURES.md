# What the second signature reveals

**Two disjoint preparations give exactly the same receiver and
clock statistics. The home paying the receiver can tell them
apart over repeated launches.** The extra reading is already
on the receipt. Five named closing edges suffice to recover
every missing source weight with exact probabilities.

[Integer calculation and receiver](cosigners.py) ·
[Signatures](cosigners.json) · [Checks](test_cosigners.py) ·
[Clocks and releases](RIM.md)

This result uses Duet and experimental Duet Shared on the twenty
homes of Level 0. Keep the upper hands and energy analysers of
the [adjacent experiment](FACE.md). It leaves the usual mixed
opening and the identification of physical time open. The
final law remains open.

## 1 · What is hidden

Choose an edge with a fixed but unknown distribution over the
thirty contacts. Prepare the two halves by strict repair on
that edge. Start the reading after the booking. Apply the full
lottery to first reunion. Participants can compare the receipts
after the run. Withhold the opening edge from the reader.

First give observer 13 the final recipient and the holders'
two counts $L,F$ as defined in the [clock test](RIM.md).
Include all three together, even on runs with zero marks.
The first reader has no names attached to intermediate marks.
The second reader can also ask whether the two participants
in the closing payment were the ends of a specified edge.
Publication and the stopping rule are supplied.

## 2a · A comparison on the recorded releases

Take the ten edges of the ring between the two caps.
Give sign +1 to 5–15, 6–16, 7–17, 8–18 and 9–19.
Give sign −1 to the other five ring edges. The remaining
twenty contacts have sign zero. Compare a uniform launch
on the five positive edges with a uniform launch on the
five negative ones. The first reader has the same joint
distribution in both preparations, even with unlimited data.
The proof below includes both clocks and every recipient.

Once the reader sees both signatures, score the sign of
the closing edge. Its mean is the opening sign times

$$
\rho(z)=\frac{1039 z}{1911+1039 z},\qquad
z=\begin{cases}
\exp(-1/32)&\text{Duet},\\
1&\text{Duet Shared}.
\end{cases}
$$

This holds for **each** ring opening. It lets us test
the forecast without balancing the observed samples.
Reveal the opening tag for scoring and multiply the two
signs. Retain every ring launch in both adjacent panels,
including every payment outside the ring. This additional
test was chosen after the earlier face and bearing analyses.
It reuses the archive. We set the contrast before counting
the matches.

| Law | Opposite | Outside | Same | Mean and standard error | Prediction | Bound |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Duet | 105 | 307 | 350 | .32152 ± .02547 | .34511 | .11542 |
| Duet Shared | 94 | 263 | 343 | .35571 ± .02669 | .35220 | .12042 |

Conditional on the chosen launches, compare each mean with
the payment forecast and zero. Use the two-sided Hoeffding
radius $\sqrt{2\log(8/.05)/n}$ for each of the four checks.
Both predictions survive and both zero contrasts fail.
This tests one difference of preparations. The five-dimensional
statement below is an exact property of the law. Recovering
arbitrary mixtures at this precision is a separate problem.

## 2b · How much can the observers recover?

Write $U$ for the matrix restricting the 190 distinct pairs
to the thirty adjacent ones. Let $C$ be the unsigned incidence
matrix with an edge per row and a home per column. Let $A$
be adjacency by one payment to an empty home on the distinct
pairs. In the units of the [receiver calculation](RIM.md),

$$
H_z=6 I-A+2(z-1) U^\mathsf{T} U,\qquad
G_z(t)=U(H_z+tI)^{-1}U^\mathsf{T}.
$$

The closing rate to either endpoint is $z$. The matrix for
the first reader, with launch edges as rows, is $zG_z(t) C$.
For the unordered closing edge it is $2zG_z(t)$. Weighting
each outcome by $a^L b^F$ for $0\le a,b\le1$ gives

$$
t=[39(1-a)+15(1-b)]/p,\qquad p=\exp((\sqrt5-3)/32).
$$

This follows by conditioning on the next offer. Neither clock
mark changes the placement or the rates. Equality for every
$t$ in an interval determines the rational matrix response
and hence the joint probabilities by the generating function.
The inference uses exact probabilities. For example, 190
distinct weights on just one clock suffice for equality since
the common determinant has degree 190 and the numerators
have degree at most 189. This is no recommendation to
extrapolate a noisy histogram.

### A lower bound on visible differences

The full matrix $H_z$ is positive definite by connectivity
to reunion, so $G_z(0)$ is invertible. $C$ has rank twenty
because the connected contact graph contains a pentagon.
A vector summing to zero on every edge must alternate sign
and must vanish around that odd cycle. The recipient alone
therefore gives rank twenty.

Set $B_k=UA^kU^\mathsf{T}$. In the expansion at large
$x=6+t$, the first four coefficients of $G_z(t)C$ span
the same columns as

$$
C,\quad B_1 C=0,\quad B_2 C=(2I+CC^\mathsf{T})C,\quad B_3 C.
$$

Indeed each insertion of $U^\mathsf{T}U$ between powers
of $A$ factors a coefficient into products of shorter
$B_j$. Through degree three all such extra columns lie
in the span of $C$. The [exact rank](cosigners.py) of
the four blocks together is 25. Thus any invisible source
difference lies in the five-dimensional left nullspace $W$
of these columns. Its entries sum to zero since $C$ has
two ones per row. Every such direction is available as
a sufficiently small change of the uniform source.

### Why longer records of these totals cannot do better

For a basis of $W$ the integer check verifies, for each
column $w$ and $v=U^\mathsf{T}w$,

$$
UA^k v=c_k w,\qquad (c_0,\ldots,c_5)=(1,0,2,-2,14,-30),
$$

$$
A^6 v=(8I-32A-16A^2+31A^3+13A^4-3A^5)v .
$$

This gives the same scalar action for all powers by induction.
The calculation uses integer basis entries of magnitude at
most 100 and at most six neighbours for each of six steps.
Consequently $G_1(t)$ acts on $W$ by a scalar $g(t)$,
first by expansion at large $x$ and then by rational identity.
At $t=0$ the six-term recurrence gives $g(0)=1039/5900$.
The identity

$$
G_z(t)=G_1(t)-2(z-1)G_1(t)G_z(t)
$$

gives scalar $g(t)/(1+2(z-1)g(t))$ for either law.
By symmetry and $C^\mathsf{T}w=0$, the first reader loses
all five directions for every clock weight. The signed ring
vector belongs to $W$. Multiplying the last scalar by $2z$
at zero gives the stated $\rho$ and the prediction on each
opening. A double signature has kept information erased by
a single address and two totals.

### Which signatures suffice?

Within the remaining five directions each named closing
edge adds only one linear reading, even with both totals.
Its row is the corresponding coordinate on $W$ times the
same scalar function. At least five named edge frequencies
are necessary in this class. The five sides 0–1, 0–6, 1–2,
2–3 and 6–15 give rank five by exact elimination. Counting
each side's closures over all trials suffices since
$\rho>0$. If both signers must belong to a specified group,
these six homes suffice in addition to the first reader's
reports. [Checking all five-home sets](test_cosigners.py)
finds only twelve with at least five internal edges. Each
gives rank four. This lower bound concerns named internal
edges. A different joint detector needs its own bound.

This is source recovery on contacts. A scalar detector that
forgets the other participant could miss a change in the
source completely. Geometry, stress and particle identity
still require their own measured comparisons.

## Replay

Run `python -m model.candidate_laws.duet.experiments.duet_shared.cosigners`
from the repository root. The [sender addresses](cosigners.json)
are in the ring and face manifest order of the first 6,144
[compact reports](rim_pages.json.gz), with SHA-256
`39a6d3ff1a77b0520d52c9823b5ebcac23974ddc82b21085f1e5f84b22747bbd`
for the sender file. To recheck the full receipts, add
`--adjacent FOLDER` where the [two original manifests](RIM.md)
and their packets are under `ring` and `face`. The reader
checks both manifests and every packet digest, the opening,
the two signatures and the recipient.
