# What two signs tell a Janus observer

[Specification](SPEC.md) · [Rule](law.py) · [Scorecard](SCORECARD.md)

Home 1 asks home 0 about a direction. Home 0 sends two signs. Both homes
record the signs and whether they agree. Can a reader who sees **both signs**
tell how the input was prepared, even when the final answers look identical?

On the twelve Janus directions a single qubit predicts the probabilities of
the whole reply. The reader can distinguish exactly those mixtures of inputs
whose mean directions differ, given a choice of questions and repeated
preparations. A classical rule produces the same readings. There are even
two events a qubit permits together that Janus can offer only in separate
experiments. Janus is a candidate. The final law has not been found.

## The full page

**2a · The measurement.** Let $p$ be the direction retained by the responding
home and $q$ the direction requested by its neighbour. Both are unit vectors
to vertices of a regular icosahedron. The home draws a fresh vertex $u$,
called the pole, with weight proportional to $|q\cdot u|$. It sends

$$
x=\operatorname{sign}(p\cdot u),\qquad
y=\operatorname{sign}(q\cdot u).
$$

The neighbour returns $w=xy$. The shared page contains the contact address,
the request and all three signs. Earlier receipts travel with it. The
instrument exposes no pole, initial direction or count of random draws.
Any preparation log an observer holds is part of the information on which
the prediction is conditioned.

**Counting the outcomes.** Two vertices lie on the requested axis. The
other ten have absolute projection $1/\sqrt5$. The sum of the weights is
$Z=2+10/\sqrt5$. The vector $\sum_u u\,\operatorname{sign}(p\cdot u)$
is unchanged by a fifth of a turn about $p$, so it is parallel to $p$.
Its component along $p$ is $Z$. Thus

$$
\mathbb E[xy\mid p,q]
=\frac{q\cdot\sum_u u\,\operatorname{sign}(p\cdot u)}{Z}
=p\cdot q.
$$

Opposite poles have equal weights and reverse both signs. Each sign alone
is fair. The two ways to write the same product are equally likely. For
$a,b\in\{-1,+1\}$ the full probability is

$$
\Pr(x=a,y=b,w=ab\mid p,q)=\frac{1+ab\,p\cdot q}{4}.
$$

For a mixture replace $p$ by its mean $r$. Equal means give identical pages
in distribution for every request. Conversely, the measured contrasts
$\mathbb E[w\mid q]=r\cdot q$ determine $r$ because the port directions
span three dimensions.

**Qubit description.** Write $\sigma$ for the three Pauli matrices,
$\rho_r=(I+r\cdot\sigma)/2$ and $P_v=(I+v\cdot\sigma)/2$ for a unit
direction $v$. An effect is a positive matrix bounded by $I$ whose trace
against the preparation gives an event probability. The page has effect
$P_{abq}/2$. The two pages of a given product add to $P_{wq}$, and all
four add to $I$. This gives the trace formula on these questions for means
in the convex hull of the twelve vertices.

There is little freedom to disclose extra information. Any finer record
of a sharp result has an effect $E$ with $0\le E\le P_{wq}$. Positivity
makes $E$ vanish on the kernel of $P_{wq}$. The remaining space has
dimension one, so $E$ is a nonnegative multiple of $P_{wq}$. Given the
question and product, the probabilities of extra labels must therefore
be independent of the input. Janus gives each of its two labels weight
one half.

## Which pole weights work?

Suppose a rule uses the same two signs, gives equal weights to opposite
poles and chooses the distribution from $q$ alone, respecting every proper
turn. Let $h$ be the probability of drawing either pole on the requested
axis. The fifth-turn symmetry gives each other axis probability $(1-h)/5$.
Uniform sampling would give $h=1/6$.

Choose one representative of each axis in port order $(0,1,4,5,8,9)$.
Let $C$ have zero diagonal and off-diagonal entries equal to the signs
of the corresponding dot products. Their Gram matrix is $G=I+C/\sqrt5$.
The sum of the six outer products of the representatives is $2I$ by
icosahedral symmetry and trace. Hence $G^2=2G$ and $C^2=5I$.

For distinct representatives $i,j$, the requested axis $j$ contributes
sign $C_{ij}$. On the other five axes the signs sum to
$C_{ij}+(C^2)_{ij}=C_{ij}$. The six by six matrix of mean products is
therefore

$$
S=I+cC,\qquad c=h+\frac{1-h}{5}.
$$

Any qubit representation with fixed preparations and fixed binary
measurements factors this matrix through the four real dimensions of
Hermitian two by two matrices. Its rank is at most four. Since $C$ has
trace zero, its eigenvalues are $\pm\sqrt5$ three times each. With $c>0$,
the rank bound forces $c=1/\sqrt5$ and $h=(\sqrt5-1)/4$. These give exactly
the projection weights used above.

This uniqueness assumes a qubit description within the stated family.
The geometry alone allows uniform poles. They give positive answers on
adjacent ports with probability $2/3$, where Janus gives
$(1+1/\sqrt5)/2$.

## How a reader can test the distinction

**2a and 2b · Delivered records.** On the 20-home opening with seed 321,
home 1 asks home 0 about port 0 first. Vary only the preparation at 0
and its first pole. By local version 9, observer 19 has all complete
seals. The [check](check.py) compares all delivered histories over eight
preparations and twelve poles. The [records](records/results.json) give
four distinct histories, one for each first sign pair. Once that pair
agrees, the fixed continuation gives identical records.

The table sums the exact pole weights in this experiment. It gives the
probability **per pair** in each column.

| Preparation at home 0 | Each of $++$ and $--$ | Each of $+-$ and $-+$ |
|---|---:|---:|
| Equal mixture of 0 and 3 | $1/4$ | $1/4$ |
| Equal mixture of 1 and 2 | $1/4$ | $1/4$ |
| Uniform among the five neighbours of 0 | $(5+\sqrt5)/20$ | $(5-\sqrt5)/20$ |
| Port 0 with probability $(1+1/\sqrt5)/2$, otherwise 3 | $(5+\sqrt5)/20$ | $(5-\sqrt5)/20$ |

The first two means vanish. The last two means point along port 0 with
length $1/\sqrt5$. If the page also disclosed whether the pole lay on
the requested axis, the reader could test for that flag **and** opposite
signs. The probability would be zero in the third row and
$(3\sqrt5-5)/20$ in the fourth. A test confined to balanced opposite
mixtures would miss this distinction.

The [Lean certificate](Certificate.lean) checks the finite page table,
opposite signs and the balanced mixture identity. Exact probabilities
refer to independent draws from the declared measure. The executable
trials use reproducible seeds. A finite uniform collection of seeds can
give only rational frequencies.

## Successive questions

After agreement the home keeps $q$. After disagreement it keeps $-q$.
Of these two directions only $wq$ has the sign $x$ against the same pole.
Using that corrected direction at the next contact is a choice of memory
rule. For consecutive requests $q,q'$ it predicts

$$
\Pr(w'=s\mid w,q,q')=\frac{1+s w\,q\cdot q'}{2}.
$$

The same request repeats the product with certainty. Starting at $p$,
asking along $q$ and then returning to $p$ gives a positive answer with
probability $(1+(p\cdot q)^2)/2$, or $3/5$ for adjacent ports.
With fresh poles, multiplication of the conditional page probabilities
works also when later questions depend on both recorded signs. The
[finite checks](records/results.json) include 2,304 two-question branches
with this dependence. The sphere trials use fixed questions.

For $P=P_{wq}$ the qubit identity $P\rho P=\operatorname{tr}(P\rho)P$
gives exactly this conditional prediction. Preparing the signed direction
afresh gives it too. The experiment cannot distinguish a reset from
Lüders conditioning within an outcome of dimension one. Testing
[preservation of certain inputs](../../../Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean#L430)
within a larger outcome requires distinguishable inputs in its range.

## Two events without a common refinement

The [general probability theorem](../../../Lean/EventAlgebra/OperationalBornBridge.lean#L127-L139)
asks for one experiment with disjoint events for every pair of effects
whose sum is an effect. Janus fails this test on a single fresh input.

Take home 0's three contacts with homes 1, 5 and 2. Set the requests to
$(q,4,5)$ and read the three $x$ signs as binary digits, with plus equal
to one. Accept when the first product is positive and the number is less
than five. The three bits are fair and independent of that product. Using
$q=0$ and $q=2$ in separate trials gives

$$
E=\tfrac58 P_0,\qquad F=\tfrac58 P_2.
$$

Here the subscripts denote port directions. The [enumeration](records/frame_check.txt)
checks both effects over all twelve inputs and all triples of poles.
The two directions have dot product $-1/\sqrt5$. The largest eigenvalue
of their sum after scaling is

$$
\lambda_{\max}(E+F)=\tfrac58\left(1+\sqrt{(1-1/\sqrt5)/2}\right)<1.
$$

Thus a qubit permits the three effects $E,F,I-E-F$ together.

In Janus the first reply fixes the entire input to the next comparison.
Every branch of a longer experiment therefore has an effect proportional
to the first signed projector. This holds also for independent random
choices of initial axis and any later processing of the records. In a
positive sum giving a rank-one effect every nonzero term must have that
same range. To realize $E$ the experiment must choose the axis of 0 first
with probability at least $5/8$. For $F$ it must choose the distinct axis
of 2 with probability at least $5/8$. Their sum would exceed one. The
twelve preparations span the Hermitian matrices, so they leave no other
effect with the same probabilities on those inputs.

This excludes a common experiment with the stated first questions and
memory rule. It leaves open instruments that retain more of the input.

## A3 on complete journals

**2b · Agreement and uncertainty.** Fix the opening directions, requests
and contacts. A legal journal uses signs obtainable from a pole at each
encounter, the comparison $w=xy$, the signed memory update and exact
copies. Allow any joint distribution $L$ over these legal public records.
Use a finite collection of views of complete seals, including a full
journal, with positive weights $b_V$. A seal contains the home's three
replies and the receipts from its neighbours. Each receipt includes all
earlier replies by the same author.

Let $U$ be the law with fresh independent geometric draws. For the
[A3 reference](../../../docs/BASIS.md#the-three-premises) $T$, use the same
draws and signs, and return an independent fair answer at each encounter.
Both processes use the returned answer to set the next direction. Every
reference view comes from this single experiment.

Count each visible directed encounter once, giving $m_V$ in view $V$.
For each author the view contains an initial segment of its replies.
On a legal visible history the reference gives the required answer with
probability one half at each of those encounters. The probabilities of
the two reported signs agree between processes given the same past.
Unseen continuations sum to one. Hence $T_V=2^{-m_V}U_V$ on legal
records. For relative entropy $D$ this gives

$$
\sum_V b_V D(L_V\Vert T_V)
=\sum_V b_V D(L_V\Vert U_V)
+(\log 2)\sum_V b_V m_V.
$$

The full journal has positive weight, so equality at the minimum requires
$L=U$ on public records. This proves a unique optimum for these views
and this reference. Replacing the pole weights by uniform ones in both
processes gives a different optimum by the same proof. A3 with this
reference therefore supplies no independent reason for the geometric
weights. The argument covers neither arbitrary fragments of a journal
nor the distribution of hidden draws among identical public outcomes.
