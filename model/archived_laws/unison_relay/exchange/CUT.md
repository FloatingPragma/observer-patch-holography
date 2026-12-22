# Can one pairwise cut count the information in these signals?

**The smallest possible worst error is 0.212269 bits.** This tests a
specific classical entropy of the 48 controlled preparations. It leaves
the entropy of quantum measurements and the physical area open.

[Cao, Carroll and Michalakis, §III](https://arxiv.org/pdf/1606.08444#page=10)
study factorized quantum systems in which weighted edges between factors
can account for the entanglement entropy of each region. Their paper also
explains the importance of information in larger regions when this
condition fails. [Cao and Carroll, §III](https://arxiv.org/pdf/1712.02803#page=10)
consider how changes in the areas of many cuts might constrain a spatial
metric. We can first ask which information in the actual readings can
even be written as a sum across a cut.

[Preparation](BEARING_PLAN.md) · [Deliveries](bearing.npz) ·
[Receipts](bearing_receipts.json) · [Reader](cut.py) · [Table](cut.json) ·
[Tests](test_cut.py)

## 1 · Which observations distinguish two preparations?

Use the 48 common-error runs of the L0 bearing sweep, all settled by
[Relay](../law.py). This is a retrospective comparison. Give each signed
impulse equal weight. These are coupled interventions in separate runs.
A single observer does not see 48 experiments in one history.

## 2a · What can receiver 14 compare?

Each home uses $\pi/(6\ln 3)$ per active write. Restrict its delivered
history to four disjoint sets of meter channels, counting a copied
reading once. A contains 14's imaginary triplet and doublet traces at
corners 3, 8 and 9, outward closes on writes 2–25 and corresponding next
opening averages on 3–26. B, C and D contain the two imaginary traces on
writes 2–25 at corners 6, 4 and 1 from neighbors 13, 10 and 19 respectively.
Match readings by corner and origin write. All twenty receivers agree
on the active reports within each run.

For each union, two settings are equivalent if the largest absolute
difference on the selected channels is at most $10^{-8}$. The reader
checks transitivity. Within-class differences are below $2\times10^{-14}$
and between-class separations exceed 0.21. The shared errors make this
precision possible. The [independent trials](bearing.json) quantify
how well the reader can distinguish individual noisy histories.

Let $H(S)$ be the Shannon entropy in bits of the equivalence class
reported by the union $S$. A class of size $n$ receives probability
$n/48$. This entropy depends on the preparation weights and channel
selection. It counts distinguishable signals on the sweep.

| Union | Classes | Class sizes with multiplicities | Bits |
|---|---:|---|---:|
| A | 42 | 36 singles, 6 pairs | 5.334963 |
| B, C or D | 7 | 4 of size 5, 2 of size 6, 1 of size 16 | 2.637919 |
| AB, AC or AD | 46 | 44 singles, 2 pairs | 5.501629 |
| BC, BD or CD | 25 | 4 singles, 20 pairs, 1 of size 4 | 4.584963 |
| Any triple or all four | 48 | 48 singles | 5.584963 |

## 2b · What does a pairwise area rule predict?

Test a common graph on A, B, C, D and a fixed outside O. For every
union $S$ let $F(S)$ sum the weights of edges with exactly one end
in $S$. Edges to O allow additive local terms. For three disjoint
regions $X,Y,Z$ every edge cancels in

$$
I_3=F(X)+F(Y)+F(Z)-F(XY)-F(XZ)-F(YZ)+F(XYZ).
$$

Replacing $F$ by $H$ gives $+0.607541$ bits for ABC and $-0.256169$
for BCD. All six ways of merging two whole blocks into one and keeping
the other two separate also give nonzero values. Altering the measured
channels or combining them into fewer than three regions changes the
question.

A stronger consistency check uses

$$
W=F(A)+F(BC)+F(BD)+F(CD)-F(ABC)-F(ABD)-F(ACD)
-2F(BCD)+2F(ABCD).
$$

Again every edge cancels. Write $L=\log_2 48$. The measurements give
$W(H)=L-13/4$. By the triangle inequality at least one of the 15
errors must reach $e=(L-13/4)/11$. Even signed edge weights obey
this lower bound.

**Positive control.** Choose $u=(H(A)+e)/6$,
$b=(L+e)/3-u$ and $v=(H(BC)-e)/2-b-u$. Assign $u$ on each edge
from A to B, C or D, $v$ within BCD, $b$ from each of B, C and D to O
and $3u-2e$ on AO. All weights are positive. Substitution gives zero
for both identities, with worst difference from the measured table
equal to $e$. The tests also minimize that error independently by
linear programming. This graph demonstrates the sharp bound and has
no role in the repair.

This leaves open other observables, partitions, higher-order terms,
and cuts that optimize over extra hidden regions. A claim about
entanglement needs an identified quantum algebra and a corresponding
entropy measurement. A claim about gravity also needs independent
physical area, volume and source comparisons on the same preparation.

From the repository root with the [Relay environment](../README.md),
run the following reader on the sealed archives.

~~~sh
python -B -m model.candidate_laws.unison_relay.exchange.cut
~~~
