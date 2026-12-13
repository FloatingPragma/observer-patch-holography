# Can the observers subtract an unknown background?

**Yes, if they can compare two loads in the same charge sector of the
reference.** On 112–115–113 the [two single stocks](README.md) and an
all-vacant copy would suffice. The recorded operations never connect
those loads. Even an arbitrary number of comparisons at the original
total load leaves the whole and quarter assignments tied on this test.

## Which two premises matter?

Let observer $i$ record the sum $F_i$ of outward readings. Write $q_i$
for the response of its data stock, $b_i$ for all spectator charges,
including held references and apparatus, and $r_i=F_i-q_i-b_i$ for
its residual. Distinguish two hypotheses.

1. **The residual is fixed** through the comparison. Keeping the sum
   $r=\sum_i r_i$ fixed suffices on a complete component. The
   [electric rule](../../../SPEC.md#electric-seams) preserves each
   residual during ordinary services and full exchanges. Separate
   preparations need an independent check.
2. **The total spectator charge is the same** on the compared
   alternatives. Its value can be unknown and nonzero. Equal names,
   identical apparatus settings or agreement of local averages do
   not establish this hypothesis.

The outward readings cancel in opposite pairs. Thus the data total
$M=\sum_i q_i$ equals $-r-\sum_i b_i$. Subtracting the two preparations
gives $\Delta M=0$. Compare an all-vacant copy with a copy having
two occupied leaves, vacancy at 115, and the **plus** result of the
[family comparison](README.md#how-115-can-read-one-bit). This gives
$x+y=0$ on the latter. Two colours cannot cancel if $c\ne0$. Different
weak labels cannot cancel if the double reads $d=u+v\ne0$. The two
leaves must then carry the same zero weak response. Its partner carries
$d$. This implication needs neither an absolute zero residual nor a
colour ratio. The hypotheses must hold on the plus result itself.

On just one run each leaf can instead send its stock into 115, compare
its outward reading before and after, then undo the exchange before
the other visit. Each vacated leaf subtracts its own background. A
vanishing sum of the two differences would do the same job. Here the
[swap](../../../electric.py#L57) directly uses the assigned responses.
The [original records](records.json) have no such booking.

## What if the references are correlated?

Suppose all spectator charge is represented by one self-adjoint
operator $B$ on a common finite reference space. The comparison uses
one fixed $r$. Condition on a sharp material word $w$ and let $\rho_w$
be the resulting reference density. Exact sector balance places its
support in the eigenspace of $B$ with eigenvalue $-r-M(w)$.

If $\operatorname{tr}(\rho_w\rho_z)>0$, the supports are not orthogonal.
Distinct eigenvalues of $B$ have orthogonal eigenspaces. Hence one
positive overlap forces $M(w)=M(z)$. The same argument works for an
all-vacant reference and a conditional plus mixture. Tracing out the
orthogonal stock labels leaves a positive sum of reference densities,
so a positive overlap must come from at least one supported word.
On independent copies the expectation of swapping the two reference
registers equals this trace. Such a measurement would have to cover
the charge-carrying references. Overlap after discarding an unknown
charged factor does not suffice.

Conversely, join every pair with positive overlap. If $M$ is constant
on each connected group, take the span of the reference supports in
that group. Different groups have orthogonal spans. Assign $B$ the
constant $-r-M$ on each span and extend it on the unused space. This
solves the **total** constraint for an otherwise unknown operator.
Additional local constraints or a calibrated spectrum may forbid that
choice. Orthogonal reference records alone say nothing about equality
of their charges.

## Exact boundary on three sites

The following is a test of which *equalities* could select the installed
response. Hold the sharp material labels fixed. Let $N$ count total
load, $C$ count colour singles and $K$ count lower singles plus doubles.
In the installed orientation the data total is $M_0=C-3K$. The general
additive response, in the same vacancy convention, gives

$$ M=cC+u(N-C-K)+vK. $$

On three sites $M_0$ identifies $C$ and $K$. For $C=0,1,2$ the residue
modulo three gives $C$. The exceptional $C=3$ requires all three sites
to be colour and gives 3. Every other word gives at most 2. Once $C$
is known, $K=(C-M_0)/3$. Thus on **every pair that agrees under the
installed response**,

$$ \Delta M=u\,\Delta N. $$

At fixed load all such equalities survive **every** real assignment
$c,u,v$. Even the converse holds there for quarters. At
$(c,u,v)=(1,-3/4,-9/4)$ we have $4M=7C-3N-6K$. Equal totals at fixed
load require $6\mid\Delta C$, so $\Delta C=\Delta K=0$.
At different loads a single required equality compatible with the
installed labels forces $u=0$. Interchanging the weak names exchanges
the conclusion. This argument uses the installed values to classify
candidate comparisons, without deriving those values.

Three sites matter. On four, three colours and a lower have the same
installed total as four uppers. Both loads are four. Their quarter
totals differ by $15/4$. On the three-owner path the
[registered transitions](../../experiments/charge_identifiability/README.md)
preserve total load. Even the strict service elsewhere replaces two
units by two. For the two singles a local compensator example is a
reference at each leaf with charges $a_i-q_j$ on reference letter
$j$ paired with stock $j$. Then each initial local total is $a_i$
for every assignment. Keep the references fixed through all swaps.
This is a different allowed calibration for each candidate, as in the
[held-reference test](../../experiments/held_reference_class/README.md).

## Bounded check

The [independent test](test_reference.py) uses the path and original
occupancy from the Level 2 [receipt](records.json). This is a
retrospective calculation. Among all $7^3$ material words, 6,961
ordered pairs agree on both installed total and load, and 8,656 agree
on the installed total at different loads. The test checks the
coefficient identity, the quarter converse, a shared and a discarded
reference, the four-site failure and the restored local spectator
example. No new archive readings enter.

~~~sh
.venv/bin/python -B -m pytest -p no:cacheprovider -q model/candidate_laws/reciprocal_seam/openwave/row_01/home_balance/test_reference.py
~~~
