# When do three preparations force whole charge?

**Two absolutely balanced preparations with 80 and 79 load units would
exclude a split into equal halves. A third would fix one product at zero
and its partner at the full parent charge.** The second statement requires
the first two preparations to contain the same positive number of colour
stocks and the third at least twice as many. Nobody needs to know a colour
charge, choose a neutral weak label, measure an interference fringe or set
a charge ratio. The implication applies to real charges of either sign.

The [catalogue](https://ldc.floatingpragma.ai/catalogue.html#memory)
identifies the opening pairs. Three existing experiments specify suitable
preparations. The experiments use the assigned charges to balance them.
The archived sphere has a different inventory. Establishing why the three
absolute balances are independently available is the remaining question.

[Design](DESIGN.md) · [Acquisition](measure.py) · [Counts and trials](receipt.json)
· [Checks](test_hosts.py) · [Lean on the three inventories](Hosts.lean)
· [Lean on the weaker doubling condition](Doubling.lean)

## Count before reading any charge

Use the complete Level 1 sphere of release `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The 80 owners and 105 enrolled contacts form one connected component.
The calendar is each owner's local sequence of preparation, service,
delivery and return. A rank resolves competing appointments. It measures
no elapsed time.

On separate preparations the owners report their home load and, for
singles, which of the colour and weak blocks the preparation occupies.
Observer 0 reconciles the signed link reports with the other end of each
contact. The table transcribes the *recipes*, with every remaining
single allowed to have **either** weak label. These are calculations on
the archived chart. The archive did not run the three preparations.

| Source of recipe | Doubles | Vacancies | Colour singles | Weak singles | Load |
| --- | ---: | ---: | ---: | ---: | ---: |
| A · [ordinary opening](../../row_23/free_response/README.md) | 1 | 1 | 3 | 75 | 80 |
| B · [visitor seat](../../row_23/incident_response/PROOF.md) | 1 | 2 | 3 | 74 | 79 |
| C · [three openings and colour visitor](../../row_23/price_spectrum/PROOF.md) | 3 | 3 | 9 | 65 | 80 |

Use one additive dictionary across the three. Write $u,v$ for the two
weak responses, $c$ for the common colour response, and $d=u+v≠0$ for
the double, all relative to vacancy. The relation on the double follows
from reciprocal changes on a strict double–vacancy service. One double
therefore counts once toward each weak label. This assumption can be
checked on the [material and electric columns](../substrate_repair/README.md).

**Absolute balance** means the sum of outward readings at each address
equals the material charge there, with no other source. Every internal
link cancels with its peer, so the total must vanish. Conversely, for
zero total the observers can assign opposite readings along a spanning
tree, routing each subtree sum toward its parent. An independent
least-squares solution on the graph checks this same feasibility. Neither
calibration can remove a nonzero total. Matching *changes* alone leaves
an arbitrary fixed residual per address.

## Why two loads exclude equal halves

Suppose both products read $d/2$. If the first two preparations contain
$i,j$ colour stocks, balance gives

$$
 i(c-d/2)=-80d/2,\qquad j(c-d/2)=-79d/2.
$$

This would require $79i=80j$. The numbers 79 and 80 have no common
factor above one. Neither preparation can be entirely colour because it
contains a double. Zero colour counts cannot balance a nonzero parent.
This argument needs no relation between the two colour counts.
[Lean `two_hosts_ne`](Hosts.lean) checks the exclusion.

## Why three loads fix the whole unit

Allow the first two loads to be $N,N-1$ with the same positive colour
count $p$. The third has load $N$ and $r≥2p$ colours. Let $x,y,z$
count the first weak label including its occurrence in every double.
Let $g=u-v$. The three balances are

$$
 pc+xg+(N-p)v=0,\quad pc+yg+(N-1-p)v=0,\quad
 rc+zg+(N-r)v=0.
$$

Subtract the first two. Then $v=kg$ for the integer $k=y-x$.
If $g=0$, both charges vanish, contrary to $d≠0$. Eliminate $c$ between
the first and third preparations to get

$$
 N(r-p)k=pz-rx.
$$

Because $0≤x≤N-p$ and $0≤z≤N-r$, the right side lies between
$-r(N-p)$ and $p(N-r)$. Division gives **$-2<k<1$**.
Only $k=-1$ or $k=0$ remains. The former gives $u=0$, the latter
$v=0$. The nonzero response is $d$. This is
[Lean `doubling`](Doubling.lean). The first two counts need an
integer difference. The third bound even permits a mean.

The detector does not choose which weak label is silent. For the
three written recipes, the full search over 76 × 75 × 66 = **376,200**
weak count triples finds 44 compatible triples. Each order permits
$m=0,…,21$ charged weak singles in A and B and $3m$ in C, giving
$c/d=-(m+1)/3$. Thus the weak unit follows even though the colour
amount is ambiguous. [Lean `general_hosts` and `attainable`](Hosts.lean)
check necessity and the sharp range for these recipes.

## Check the actual service and detector

In A, 1–3 is the only strict opening. In C the three openings fire at
ranks 8, 32 and 36. In B the visitor vacancy at 18 would take the double
from 1 at rank **35**, before the intended 1–3 appointment at **36**.
The [visitor experiment](../../row_23/incident_response/acquire.py#L60-L83)
commissions the 1–3 opening separately. Its result cannot be reported
as the outcome of running all the services on that preparation.

For a fresh separation control move the unused vacancy from 18 to 79.
The loads and colour count are unchanged. All 105 appointments now
produce just the intended 1–3 strict event. In a booked follow-up, keep
the field parked and transpose 1 and 79 along the nine-edge route
1–25–27–24–62–21–23–20–78–79, restoring the intermediate
stocks. The signed outward sums at **79 and 3** give $(0,-3)$ or
$(-3,0)$ in thirds with equal weights across the four signed terms.
Reversing the bookings restores every link and stock on each term.
On a separate copy without a stored order mark, the overlap with the
initial birth column after this reversal is one, so the c1 inverse
returns blank. The displacement is booked. This control does not
reproduce the visitor's price at 18.

The sharp weak products remain singles under further quiet service.
Whole exchanges permute them. At gain one the sum on a calibrated cut
equals its enclosed charge by cancellation of interior readings.
Consequently an isolated weak pair on vacancy, with no other stocks
crossing the cuts, gives only integer multiples of $d$ and cannot give
two separated half charges. The [cut test](../single_listener/README.md)
checks transfer and return on Level 202. A coloured stock crossing a
boundary changes what that instrument measures.

## What can fool the inference?

* **Only two of these recipes.** Each omission in the [receipt](receipt.json)
  admits a positive fractional split with a changed common colour charge.
  This is minimality among subsets of A, B and C with unrestricted real
  responses. Other assumptions could reduce the test.
* **Uncounted colours.** Keep the same loads, doubles and vacancies.
  Use $d=-3,c=1,u=-3/4,v=-9/4$ and respective colour counts
  36, 39 and 42. All three balance on the same graph and give the same
  strict appointments. The two product charges are different. The
  colour reports distinguish this alternative.
* **Only average balance.** With $(c,u,v,d)=(1,1,-4,-3)$ the mean
  numbers of upper singles 60, 59.2 and 52 work. No sharp inventory of
  B works. A single mean cannot stand for its constituent trials.
* **Unrecorded background.** The [control](test_hosts.py) supplies a
  compensating source at 0 and two halves. The local changes then agree
  everywhere, with a fixed extra term at 0.
* **Hidden occupancy.** Replace the upper single at 79 in each original
  recipe by vacancy. Under the deployed assignment no electric value at
  preparation or activation decision changes. Yet one load is gone.
  A material home check at 79 distinguishes the two cases. An electrical
  zero alone cannot certify occupancy.

### Finite accuracy

Normalize by $|d|$. For equal halves, minimizing the larger absolute
residual in A and B over the common colour response gives
$|80j-79i|/(2(i+j))$ when $i+j>0$. With at least one double per
preparation this is at least **1/155**, attained at $i=78,j=77$.
With neither colour present the maximum is 40.

For the specified colour counts, let $X,Y,Z$ be the three vectors of
numbers of first weak, second weak and colour contributions including
doubles. Set $d=1$. As $u,c$ vary, the three residuals describe a plane
with offset given by the second column and spanning directions given
by the first minus second column and the third column. For a normal $n$
the least possible maximum absolute residual is the absolute offset
projected on $n$ divided by $\sum_i|n_i|$. The cube reaches that plane
first at the corresponding signed vertex. Enumeration gives a minimum
of **1/322** over incompatible count triples. Below that per-preparation
error only the 44 count triples remain. For those triples subtraction
of the first two balances bounds the smaller absolute response by
twice the error. This yields a bound at finite precision. The exact
integer conclusion uses exact balance.

## Where the premises entered

The [free response code](../../row_23/free_response/study.py#L73-L85)
uses the supplied impulse directly. It does not count the other 75 weak
singles. The [visitor preparation](../../row_23/incident_response/acquire.py#L75-L82)
writes three positive and one negative charge into an otherwise zero
array. The [three-opening producer](../../row_23/price_spectrum/acquire.py#L55-L65)
uses the assigned visitor charge to select the balancing count.
The other experiments motivated different apparatus. The balancing
preparations use the very assignment at issue.

The primary archive itself has load 80, 32 colour singles and 12 doubles.
The total is **−46 thirds**, before and after repair. It supplies
[relative changes](../../../SPEC.md#electric-seams). It cannot certify
these absolute preparations. The [native count audit](../../row_12/closed_components/README.md)
finds no closed change of total load or colour count. Reordering the
primary schedule or adding exchanges cannot reach all three from one
closed preparation.

An independent construction that obliges the same compensated system
to admit the three inventory classes, or independent observations of
their absolute calibration and material occupancies, would discharge
this premise. Merely setting the charges and building the balanced
arrays in software puts the answer into the preparation.
[Assessment](../REVIEW_20261213.md)

## Replay

Run from the research root. Omit `--archive` for the bundled sphere only.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/closed_hosts
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.closed_hosts.measure --archive | cmp - "$p/receipt.json"
.venv/bin/python -B -m pytest -q "$p"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$p/Hosts.lean" && lake env lean -j2 -DwarningAsError=true "../$p/Doubling.lean")
~~~
