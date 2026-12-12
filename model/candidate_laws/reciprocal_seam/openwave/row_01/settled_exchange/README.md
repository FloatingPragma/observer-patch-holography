# What charge moves between two repaired patches?

**One whole step or zero.** On a complete Level 1 sphere, the two patches
each began with a double and a vacancy. Both repaired. A later exchange
moved a positive step in four branches, a negative step in four and zero
in eight. The observers measured the step independently inside each patch.
They used every branch and no product label to choose the exchange.

The step is the difference between the two single-stock responses.
Its quantization on specified material comparisons survives changes in
the electric rule. Identifying that step with the charge of the original
double requires an additional fact. [Exact scope and converse](INVENTORY.md)
· [Lean](Inventory.lean) · [Design](DESIGN.md) · [Replay](replay.py) ·
[Readings](readings.json) · [Independent Collider check](crosscheck.mjs)

## What the stations did

Release 20261203-electric-seams-v1, Level 1 manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The enrolled graph has 80 owners and 105 contacts. At rank 8, stations
25 and 66 recorded the strict service 18 and 24. At rank 36, stations 1
and 3 did the same. In between, 1 and 25 recorded an ordinary quiet repair
at rank 9. Ranks order appointments and supply no elapsed time.
**The exchange between 1 and 25 is a fresh booking after all repairs.**
There was no such transfer at rank 9.

Use the archived chart and ordering on fresh preparations. Put doubles at
1 and 25, colour triples at (0,18,16) and (27,28,67), vacancies elsewhere.
Balance the two doubles with the triples along shortest tree paths. Keep
free field propagation parked. The only double–vacancy neighbours are
the indicated two contacts. At all 105 services apply the material repair
and its signed electric update. Each strict service has two product orders
and two coins. Retain all sixteen branches with equal weight. A sharp
boundary report is the sum over outgoing links at that stage.

On calibration copies exchange the two products inside each patch and
reverse. Each calibration gives a magnitude of 3 in raw thirds. At the
test exchange the two outward changes on 1–25 are opposite. The patch
boundaries confirm the changes without using the individual product
labels. Reversing restores all 80 holdings and all 105 link values.

| Change at patch (1,3) | At (25,66) | Final absolute patch sums | Branches |
|---:|---:|---|---:|
| −3 | +3 | −6, 0 | 4 |
| 0 | 0 | −3, −3 | 8 |
| +3 | −3 | 0, −6 | 4 |

Only the counts of the joint branches have this meaning. The table
does not estimate an event rate from repeated archive entries.

## What makes the step indivisible

Call the two single readings $u,l$ and the step $g=l-u$. Once every stock
in a patch is a weak single, a change relative to *any* sharp weak-single
record on that patch is $g$ times the change in the number of lower
readings. That count is an integer. Every later quiet repair and full
exchange within this material preserves the conclusion term by term.
Compare all 16 cuts and six distinct permutations on each branch, giving
1,536 checks. Equal marginal averages of the two cuts can conceal a
whole step changing sides. They cannot give two sharp halves on one branch.

A stronger condition lets other material move. Write $C$ for the number of
colour stocks and $W$ for weak load, counting a double twice. Six times
the mean generator of the twelve material ports gives $2C-3W$. The
[calculation](replay.py) evaluates the matrices, with the weak determinant
on the double. Its numerical check to $10^{-12}$ uses no electric weights.
The index at each stop is inferred from sharp inventory. This is a
computed calibration, with no port readings attributed to the archive.

For common colour response $c$ with $3c+u+l=0$ and $g$ nonzero,
**preserving that index on a cut is necessary and sufficient to exclude
a half step there for every such response rule**. If the index changes,
a different allowed arithmetic assignment gives a half step. This
quantifier concerns the family of rules. [Proof and hypotheses](INVENTORY.md)
Holding both inventories fixed suffices even without the trace equation.

* Exchange the three colours at 18, 0 and 16 for a double and two
  vacancies. That region records −4, −5 and −6 cumulatively in raw thirds.
  Its material index changes by −8, −10 and −12. At the first two stops
  the steps are fractional. A transported colour matters.
* Send the same colours and the double out of a common region to vacancies.
  Their changes in $C,W$ are −3, −2. Both the index change and the net
  electric reading vanish. [Another test with mobile colours](../contrast_routing/WALKS.md)
  resolves two equal *relative* halves for a changed response.

## What it does not establish

On a comparison with equal single readings in both slots, a parked double
and vacancy can give two equal half steps if $l=-u$. Their parent is then
zero. That is a different rule. On the deployed rule the two raw changes
against two uppers are −3 and zero even before repair. Subtracting half
the measured parent per load gives −3/2 and −3/2 before repair and the
same raw readings after the loads agree. These halves belong to the
adjusted record. They are not measured half electric charges.

At the quarter split the parent stays −3 while the step drops to 3/2 in
magnitude. Equal shares give zero step. In general the step and the parent
match in magnitude exactly when $ul=0$. The [two-exit test](../route_order/README.md)
checks this on the deployed rule. The [producer check](../catalogue_echo/PRODUCER.md)
shows why that rule still needs independent selection for full credit.

## Replay

From RER with the project environment and sibling Collider checkout, use

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/settled_exchange
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.settled_exchange.replay
python -B -m pytest -p no:cacheprovider -q "$p"
node "$p/crosscheck.mjs"
(cd Lean && lake env lean -j 2 -DwarningAsError=true "../$p/Inventory.lean")
~~~

Pass `--archive "$OBSERVATIONS"` to the replay to check both ends against
the original Level 1 rows. The stored schedule suffices for the other checks.
