# Could a change of address alone tell us the charge?

**On one prepared ten-holder pattern, yes, if the move is isolated.**
With the field and support conditions below, seeing even one new
occupied address in a short operation would force one weak product to
be electrically silent. The other then carries the full parent response.
The ordinary unbooked services form the pattern. No such later move
occurs in those services. The earlier examples of an exit use bookings.

[Source and selection](../../row_13/field_tags/DESIGN.md) ·
[Isolation test](../../row_13/field_tags/isolation/README.md) ·
[Verifier](verify.py) · [Exact counts](receipt.json)

## Scope and prior information

This is a retrospective calculation. The earlier release comparison,
the assigned charges, and exploratory enumeration of short gates are
known. Repeat the count without reading either weak label as a calibrated
electric response. Vary all three single responses symbolically and
compare with a quarter split at the original parent and colour gain.
Check two implementations of the cycle constraints and the actual
completed service and exchange terms. Keep the service order, detector,
graph and source selection separate from the rule being tested.

## Which readings would settle the question?

Use the [two ordinary openings](../../row_13/field_tags/README.md)
on the release 20261203-electric-seams-v1, Level 1, seed 2026120113,
manifest SHA-256
af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3.
The archive supplies the chart. Fresh simulated copies start with doubles
at 32 and 17, colour singles at 33, 35, 14, 15, 29 and 31, and vacancies
elsewhere. The only strict opportunities are 32–70 and 17–19. Each
opening produces both weak labels U and L in either order. All ten
holders are then occupied. The script checks both orders of service
and all sixteen terms per order. The exact colour names and their
correlations are irrelevant here.

Each holder records occupancy after both services and after **one**
operation. Observer 0 can collect the reports. Local record order suffices.
A new occupied site would establish the result under these conditions.

* The operation acts on one connected set of one, two or three enrolled
  edges. It preserves the inventory of each kind of stock across that
  set. It may superpose permutations, including entanglement with other
  systems. It has no other source of stocks or exterior electric current.
* It leaves every electric observable on the other edges untouched and
  **strongly commutes with the total Hamiltonian** of the c4–c5 field
  and any independent store. Fix the magnetic centre. Require local Gauss
  balance, or a common fixed residual, through the operation. Free
  field evolution can occur before or after. Equality of mean work alone
  does not qualify.
* The common colour response $c$ is nonzero, **or** the same six sites
  retain their colour stocks as a set. There is no need to identify
  which weak label moved. The weak responses $u,v$ relative to vacancy
  have nonzero sum $d$, the parent response, by strict service balance.
  For an absolutely balanced opening without other supplies,
  $6c+2d=0$ already guarantees $c\ne0$.

Then $u=0$ or $v=0$. With a calibrated parent the other response is $d$.
The [cut implication](../CHARGE_SECTOR.md) applies on the isolated
weak and vacancy sector with full exchanges and unit gain.

## The simplest test

Consider a joint operation on 32–35–34. Suppose 32 becomes empty,
34 becomes occupied and 35 retains a colour. After deleting those
two edges, the other 103 contacts still connect all 80 observers.
The stationary electric readings form a gradient. Isolation fixes it
on the untouched edges, so it is fixed everywhere. Its divergence
cannot change at 32 or 34. The weak product and vacancy therefore
have identical response. This argument also works on 70–32–35–34.

Why does isolation fix a stationary reading even in arbitrary radiation?
The operation must preserve every untouched electric observable and its
conjugates by the conserved Hamiltonian. In the [field decomposition](../../row_13/radiation_exchange/PROOF.md)
each such observable is a stationary gradient plus moving terms at a
finite set of nonzero frequencies. A finite linear combination of its
conjugates extracts the constant coefficient. The [isolation argument](../../row_13/field_tags/isolation/README.md)
uses Weyl operators for unbounded readings. This uses the conservation
identity, without assigning common elapsed time to the observers.

## Could the opening itself supply this move?

The same argument answers this on all three ordinary openings used by
the [distant receiver](../distant_moments/README.md). Delete 1–3,
10–11 and 25–66 together. All 80 observers stay connected. Deleting
32–70 alone on the other preparation also leaves a connected graph.

An isolated operation confined to those three contacts would have
to leave the stationary gradient fixed everywhere, and therefore
leave the charge of each former vacancy zero on every possible term.
But both weak labels occur at the same vacancy, with nonzero amplitude.
This would require **both** weak charges to vanish. It contradicts
a nonzero parent. The same holds for the single 32–70 opening.
Thus applying the later isolation premise to the complete strict write
itself would eliminate the observed parent even on the deployed
assignment. One cannot use the absence of a booking as evidence of
this strong form of isolation. A later move of just one product is a
different comparison.

## All short supports

Some deletions disconnect the graph. For each support touching the ten
holders, use the site's proposed charge change as the divergence of the
change in stationary gradient. Each support here is a tree. Deleting one
row of its signed incidence gives a square matrix of determinant ±1.
Its inverse fixes the changes on the tree, with every other edge fixed.

Insert each local inventory permutation. The resulting edge changes are
linear forms in $(c,u,v)$. Their sums around all cycles must vanish.
The script builds 26 independent cycles of the enrolled graph and checks
the same row space using the registered face boundaries. For each
permutation take the exact rational nullspace of those equations. A
coordinate zero on every basis vector is zero for **every real** solution.
The [record](receipt.json) lists these coordinates under “vanishing”.
For example “cu” means that both $c$ and $u$ would have to vanish.

| Edges | Supports | Local permutations per weak pattern | Changing occupancy |
| ---: | ---: | ---: | ---: |
| 1 | 16 | 32 | 6 |
| 2 | 33 | 198 | 76 |
| 3 | 77 | 1,848 | 1,024 |

Among **4,424** occupancy changes over all four patterns, each forces
at least one of $c,u,v$ to vanish. Whenever the six colour sites are
retained, $u$ or $v$ must vanish regardless of $c$. These are counts of
permutations, including duplicates of the same assignment. A coherent
gate producing any new occupied site must have at least one such nonzero
matrix element. Interference cannot restore a forbidden matrix element.

Whenever one of those 4,424 occupancy changes passes the gradient
test, **every site's charge stays fixed**, even if $c=0$. Let $A$
map $(c,u,v)$ to the vector of changes in site charges and $B$ map it
to the cycle sums computed from those changes. Then
$\ker A\subseteq\ker B$. The verifier checks equal ranks over the rationals for every
permutation that changes occupancy. Thus the two kernels agree over
the reals. Each newly occupied site must receive a stock with the
vacancy's response. The claim concerns one operation on the stated
short supports and patterns.

For $c=1,d=-3$, no one-edge move passes. A two-edge move passes with
the silent member at 32. A three-edge move suffices with that member
at 70. The net transposition with 34 restores the intermediate stocks.
On equal-charge endpoints it can act as a single reversible conditional
exchange which leaves the entire field unchanged. This establishes
availability in the enlarged class of operations. It supplies no trigger.

## Why the current records leave the premise open

1. The [registered repair](../../../electric.py) is the identity on
   every subsequent occupied or vacant contact here. The free field
   update moves no stock. The [earlier exits](../../row_13/field_tags/isolation/README.md)
   use **booked** exchanges. With U at 32 the three individual bookings
   on 32–35–34 give signed changes $+1,0,-1$ in the registered units.
   Their net change vanishes on each edge. This is a statement about
   the complete word. The separate bookings can require work.
2. Keep $c=1,d=-3$ and set $u=-3/4,v=-9/4$. Both openings, the initial
   absolute balance, all sites and the colour comparisons survive.
   On 32–35–34 the same bookings give $+7/4,+3/4,-1$ and move the
   same stock. The net change is $+3/4$ on **each** directed edge.
   This cannot be the isolated gate. The final occupancy by itself
   would be ambiguous if the controller could drive the operation.
3. The [earlier protection test](../../row_13/field_tags/isolation/README.md)
   allows simultaneous operations on disjoint edges, preserving local
   inventories on each edge. For either writer, pair charge totals fix
   the unordered numerical charges. In each pattern precisely 584
   nonempty matchings have to be checked for changes in charge. Only
   17–19 passes the gradient test. Its price magnitude is $1/2$ for
   the whole writer and $1/4$ for quarters, from the difference of
   squared leaf charges divided by 18. Neither nonzero rational price
   can be paid by radiation alone under the [spectrum theorem](../../row_13/radiation_exchange/PROOF.md).
   Even a store-assisted change there only permutes two singles.
   The disjoint protection result therefore admits quarters as well.

The power to distinguish the two writers comes from certifying the
isolated operation independently. Computing that certificate using an
already silent weak label would supply the answer. No such independent
occurrence has been established on this preparation.

## Replay

From the research root with the model dependencies, omit the archive flag
to use just the checked local sphere.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_01.short_exits
d=model/candidate_laws/reciprocal_seam/openwave/row_01/short_exits
.venv/bin/python -B -m "$m.verify" --archive | cmp - "$d/receipt.json"
~~~
