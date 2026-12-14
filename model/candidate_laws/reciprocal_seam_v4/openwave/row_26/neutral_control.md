# What can distinguish a neutral single from a vacancy?

A reader of every charge, electric link and exchange sign can miss **all**
the neutral singles of a group at once. The same instruments detect the
sharp removal of **any proper nonempty subset** of them on fresh copies,
with at most two booked exchanges per trial. This distinction matters
before using a measured price as the source of gravity.

## Which copies

The [Collider group census](https://github.com/muellerberndt/large-defect-collider/tree/40be830/science/collective)
records primary settlement at Level 202, radius 13,952, shot zero, seed
2026120202, release `20261203-electric-seams-v1`, campaign `20261213-v4-r13952-01`.
The [receipt](neutral_control.json) pins the run manifest, group index
and patterns by SHA-256. A and C mean final charge −3 in thirds, B and D
mean zero. Every strict pair is AD or BC in either order. From
[the strict write](../../../reciprocal_seam/electric.py), both homes
now hold singles, one lower L (5) and one upper U (4). The zero in B
or D is therefore U. Vacancy V (0) is a **new preparation**. Each
group of n repairs still has charge −3n in thirds.

| Catalogue scope | Groups | Groups with a U–U bridge | U–U bridges | U sites |
|---|---:|---:|---:|---:|
| All 15,979 patterns, by multiplicity | 139,530 | 68,137 | 76,996 | 442,715 |
| Closed trees | 134,809 | 64,506 | 72,936 | 426,536 |

Only the second row is used for complete group predictions. The first
includes 23 open trees and 4,698 groups with cycles. The latter lie
outside the [registered tree release](../../SPEC.md). Closed means
complete for the catalogue test. In a follow-up we must **hold**
exterior contacts fixed. We supply the copies, aligned release counts,
enrolment, clock horizon and terminal comparison banks. The archive
reports neither this motion nor any substitute stocks. No claim is made
that archival bookings can be changed retroactively.

## A sufficient test, and the exact blind subspace

At fixed exterior, swapping U and V throughout the guide commutes with
every charge and field projection and with each booked exchange
`S_e`. Indeed `q(U)=q(V)=0` and the field update adds only a charge
difference. Thus it commutes with every active generator
`Σ E_e²/108 + (π/4) Σ_{e in M} (I−S_e)`, every release step
in any common calendar and every exchange-sign projector. Products of
these operators give identical outcome probabilities on the two
preparations, including adaptive tests using only those instruments.
This covers the associated field and exchange work comparisons. It
excludes a load reading, an external stock reference, the preparation
history and operations that single out U.

On a fresh sharp charge layout, choose a quiet bridge uniformly. At
either end where L is exposed, book a full swap along that strict
pair, paying the corresponding electric update. The two zero-charge
slots now face each other. Read the odd sign `(I−S_e)/2` there on
this test copy. These are supplied calibration operations on prepared
links, separate from an uninterrupted release. On equal sharp labels
the probability is zero. On UV or VU it is 1/2, giving an extra
π/4 in the active exchange mean, in radians per matched count.
The electric term is the same across these controls. The repair graph
is connected, so a proper partial removal crosses at least one of its
n−1 bridges. The mean odd probability is at least `1/[2(n−1)] ≥ 1/14`.
Separate bridge rates determine the sharp assignment up to the global
interchange. For one removed U, the nearest other U is one, two or
three edges away for 138,555, 212,897 and 75,084 closed-tree sites
respectively.

For coherent inputs at that same sharp charge layout this test has an
exact limit. Conjugating the odd projector back by the booked swaps
tests a transposition of the two original neutral slots. Zero probability
on each bridge puts the support of the preparation in the common +1
space, since each odd projection is positive. These transpositions
generate all permutations on the neutral slots. Thus the neutral
register must be totally symmetric. Conversely, at fixed vacancy count
replace each all-U layout by the equal normalized sum over all ways to
place those vacancies among its zero-charge slots. Distinct charge
layouts remain orthogonal. Every exchange bijects the corresponding
placements, with the very same field update. This embedding therefore
intertwines all the above instruments. Even a single coherently
delocalized vacancy can be invisible. A classical mixture of sharp
single deletions retains the positive lower bound.

A known V held outside the substitution breaks the ambiguity. Supply
an isolated equal-charge test link to that reference. UV versus VV
gives odd probability 1/2 versus zero. At any common initial flux the
reference holds U with probability 1/2 after one visit and one after
two on UV, zero throughout on VV. This last reading uses a load
detector. A sharp charge or flux check on that link alone cannot do it.

## One direct charge check without a sign reader

Group 4085446856 has topology 2, pattern 292, CBCCBB and bridge bits
1111. Number its holders 0 through 5 by the six archive rows in the
receipt. Give fresh copies strict links 01, 24, 35 then bridges 02,
45. Each layer is disjoint and the bits put each bridge after its
adjacent repairs. The bits supply no duration. Use strict writes from
zero incident field in the indicated charge outcome, or prepare that
sharp layout directly. Starting fields are −3, −3, −3, 0, 0 in the
listed orientations. Hold the same exterior account on every control.
No zero divergence is assumed. Fresh copies test the 45 sign at release or run three uninterrupted
matched counts (strict layer, bridge layer, strict layer).

| Preparation | Odd at release | Holder 4 reports L at count 3 | Mean field 2→4 in thirds |
|---|---:|---:|---:|
| Intact, all U replaced, or symmetric single deletion | 0 | .625736646 | −1.122790061 |
| Sharp deletion at 4 | .5 | .655018284 | −1.034945149 |

The 2→4 field follows the net charge change on the 0,1,2 side
of that cut. Holder 4 alone suffices for the comparison. One copy need not identify the preparation. The
numerical charge gap exceeds .029 per attempt. The exact blind
subspace follows from the operator argument independently of rounding.

This establishes what the price instruments can resolve. An assignment
of a different gravitational or rest source to the invisible stocks
needs a further calibrated reading or a theorem fixing that source.
No rest mass, binding, or gravitational acceleration follows here.

From RER, with LDC at the pinned revision, reproduce with

```sh
d=model/candidate_laws/reciprocal_seam_v4/openwave/row_26
python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.neutral_control \
  "$LDC/docs/LSS/data/reciprocal_seam_v4" | diff - "$d/neutral_control.json"
python -B -m pytest -q "$d/test_neutral_control.py"
```

The first command checks the inputs including all 18 group page
digests, recounts every pattern and runs the example. The tests
need only RER and include the full six-holder intertwining check.
