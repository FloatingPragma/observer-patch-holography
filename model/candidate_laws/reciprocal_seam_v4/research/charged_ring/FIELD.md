# How do the holders close a charged path?

Holders 0 through 11 form the rim. Each has a neighbour 27 through
38. These neighbours carry the colour donors. Neighbours 27 and 28
share parent 12, the next pair share 13, and so on through 17.
Parents three apart share a centre, one of 18, 19, 20. Each centre
has a side chain of length two. All 39 holders have at most three
gateways. The [wiring](wiring.py) specifies all 48 orientations.

## What changes on a cycle?

Let D take outward differences, with +1 at a cable's first end and
−1 at its second. The ordinary current of a comparison is a vector j
on that cable. Set P = D⁺D with the Moore–Penrose inverse. The
alternative comparison changes all electric records by Pj. It acts
as a translation on the incoming records. Reversal subtracts Pj.
Both ends of every cable give opposite readings. D Pj = D j, so
the change of outward flux equals the change of charge at every
holder. Any initial circulation remains present.

The kernel of D consists of circulations. Orthogonality to that
kernel and the required outward change determine Pj uniquely. A tree
has no kernel. On a loop this construction differs from a bare kick
that also excites transverse modes. The [parent calculation](../../../reciprocal_seam/openwave/row_02/dressed_charge/RELEASE.md)
retains such a kick. Its field dynamics do not transfer to this test.

For any booked order of comparisons with total charge change q,
zero initial readings give F = D⁺q. One position therefore specifies
every cable. The instrument keeps the fields coherent with the
positions. A permanent external copy of the position or the field
during release would dephase this experiment.

### What would the other exchange cost?

A bare circuit of one lower adds three thirds to every forward rim
cable. The field square bill increases by 108 plus six times the sum
of the incoming rim readings. This is one phase unit at zero incoming
circulation. With bare preparation the incoming sum can differ from
zero. Both tests retain the field after the circuit and check reversal.

One can decompose the correction into the measured cycles. For a
cycle basis C the extra current is −C(CᵀC)⁻¹Cᵀj. The
[independent test](test_wiring.py) constructs those cycles and checks
the entire matrix in rational arithmetic. A bare single move followed
by that correction on a longitudinal input temporarily costs an extra
9(1−Pᵢᵢ)/108. On the two rim edge classes this is 41/1620 and 11/648.
The alternative uses one joint translation. It supplies no local
controller that performs this operation at zero cost. In particular
the nonintegral changes on several cables are an extra capability.

## Which stocks supply the charge?

Each track starts with a double at 18, a colour at each of the twelve
donor holders and vacancies elsewhere. Keep all four outcomes of the
strict comparison at 18 and 21. Park the upper at 21 and the lower
at 18, ordering by a full swap if necessary. Send six colours to
19, 20, 22, 23, 25 and 26. A delivery swaps along a shortest path
then retraces all but its final edge. Intermediate stocks return.
The mobile lower can occupy any rim site or store 18 or 24. These
bookings include all intermediate electric squares in the journal.

With a lower on the rim, the three centre branches each contribute
three positive units of outward change after accounting for the
retained upper. The six donor departures and the lower contribute
−6 and −3. The clock uses one phase unit per 108 electric squares,
including all parked cables.

## Can one starting inventory select the alternating pattern?

The controller prices each placement by summing the field squares
at all twelve sharp stops, with exchange disabled. Prepare each trial
from the same starting inventory, or reverse its deliveries before
another trial. Compare placements that interchange one adjacent pair
of selected and unselected donors, or three consecutive disjoint
such pairs. Accept any strictly lower bill. This is an apparatus
criterion independent of the moving frequencies. One stop alone
does not give the same criterion.

The [enumeration](selection.py) uses the grounded inverse Laplacian
and an integer accumulator for all 924 placements. Two placements
minimize the sum, the peak and the range separately. The minimum
sum is 2306/5 electric squares. Single swaps have eight stopping
points. Adding two consecutive swaps retains all eight. Allowing
one or three leaves only the alternating choices. Even the longest
strict descent takes at most thirteen improvements. This counts
accepted changes, excluding trial preparations and their reversal.
The controller communicates one selected placement to all copies.

The replay starts with departures 0 through 5. At each step the
grounded calculation ranks the allowed trials. The first strict
collar bit breaks ties by reversing the address order. One complete
rim circuit reads the bill of each accepted placement. All four
openings reach the minimum in seven changes. The measured sum drops
from 2506/5 to 2306/5. Two outcomes lead to each orientation.

### Why does the minimum persist with more pairs?

Use an even rim of size N. Retain one donor holder per rim site and
join adjacent pairs to common parents. Assume equal mean potential
at the donors for the source averaged over stops and uniformly
spread donor departures. Require equal unpolarized self prices on
the rim for the spectral comparison. These hypotheses hold here.
After removing the constant prices on the side chains, shifts by two
and reflection through a pair exchange the rim positions transitively.
The same reasoning applies to N = 12 times a power of two if each
layer above the pairs joins opposite parents until three centres
remain. Supply equal centre totals of 1+N/6, with room on the side
chains for the required colours. This is a finite implication for
such connections. The exhaustive descent test covers N = 12.

Write δ for the departure changes relative to the uniform mean.
Each is ±1/2 and their sum is zero. The cross term with the averaged
source vanishes by equal potential. For any flow f of divergence δ
on the donors and zero elsewhere, test against potentials v of
5δ/9 on the donors, δ/9 on the rim and zero elsewhere. Completing
the square gives

    ‖f‖² ≥ 2 δ·v_donor − ‖Dᵀv‖²
          = (5/9) ‖δ‖² + (1/81) Σⱼ (δⱼ+δⱼ₊₁)².

The two spoke drops are 4δ/9 and 5δ/9. The rim differences account
for the last term by the [neighbour identity](Reading.lean). Equality
at the lowest possible value requires alternating signs. Then the
potential itself solves D Dᵀv = δ extended by zero. The parent
contributions cancel pairwise. The rim potential is ±1/18.
Moving a lower of charge −3 changes the cross term by −6 times
that potential. Division by 108 gives the alternating offsets
±1/324. No frequency enters the placement or this derivation.

### Which choices change the answer?

Connecting opposite donor holders to the same parent gives twelve
minima, all nonalternating. Forcing the alternating pattern in this
control gives offset 1/204. Removing the donor holders and putting
six initial colours on the rim gives 1/156. The second comparison
changes the initial inventory between placements. Its fourteen
single-swap stopping points do not describe motion on a common source.
Neither control supports a universal charged mass.
