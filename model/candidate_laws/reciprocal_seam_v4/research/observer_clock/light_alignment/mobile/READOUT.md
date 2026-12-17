# What does the register pay?

[Experiment](README.md) · [Local comparisons](purchases.py) ·
[Price proof](FIELD.md) · [Checks](test_mobile.py)

## How are the inputs obtained?

Use fresh preparations and the [positive register](../joint_price/SUPPLY.md)
on the Level 4 chart of the experiment. Keep the matched counts,
continuous credit, ideal collective energy comparison and source
access at the named links. Controllers can transport a label
coherently. They do not measure where it is during a mobile
release. This calculation includes the static controller in the
energy and treats the provision of fresh registers, phase
references, clock matching, flags and resets as external.

The two roles of a held comparison are different.

* For each of the 6787 active links, load an opposite pair
  from blank on that link. Measure the minimum Bₑ with both
  ends held. This calibrates the field price used in the
  [motion bound](FIELD.md).
* Park the opposite charge at 12 or 18. Load the selected
  pair on the first link and move only the other charge,
  one full transfer at a time. Use shortest paths in link
  count, visiting neighbours in increasing order for ties.
  Obtain a minimum at each step. The accumulated receipts
  give an interval [aᵢ,bᵢ] for every held price Vᵢ.
  A receipt for a single step can be a refund.

Each step changes the displaced vacuum by αₑ. Its squared
overlap with the new vacuum is at least

    p = exp(−1/(12 sin(1/20))) > .18.

This follows from the [field representation](FIELD.md),
since the projection of a unit link has squared norm at
most one. Keep the whole internal degeneracy in the new
ground projection. Distinct excited prices are at least
1/20 higher. The extra full turns considered in the
[earlier comparison](../interchange/EXTRA_TURNS.md)
preserve the vacuum and this lower gap.

## Which instrument settings enter?

The simulation supplies settings using upper and lower
static witnesses. The solver proposes a gradient and a
feasible field by projecting a unit signed route. Round
the proposed potentials and circulation coefficients to
multiples of 2⁻²³. Check the divergence and compute the
[minimum bounds](../pair_source/FIELD.md) in integers.
The squared norm of the feasible field minus the squared
distance between the two witnesses is the lower bound.
Multiply both by 9/108 for the price. The inference from
the receipts uses neither witness. A separate test checks
each held interval with a voltage solve grounded at the
actual parked charge.

Temporarily put 12/108 of energy on the successful output
flag. Return it separately by lowering the flag in the
accepted sector. This allows either sign of the physical
price change. With the flag raised, round the upper
increment up to a multiple of 1/108 to fund the step.
Use a register bin of width 1/(108 × 2²⁶). Choose a quarter
or three quarters of an input bin past that setting with
preparation uncertainty of 1/64 bin. The code checks that
the entire credit interval funds the ground sector, remains
below the first excitation and gives one output bin over
the witness interval. The fine setting avoids ambiguity
at a bin boundary. No mobile price enters this calibration.

Decode just the two displayed bins, allowing one bin
either way in their difference, then deduct the returned
flag payment. On refusal the selected input and original
credit remain available. Count at most 192 independent
attempts per step and keep any unresolved step as a failed
survey. Allow a fresh walk for every destination. The
probability of a missing step is at most

    (6787 + 5111(95+91)) (1−p)¹⁹² < 4 × 10⁻¹².

This is a bound for the specified switch, not a frequency
estimate from an archive. All returned bins are computed
as ranges. The apparatus is assumed to resolve them.

## Which part belongs to the controller?

On each survey choose B = max bᵢ and raise the energy at
i by B−aᵢ. These positive amounts are real terms in the
test generator. The compensated totals are in [B,B+w],
where w = max(bᵢ−aᵢ). The first park uses B about .948017,
the second about 1.037340. The largest w is below 2.63 × 10⁻⁸.
After deducting B, the generators for the two parks share
one operator plus a diagonal remainder between zero and w.
The minimum principle bounds the change in either minimum
by w and the change in an increment above a held reference
by 2w. With exact balance the entire motion operator agrees.

Without compensation, the cheapest holder is the sole
neighbour of the parked leaf. Every static source must
cross that leaf link and pay 1/12. Placing the other charge
at its neighbour attains that value. The cheapest holders
are 1 and 1057. In this experiment a price above the
cheapest holder includes the effect of the parked source.

## Two decisive credit tests

Use the [seven-holder trial](FIELD.md) as the target column
of the energy-conserving switch. It can be specified by
preparing its amplitudes and carrying one input along the
tree. The register restricts the column to accessible energies.
The switch requires the total-energy comparison, with no
knowledge of the individual eigenvalues at the receiver.

In the balanced test start at the held root 288 and include
its controller payment. At credit .002 the register must
refuse. At credit h = 8/108 the success probability is
at least .326. Indeed, relative to B the lowest price is
at least L from the graph proof and the mean of the trial
is at most U+w. Every price above the available credit
relative to the starting position is above h relative to B.
Therefore the weight at or below h is at least
(h−U−w)/(h−L). At 96 fresh attempts the chance of no
success is below 4 × 10⁻¹⁷. Without compensation start
instead at the cheapest held position. Even h cannot reach
the mobile spectrum there, whatever trial is used.

For a separate control use scalar transport in both arms
and change only the field write. Carry its longitudinal
part and cancel its transverse part on every link. The
vacuum now travels intact. The scalar Laplacian annihilates
the uniform input u. Its compensated expectation relative
to B is at most w. For P the spectral projection up to
.002, ‖(I−P)u‖ ≤ √(w/.002). The same normalized trial v
as above therefore has

    ‖Pv‖ ≥ |⟨u,v⟩| − √(w/.002).

The computed squared lower bound exceeds .00089 at both
parks. A run of 32768 independent attempts misses it with
probability below 2 × 10⁻¹³. This control uses the same
charge alphabet and routing, with an additional nonlocal
field adjustment. Its success bound requires scalar or
flat internal transport. The refusal result for full
writes allows arbitrary unitary label transport.
