# The two neutral stores

**1 · The switch is reversible on all six outcomes.**
Use the [guide](../../TRANSFER.md) at the [travelling
colour speed](../TRAVEL.md) on an array of side 512T.
Fill every negative band. L and R have identical
generators and independent work stores. The exterior
is compensated. A common fee per lower is allowed.

[Switch amplitudes](bank.py) · [Store profiles](pointer.py) ·
[Replay](__main__.py) · [Site checks](test_bank.py)

## What moves?

Take the internal shift S and B = I−2S. Starting at
the first seat apply (BB†)⁻¹ twice by triangular
solves and normalize. Call the result w. With J the
reversal use the two parities (w, ±Jw)/√2, positive
in L and negative in R. Both have spin X positive
and the [same spatial packet](ARRIVAL.md).

For the single-particle generator H before the common
fee, the unitary Γ which sends (l,r) to (−iJr,iJl)
anticommutes with H. It exchanges the two parities
up to a phase. Thus the empty fraction A of the
selected L mode equals the occupied fraction of the
selected R mode. Let B₀ = 1−A. Resolve each mode along
its normalized occupied and empty projections. With
seats 0,1 in L and 2,3 in R these modes are

    f = (√B₀,√A,0,0),    g = (0,0,√A,√B₀).

All other occupied directions are spectators. On
the plane of f and g take the rotation with first row
(cos θ,sin θ). Leave its orthogonal complement fixed.
Call this one-body unitary U. Start from occupied seats
0 and 2. For each of the six possible pairs i < j the
amplitude is the minor of U on those rows and columns
0,2. The inverse uses −θ. Count the net transfer
without distinguishing individual positions.

* Both seats in L give forward probability A² sin² θ.
  L gains its normalized empty projection and R loses
  its occupied projection.
* Both in R give B₀² sin² θ and the reverse projections.
* The four other outputs leave one seat in each bank.
  Seat 1 in place of 0 or 3 in place of 2 leaves a
  particle and hole in that bank. These alternatives
  are orthogonal under free evolution because each
  signed band is invariant. They can contribute work
  even when the transfer indicator is zero.

The switch angle π/2 and control π/4 use the [registered
neutral contact gain](../../../../SPEC.md) as a setting.
A simultaneous rotation of packet modes is a supplied
operation. The one occupied pair represents the active
part of a full Slater determinant.

## Exact account of the switch

Let i,j label free many-body energy eigenvectors,
including both banks. Lift the switch to the work
stores by attaching to each matrix element Vᵢⱼ of
its occupation lift a translation of each store by
the bank energy at j less the bank energy at i.
Composing two such operations adds translations.
Every intermediate energy cancels, so the lift of
the inverse is the inverse lift. This also proves
preservation of the bank plus store energies
separately. A store at a given bank measures its
assigned share of a common fee. Only the sum is
independent of how that fee is allocated.

The ideal translation acts on a continuous energy
coordinate. For the finite banks one can offset the
initial store above the greatest possible withdrawal
on the trial. On that support the same construction
uses a bounded reserve. Equivalently act by V at
each fixed pair of total energies where every input
fits, and by identity on incomplete fibres. The
argument requires a coherent energy reference.
It supplies no circuit for making the reference
from the v4 contacts.

For a signed event the two free excitation spectra
factor. The reverse has the complementary band
weights. In a neutral disturbance within a bank
the work distribution is the convolution of the
particle and hole distributions. Number readout
commutes with the free generator. Thus the six
minors, their conditional spectra and the known
input store profiles give all the [meter rates](PRICE.md).
No outcome is priced at zero merely because it
failed to deliver.

## 2a · What the holders read

At depth eight and setting 64 the three outcome
frequencies in forward, reverse and neutral order
are .745996, .018575 and .235430. The two local
means per attempt are .470463 and .339528. On
fresh copies a combined reading gives .809991.
The discrepancy is below .000001 with an allowance
of .000008, in radians per T. The forward branch
alone would omit about a quarter of the total.

For a separate exposure leave one uncompensated
electric segment at initial field zero. Attach the
[sharp field shift](../../../../openwave/row_13/dipole_split.md)
of nine rungs for either charged direction and zero
on neutral outcomes. The field controller pays
1/108 radian per continuing count per rung. Use a
separate matched flag bank to measure its average.
The two charge directions predict 6.88111 to
6.88116 rungs at depth eight. The observed mean
is 6.88113. This costs a controller work transfer
even with a common stock fee. The exposed segment
is absent on the flight.

The switch, work stores and field are included.
Initializing the sea, preparing the stores and
erasing terminal memories are external operations.
This is a balance on the delivery cycle up to readout.
