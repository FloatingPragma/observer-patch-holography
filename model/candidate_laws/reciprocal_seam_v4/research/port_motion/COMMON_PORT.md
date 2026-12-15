# Do the two receivers need a shared port phase setting?

**One matched transfer at a common root suffices on the
same face phases.** The sender and receiver can wire
different local phase settings. A route through port zero
transfers every input with the same probability .98324946.
On success it preserves the contact work, the delay and
the two orders. The intervening address memory must be
cleared coherently.

Use both sides of the [finite preparation](HANDOVER.md)
at the 162 battery drop. Select independent local settings
for the two destination banks. The receivers use the same
electric and sign calibrations as before. They match the
input, route outcome, each of six two-count visits, the
two-count root transfer and the terminal counter. The
clock and work readings on the transferred stock are
conditional on all six successes.

| Contact test | Left | Right |
| --- | ---: | ---: |
| Fixed direct wiring with changed destination links | .723232 | .878501 |
| Common port, measured work | .157603 to .157733 | .157584 to .157714 |
| Common port, measured delay | .15766687 to .15766745 | .15766687 to .15766745 |
| Keep a permanent copy of the input bearing | .824471 | .824471 |
| Conjugate the destination links | .495551 | .495551 |

The control means are computed on the declared preparations
and rounded to six places. Changing the link settings while
leaving the direct cable fixed changes a physical loop.
A relabelling that also transforms the cable leaves all
readings invariant.

## Route the same charged stock through one port

Call the sender and receiver link matrices A and B. Use
[the five neighbouring tips](BANK.md) one at a time with
the full gain. Reversibly record the input port j on a
twelve-value register. This operation correlates an
orthogonal address with a blank register. It leaves the
home and tip amplitudes and any remote references coherent.

For each j take the first three-edge walk from j to zero
in lexicographic order. These walks exist on the icosahedral
graph. The opposite bearing requires at least three edges.
Transfer between the banks at zero by the [balanced
two-count operation](HANDOVER.md). At the destination use
the same walk in reverse. The register controls both walks.
On success subtract the final address from the register.
All paths have the same duration. Keep the first refusal
or the final success. No detector looks up a correction
from the chosen phases.

For one visit i to l use the two crossed pairs home i
to tip l and tip i to home l. Order the two seats by
home then tip. Let W = diag(0,δ), X exchange those seats
and U = Aₗᵢ. The four-seat generator has both diagonal
blocks gI+W and lower off-diagonal block −gUX.
After two counts ask only whether the destination port
is occupied. On success exchange its two seats. The
[direct exponential](common_port.py) gives the successful
map γ U I with

    r² = g² + (δ/2)²,
    γ = i exp(−2i(g+δ/2)) g sin(2r)/r.

Indeed the two transfers have opposite detunings, the
same mean price and identical off-diagonal magnitude.
Failure is diagonal with both moduli √(1−|γ|²). The
electric price at the boundaries of either outcome is
therefore the incoming price times that outcome's
probability. The mean switch and flip work over the full
visit vanishes with the stated reversible gate convention.
The memory, coherent routing, gate phases and erasure
operation are supplied. A reset on a refused trial can
have an additional cost.

## Why the transfer works for arbitrary inputs

For B = D† A D with diagonal unitary D, the product of
the outward and returning link phases is D₀ Dⱼ*.
The outward A factors cancel their reverses. The D
factors telescope on the return. Including the root
transfer, the complete map on every input is

    exp(−iδ) γ⁶ D₀ (I₂ ⊗ D†).

Thus the success probability is |γ|¹². The same unitary
on each contact intertwines the full 72-seat generators.
It commutes with the diagonal bearing masks, and the
finite comparisons transform by the same correspondence.
These are operator identities, so any untouched quantum
reference can be retained. The [checks](test_common_port.py)
also use a reference maximally entangled with the twelve
ports. Leaving an address copy reduces its overlap with
the intended output from one to 1/12.

The hypothesis has a local test. Multiply edge phases
around each triangular face in the same orientation.
Equality for A and B implies that their ratios telescope
on all loops by the [sphere argument](ORDER.md). It
therefore supplies D without requiring either receiver to
choose its individual phases in advance. Conversely, an
intertwiner diagonal on the bearings must preserve all
face products. Conjugation reverses the signed products
and the same circuit fails. This excludes the specified
transfer under that change. It gives no uniqueness result
for arbitrary instruments.

## Resolution

The [replay](common_port.py) uses the source calibration
of g and z, with δ = 9z. For half-widths u,v allow
24(u+4.5v)+10⁻⁸ on the transfer probability by centring
the Hamiltonian, bounding a two-count transition and
summing over six visits. The two measured rates are
.983251 and .983248. At each terminal the X,Y order
comparison gives zero sum hits and more than 1.67 million
difference hits. Use the same 2³² trials and radius as
the [finite transfer](HANDOVER.md), with a separate .01
family risk. The controls and phase settings are simulated.
These comparisons determine a common reading on this
link family. They leave the carrier implementation and
absolute charge energy open.
