# An intact tag at every age on the eleven homes

**2a · A moving one-positive release.** Either exterior seam alone can
identify the occupied holder at a fresh terminal stop. Whatever the age,
the probabilities of finding the charge away from any one specified
holder at that stop and five continuing writes later sum to at least
**.29289**. The private three-colour answer survives at every occupied
holder. An electric reading alone would miss a deliberate phase reversal.

[Two positives at a meeting](matched_pair.md) · [Registered rule](../../SPEC.md) · [Field calibration](../row_27/rail_match.md)
· [Inputs and trial extract](rail_tag.json) · [Tests](test_rail_tag.py)

## What the observers compare

Use Level 202 r3000, release `20261203-electric-seams-v1`, manifest
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Take GABCDEHJKLF by ID in [the survey](../row_27/eleven_faces.json).
Prepare one arbitrary colour ray at G (1597177767) or J (1597177432),
other seats vacant. Keep the exterior +1 third at **G** in both cases.
A J launch thus has −1 along GA and AJ. Park transverse faces. Repeat
(AJ,DL,BC), (GA,BK,CD), (AB,DE), EH, EF in that order. The holders
count continuing writes including waits from the matched release. No
route is booked during motion.

On fresh copies stop the material visits. With zero magnetic difference,
use three held-field writes to P or Q. Their calibrated third-bin
separations are at least 1372 and 2057 millionths. Errors below half
the respective gap from the templates allow unique decoding. Sum over
**all** attempts. The receiving holder can also test the prepared
colour in an agreed basis. For the motion bounds use no intermediate
measurements. These matched counts need no conversion to a modular clock.

## Why this holds indefinitely on the repeated guide

The tree gives the negative electric path from G to each occupied site.
Its squared sum is the path depth, independent of colour. Every
exchange moves the tag with the charge and corresponding link record.
Thus each update acts on placement and electric writes tensored with
the identity on colour. For a common product preparation the tag survives
even conditional on any nonzero history of colour-blind placement marks.
This applies also to a tag entangled with an independent reference.
Measuring placement can still change later position probabilities.

An edge changes depth by one. For g = π/4 and w² = g² + (1/216)² the
two-site gate gives hop probability p = (g sin(w)/w)² = .4999962717.
One sweep uses each edge once. A hop cannot return in that sweep on
a tree, so starting at either leaf G or J the return amplitude has
modulus √(1−p). By periodicity the two unmarked releases at writes
t and t+5 have undergone the same t-write unitary after an initial
offset of zero or one sweep. Their overlap modulus is still √(1−p)
for every integer t ≥ 0. The sum of their two rank-one placement
projectors has top eigenvalue 1 + √(1−p). Testing any one holder gives
the stated bound. A release frozen at that holder gives zero away.

**Spatial check at one age.** On separate copies measure each neighbouring
odd sign, including its electric write. Their probabilities sum to S.
On placement amplitudes z, S = ∑ |zᵢ−zⱼ|²/2 over the ten edges. The
coherent uniform placement gives zero. For any cyclic sweep compare
each layer to the common phase exp(−3i/108). Replacing electric depth
by 3 costs at most 3/108 in operator norm per layer by integrating the
unitary difference. In a matching the odd subspaces are orthogonal on
this sector. The pure exchange minus identity acting on z has norm
√(2 S_layer). Telescope against the scalar phases, so every difference
acts on the same input up to phase. Cauchy over five layers gives

    √(2 − 2√(1−p)) ≤ ‖z(t+5) − exp(−15i/108) z(t)‖ ≤ √(10 S) + 5/36.

Thus S ≥ .039247 at every unmarked stopping count. These are predicted
local sign tests, distinct from the two field panels.

## Controls on simulated trials

The extracted rows store launch, monitoring, input, phase challenge,
terminal J count and passes. The three basis colours, (1+2)/√2 and
(2+i3)/√2 use the corresponding orthogonal colour labels. Each row
has 2²² attempts. At three sweeps the unmarked G launch of colour 1
gave **1,072,276** terminal J reports. Marking positions after sweeps
one and two gave **655,058**. Predictions are .255247 and .156250.
From J the ordering reverses (.163800 and .234378). All 24 rates agree
within .00117, simultaneous Hoeffding failure at most .0005. The
supplied terminal flip on colour 2 changes the first superposition
from all passes to none, leaving the position law unchanged.

These are simulated follow-ups. The tag trial generator attaches the
calibrated P,Q bins to one sampled terminal placement, so agreement of
the two labels there is built in. The [126 field comparisons](../row_27/rail_match.json)
check that calibration separately. The all-age conclusion uses the
registered update, fixed exterior and repeated trigger. It proves no
continuous trajectory, narrow packet, freely selected clock rate,
species, mass or binding of additional members. The [original OW-04
scope](SCOPE.md) is unchanged.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_04.rail_tag`
from the repository root. Optionally pass a path to `rail_tags.json`
to check the original trial extract against its digest.
