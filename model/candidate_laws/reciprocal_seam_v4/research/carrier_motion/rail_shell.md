# A field-energy change and two boundary measurements

**2a → 2b.** The active programme deposits \(+1/27,0,-1/27\) relative
to a parked copy. The complete boundary of eight occupied markers
keeps its measured material area. A second detector on four fixed
spectators sees a common shift of the field and no change in
differential response. A signed change of aperture directly tests
sensitivity to contraction and expansion at fixed volume.

[Replay](rail_shell.py) · [Receipt](rail_shell.json) ·
[Independent checks](test_rail_shell.py) · [Source and ruler](rail_stress.md)

## What changed?

Use the six-positive launch, both returns and controls of
[the source comparison](rail_stress.md) on Level 202 radius 3,000,
seed 2026120202, release 20261203-electric-seams-v1. The run manifest
SHA-256 is 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47.
These are simulated follow-ups with supplied appointments. Each of
the nine pairs \(s,t=-1,0,1\) has the same inventory. Changing t at
fixed s holds the D line comparison fixed. Keep one copy parked
through the two field writes. On another, after each field write,
allow BK and DL two isolated material visits apiece. All stocks return.

Weigh the **final active minus final parked** field energy with the
[quadratic balance](../../openwave/row_26/face_balance.md). Sixteen
electric links and three magnetic entries differ. The receipt gives
the electric, magnetic and mixed differences separately in units of
\(1/108\). Their sum is \(4t\) at every s. Independently the
[six exterior electric readings](../../openwave/row_26/return_six.md)
at write one total \(S=11+9t\). The resonant transfers predict
\(W=(S-11)/243=t/27\). The comparison does not include the cost of
the controller or identify the field contribution with rest mass.

## Which markers define the boundary?

Read the positive ends of AG, AB, CB, CD, DE, HE, AJ, KB and DL
on separate copies at launch and the final stops. E and G are
reference homes. The [polarimeter calibration](rail_stress.md)
uses three quarter-turn settings and holds out nine. Integrate signed
steps over the named contacts. The two angular registrations differ in
the signs of the branch normals. Keep the same convention and the
arithmetic mean of the eight markers throughout a comparison.

Take every supporting plane through three independent markers.
Group coplanar markers once, order them around their centroid, and
triangulate the polygon. Sum each area times the distance of the plane
from the common centre divided by three for volume. D lies on the
straight BH edge. The supporting polygons include both work contacts
in BDHKL. The source has no demonstrated strictly positive depth
inside this hull.

| Registration | Area at launch, active and parked | Volume at all three stops |
| --- | ---: | ---: |
| Outward | 11.85565613312 | 1.35788095038 |
| Port classes | 11.92518421543 | 0.54859956881 |

## A separate field detector with a signed control

After each stop park matter. For each of the four unchanged positive
markers A,C,H,J use fresh copies with either sign of eight units
circulating around its adjacent face. The receipt gives face darts
and P,Q taps with common prefix 1597170000 subtracted. Keep the
incident magnetic and electric background. Form the plus-minus
difference divided by 16 on field writes \(P_1,P_2,Q_1\). The
three-dimensional affine determinant is −.01318397. At the zero
launch only, calibrate an affine conversion from these four response
vectors to the four material locations. Keep the map fixed.
Reserve \(Q_2\) as a fourth response. The receipt stores the common
signed differences and the measured midpoints, which recover every
raw answer by adding or subtracting eight times the listed difference.

The active-minus-parked midpoints move by
\((4/9,-14/729,-4/81,-88/729)\). Linearity of the face update
makes the signed differences equal on all three backgrounds.
The tetrahedron retains area 4.36513572239 and volume .07837136697.
It is a detector on four fixed spectators, separate from the full
occupied boundary.

In the control replace the H launch by itself plus or minus one
unit of the C launch and the opposite at A. The detector therefore
assigns \(H\mapsto H\pm(C-A)/8\). The two signs give 4.57343536
and 4.15789536 at unchanged volume. With the fixed calibration and
absolute error \(10^{-6}\) per raw reply, the position error is at
most \(\sqrt3\,10^{-6}\|M\|/8\), where M is the fitted linear map.
For radius error r and diameter bound d the four cross-product
errors sum to at most \(8r(d+r)\). The area bound is .000437.
The determinant expansion gives volume error below .000258.

The control changes the signal aperture. The material unit and the
interpretation of the field differences as positions remain
calibrations. Independent proper lengths and a source supported
inside the chosen enclosure are required for a physical inference.
No clock conversion from the single-positive release enters.

Run from the repository root.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -W error -m "$m.rail_shell" | cmp - "$k/rail_shell.json"
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib -p no:cacheprovider "$k/test_rail_shell.py"
~~~
