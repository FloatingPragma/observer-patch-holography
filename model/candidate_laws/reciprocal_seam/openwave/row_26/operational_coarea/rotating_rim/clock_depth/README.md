# Do two matter clocks read the missing lapse?

On the three masks of observer 22 the two ends of a light interval
give different signed phases even for clocks at the same corner.
After dividing each phase by its own measured electrical splitting,
**all twelve joined-to-single ratios agree with one**. This rules out
the predicted layer factors as an *additional* multiplier of these
clock rates. The split itself could contain the physical conversion.

[Station readings](readings.json) · [Acquisition](measure.py) ·
[Independent static and sensitivity tests](test_depth.py) ·
[Area predictions](../local_calibration/README.md)

## Events and stations

Use the same three enrollments as the [rotations](../README.md).
The complete Level 2 release `20261203-electric-seams-v1` has manifest
SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`.
These are commissioned clocks on fresh copies. Keep the negative single
at 22. Put three colours at 2, 8 and 29 and neutral upper singles at
the other clock ends. The four nonzero charges sum to zero. Prepare the
minimum electric dressing and transverse c5 vacuum for each starting
arm. This retains the geometry of the birth experiment. Its full
distribution of accepted stocks and sharp initial electric fields is
not reused.

For each mask the same remote loop through 48 and 51 sends a unit
circulation and its opposite 24 comparisons later. Each receiving face
compares the signed magnetic signal with a matched copy missing the mark.
The trigger is $10^{-7}$ in magnetic units. Both arrivals are measured
locally. The sender controls their separation. No booking advances a
material hand between them.

| Opposite contact | Reader | Two clock ends |
|---|---:|---|
| 9 | 29 | 21, 31 |
| 23 | 2 | 14, 17 |
| 28 | 8 | 11, 20 |

Closing a contact leaves its opposite corner single. The remaining two
readers lie on the joined rim. Each uses both edges on separate copies.
All signals arrive at marks 3 and 27 except the single at closure 28,
which records 4 and 28. At 2 with 9 closed the interval gives **−0.137377**
radians on 2–14 and **+0.206332** on 2–17.

## Read the local electric splitting independently

Use [the parked-arm comparison](../../../../row_27/pentagon_light/proper_frequency/README.md).
The material split exchanges a colour and an upper neutral single, with
one negative electric third written outward. The two starting placements
$L,R$ have minimum fields $E_L,E_R$. Their difference from the actual
exchange is divergence-free and orthogonal to each minimum. Thus the
difference in **total** squared field is the sum $u$ of the **two local**
electric readings on the clock edge, oriented away from the reader.
Separate copies measure these means to $10^{-9}$ of a charge third.
The c4 phase slope in the comparison convention is $u/108$.

At each arrival read both material quadratures, starting from each
placement and with each optical polarity. Multiply the two complex
fringes for $L$ by the conjugate product for $R$. One quarter of the
change of argument, first minus last, cancels the pulse and the transient.
The measured gaps and record window keep each fourfold phase within the
first branch. Divide the absolute phase difference by $|u|$ and compare
like ends across readers. This ratio needs neither the factor 108 nor
the aperture area. The whole-field calculation uses the global energy
difference. The detector uses only the local means and sampled fringes.

| Closed contact | Sheet factor | Common-depth factor | Outer bounds on four ratios from simulated counts |
|---|---:|---:|---:|
| 9 | 1.736081 | 1.317604 | 0.999932–1.000066 |
| 23 | 0.887349 | 0.941992 | 0.999885–1.000111 |
| 28 | 1.278987 | 1.130923 | 0.999948–1.000051 |

These intervals cover simulated count noise simultaneously at 99%
using the earlier two-quadrature bound, $2^{46}$ trials per binary mean,
and the two static half-bin errors. They do not cover errors in physical
clock identification. A synthetic phase change on the joined cells
recovers the layer prediction and excludes one. The comparison requires
that the rim stations read the proposed cell lapse and that equal
electrical splitting corresponds to equal intrinsic proper frequency.

## What still permits different depths?

For a scalar constant through the normal direction, let $L$ denote
optical depth and $N$ lapse. On the proposed static layer the integrated
kinetic coefficient is proportional to $A N^2 L$ for optical area $A$.
The tangential stiffness density multiplies that same coefficient by
the inverse optical metric. Replacing $N$ by $aN$ and $L$ by $L/a^2$
leaves both unchanged in this reduced action. The conjugate momentum
therefore stays fixed too. The c4 bracket and action unit on those
same transverse degrees of freedom supply no further depth measurement.
For example, an electric gap already measured in coordinate energy
can give these records with proper gap proportional to $u/N$.
A normal-mode measurement with known boundary conditions or an
independently established proper frequency standard could break the
ambiguity. No proper three-volume or coupling is inferred here.

From RER with the sibling Collider checkout, run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/rotating_rim/clock_depth
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.clock_depth.measure --verify
python -B -m pytest -q "$d"
~~~
