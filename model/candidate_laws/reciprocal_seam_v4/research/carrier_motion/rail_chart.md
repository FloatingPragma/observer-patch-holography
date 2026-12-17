# Three electric taps and a test of the depth sign

**2a → 2b.** Each panel P and Q can label the eleven registered
positions using three fixed signed first-write comparisons, or two
adaptive queries of available records. The signed trit comparisons put
all four branches on a common side of the guide in the three-dimensional
material reconstruction. A reflection of the entire reconstruction
preserves the readings.

[Input fixtures](eleven_chart.md) · [Terminal trials](rail_signals.json) ·
[Replay](rail_chart.py) · [Receipt](rail_chart.json) · [Tests](test_rail_chart.py)

These are v4 follow-ups to release `20261203-electric-seams-v1`,
seed 2026120202, Level 202 at radius 3,000, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The receipt binds both input digests and verifies the shared neighbourhood.
Match by holder number. In rail order GABCDEHJKLF, F and H exchange
places relative to the eleven static fixtures. They still denote the
same two holders. The original panels use four distinct exterior seams
apiece. The rail receivers use the single seams
1597177765 to 1597177786 at P and 1597177412 to 1597177456 at Q.

## Which readings suffice?

For the four exterior comparisons in fixture order multiply by
\(18,9,9,9\) at P and \(18,-9,-9,-9\) at Q to give
\(a,b,k,d\). Keep only \(a,b,d\). On these sharp transfers
\(u=b+d\) gives the longitudinal step and branch indicator
\[
 s=\min(4,\max(0,a))+\lfloor(u+2)/3\rfloor,\qquad
 z=\mathbf1_{\{|a-u|=2\}} .
\]
This finite rule was found by examining the fixtures. The receipt tests
all subsets. No pair of the four first readings separates more than
nine locations, and only the triple omitting \(k\) separates eleven.
One comparison identifies G versus A, B versus K, D versus L, or E
versus H after reading \(a\). For \(a=0,1\) ask for \(b\) since
\(d=0\). For \(a=3,4\) ask for \(d\) since \(b=2\). The values
\(a=-1,2,5\) single out J,C,F and give \(u=1,2,3\) respectively.
This uses recorded answers or repeats of a sharp preparation. The
motion trials use one terminal seam on each copy.

## A check with no branch pilots

The columns \(1,a,b,k,d,n\) with \(k=s-u\) and
\(n=\mathbf1_{\{a=5\}}-\mathbf1_{\{u=4\}}\) obey the five inner
star averages and have determinant one on GABCEH. All exterior
transfer columns obey the same averages by the
[gradient identity](eleven_chart.md). The six columns therefore span
the allowed readings at any free write.

Use only GA, AB, BC, DE and EH responses to the reverse magnetic pilot.
Since \(2r_C=r_B+r_D\), the CD response repeats BC.
Five scalar differences are minimal at one write for all harmonic
responses vanishing at G. That function space has dimension five.
For a link and a receiver, the free electric impulse matrix obeys a
second-order recurrence with symmetric face operator. Its first
difference at write one is the field from the reverse magnetic pilot,
transposed. Both differences then follow the same recurrence from zero
at launch. Cumulatively sum the reverse responses through each write
and sum with the preparation signs to obtain the GABCEH references.
Interpolate with the six columns, retaining D and all four branches
as checks. The terminal charge trial assignment uses this prediction
alone. The stationary forward bins provide a separate comparison.

The largest response discrepancy is one millionth at P and three
millionths at Q. For each interpolation row \(w\) on the five pilots
and write \(j\), use \((j\|w\|_1+1)/2\) millionths for rounding on
both sides. Third-write gaps after these allowances are at least
1,354.5 and 2,040.5 millionths. Removing the last pilot would merge
H with E, missing the H check by 1,372 and 2,060 millionths. All
eleven terminal histograms of \(2^{27}\) simulated releases per
panel decode uniquely. This identifies the placement outcomes.
It supplies neither trajectories on individual unobserved releases
nor elapsed time.

As a compact check the third readings in units of \(1/1458\) match
all reported bins after rounding under
\[
 P=-29a-379b+62d+64n,\qquad Q=191a-3b-34k-3d .
\]
These expressions use a chosen denominator. The separation bounds
use the recorded pilot intervals directly.

## How the receivers test the relative side

Supply the material target with \(c=1/\sqrt5,\ \phi=(1+\sqrt5)/2\).
Set \(e=s\bmod 2,\ h=e+(2e-1)z\phi\) and use
\((s\sqrt{(1+c)/2},h\sqrt{(1-c)/2},z\sqrt{(1-c)/2})\).
For the independent comparison take each link's twelve signed
conditional trit contrasts divided by two and form their Gram
matrix. Overall sign reversal at Q leaves its Gram unchanged. The
observed maximum entry discrepancy to the target is below .00047.
Conditioning on at least 4,425,290 detections per contrast,
Hoeffding at .0026 before division has simultaneous risk below
.000154 for both panels. The true Gram \(M\) differs from the
target \(M_0\) entrywise by at most \(\eta=.0162\), using
\(.00047+6(.0026)<.0162\). The trits remain unrounded.

Project the four branch vectors AJ, BK, DL and EF away from the
span of GA and AB. Let \(v_i\) denote the coefficients of branch
\(i\) minus its projection, and \(v_i^0\) those for the target.
The two core rows have diagonal dominance margin at least
\(1-c-2\eta\), so
\(\|v_i\|_1\le 1+2(c+\eta)/(1-c-2\eta)\), with the same bound
at zero error for \(v_i^0\). Orthogonality gives
\[
 v_i^TMv_j-(v_i^0)^TM_0v_j^0=v_i^T(M-M_0)v_j^0.
\]
The target normal products all equal \((1-c)/2\). The error
is at most \(\eta\|v_i\|_1\|v_j^0\|_1\). Every inferred product
therefore lies between .158 and .395, including the squared heights.
In three dimensions this fixes one common side. Reflecting only F
through the guide plane preserves its distances to all seven main
sites but changes the AJ with EF product from 1 to \(c\).
This checks a transverse component in the supplied material ruler.
The comparison leaves higher-dimensional residuals and proper light
ranges open.

## Replay from the repository root

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.rail_chart" | cmp - "$k/rail_chart.json"
.venv/bin/python -B -m pytest -q "$k/test_rail_chart.py"
```
