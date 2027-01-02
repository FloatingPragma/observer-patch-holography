# A linear prediction for release, clock shift and bending

**2a and 2b · OW-26 and OW-27.** The [local direction detector](RADIAL.md) reversed at two sites when the sources acted together. A different reconstruction correctly predicts the **sign of the additive target at all five sites**. Its difference from the two separate reconstructions is below 1.6% of that target. It also makes a joint prediction for three physical measurements with no fitted conversion between them.

This is a test of a **proposed description** on the same measured records. The records supply the clock counts, contacts and grants. We supply a harmonic continuation, a weak static metric for the observers and a rule for comparing slopes. No fall, spectral shift or light deflection has been measured by these calculations.

[Signed comparisons](RADIAL.md) · [One donor](radial.json.gz) · [Two donors](two_wells.json.gz) · [Numerical certificate and replay](harmonic.py)

## What is supplied by the third coordinate?

Use [the 6,426 working registers](RADIAL.md#preparation-and-units). Write A for the reciprocal adjacency read from the contact dictionary, with collection valued at zero. Let $L=4(I-A/3)$, the positive second difference in unit contact lengths, normalized by the local Taylor calculation in the [forecast](RADIAL.md#forecast-from-conservation). At each observer set $H_i=$ total issues divided by three. This equals receipt ticks divided by three away from the donors. In complete turns $LH=4q/3$ for the measured net admissions q. In general $LH$ includes the imbalances between the three actual incoming door counts and a third of each sender's total. The calculation retains them.

Consider descriptions in which a scalar V extends these data along a virtual coordinate $z\ge0$ according to

$$
 V''=LV,\qquad -V'(0)=LH,\qquad V(\infty)=0 .
$$

The boundary condition identifies the normal derivative with the measured injection including the door corrections. This choice and the scale of z are premises. No observer at an extra site and no global clock have been added to the law. L is strictly positive by the sum of squared contact differences with a zero boundary accessible from every site. Solving separately on each eigenvector gives the unique answer

$$
 V(z)=e^{-z\sqrt L}\sqrt L\,H,\qquad \Psi=V(0)=\sqrt L\,H,\qquad
 \int_0^\infty V(z)\,dz=H .
$$

Thus the boundary value and the integrated response have **different** radial profiles from the same books. In the isotropic, unbounded continuum comparison, the total outward flux into a half space is $\sqrt3 Q$ per Q admissions, from the area per site. A hemisphere has area $2\pi r^2$, so $\Psi=cQ/r$ with $c=\sqrt3/(2\pi)$. The finite computation uses no source coordinates or radial target in constructing $\Psi$.

## A test with two sources

Use the six second-neighbour displacements t and $D f=\sum_t t f(x+t)/9$. At each detector compare $D\Psi$ with the inward vector sum for the two admissions at $(0,\pm3\sqrt3)$, each of size 8,192. The target is $(-B,0)$ with $B=16384\,c\,x/(x^2+27)^{3/2}$. Compare also with the sum of two separate reconstructions. Across the five positions both vector errors are below 2.7% of B. The map from H is linear. The measured H need not add exactly when purchases stop partway through a turn.

On the separate central purchase of 16,384, all 255 projections are inward. The individual vector discrepancies from $-16384\,c\,x/|x|^3$ are below 10.3% in units of its magnitude. The ratios of mean projected readings to prediction, averaging the local ratios on the four annuli, are 1.05292, 1.02845, 1.02876 and 1.02966. This is finite agreement in the specified chart. It establishes neither a continuum limit nor the physical meaning of D.

## One independent comparison can reject all three predictions

Let observers try a weak, static interpretation with common conversion $\eta>0$, light speed one and small $\eta V$. In their comparison coordinates take squared lapse $1-2\eta V$ and spatial factor $1+2\eta V$ to first order. The time coordinate only relates their clocks. Demand matched stationary exposures, a proper length calibration for the chart, release from rest, and a normal incident ray from the decaying end with known initial direction. Use D as the transverse derivative. With these hypotheses the following are first-order predictions.

* **Clock.** A fixed spectral line sent from 1122 to 1465 has redshift $Z=\nu_{\rm emitted}/\nu_{\rm received}-1=\eta(\Psi_{1122}-\Psi_{1465})$ by the ratio of lapses. The computed difference lies between 347.76 and 347.77.
* **Release.** Expanding the proper-time action at rest gives the kinetic term $v^2/2$ plus $\eta V$ after dropping a constant. Hence the initial transverse acceleration is $\eta D\Psi$ in chart units.
* **Light.** Null travel time per spatial length is $1+2\eta V$. The first variation of the optical length gives a direction change $2\eta\int D V\,dz=2\eta D H$ along the unperturbed half ray. This result is for a single passage to the boundary. All six neighbouring H readings at each detector can be obtained from their **receipt clocks alone**. They receive no grants.

Compare components toward decreasing x. The last two columns are ratios of leading coefficients. For acceleration use unit contact length and light speed one.

| Detector | x | Reconstructed inward slope / B | Acceleration / Z | Bend in radians / Z |
|---|---:|---:|---:|---:|
| 1122 | 3 | 1.01838 | 0.18369 | 2.08698 |
| 1037 | 4 | 1.00802 | 0.18571 | 2.31415 |
| 1136 | 6 | 1.01017 | 0.15742 | 2.34929 |
| 1348 | 9 | 0.98774 | 0.10286 | 1.97515 |
| 1465 | 10 | 0.98054 | 0.08898 | 1.83298 |

For example, the proposed bending at 1136 is 2.34929 times the redshift. A calibrated measurement can reject this relation without finding $\eta$. One must still establish that the observers have the stated instruments, share this geometry and source, and can bound the neglected orders. Neither a physical energy per admission nor the coupling G follows from c. The [first release directions](RADIAL.md#the-two-source-control) do not verify a fall from rest. A spatial factor $1+2\gamma\eta V$ would preserve the clock and initial fall predictions while multiplying the bends by $(1+\gamma)/2$. This is a genuine competing account until an optical comparison or a theorem fixes the spatial response.

## A sign test on the very same receipts

The two single admissions allow a check **before** comparing predicted strengths. These two receivers were selected retrospectively. The first two data columns are measured receipt counts. The last two are boundary values reconstructed from those same histories.

| Observer | 8,192 at 732 | 8,192 at 2124 | $\Psi$ for 732 | $\Psi$ for 2124 |
|---|---:|---:|---:|---:|
| 381 | 10,950 | 4,493 | 427.307 | 95.059 |
| 2013 | 4,488 | 10,586 | 95.380 | 421.533 |

Suppose the opening and clearance cuts delimit a matched exposure between these observers within each purchase. Its duration can differ between purchases. Try **any fixed, positive, strictly increasing conversion per station** of that station's own receipt count into elapsed time, even allowing an extra common multiplier per purchase. The ratio of 381's duration to 2013's must be higher with the source at 732. For raw ticks the ratio of ratios exceeds 5.7.

The proposed stationary lapse decreases with $\Psi$. It gives the opposite comparison for all sufficiently small positive strengths. This contradicts the joint assumptions for arbitrarily weak coupling. In particular a good spatial comparison cannot license using the counted ticks from opening to clearance as physical durations. Neither matched cuts nor stationarity during a pulse is established. A comparison on independently timed holds, or one using the detailed histories beyond their totals, could change the outcome. This test concerns this choice of duration and these two purchases only.

## Reproduce the square root with integers

Run **python3 -IBS harmonic.py**. With $P=A/3$ the reader bounds $\|P^{800}\|_\infty$ by rounding the positive survival recursion upwards. The result is below $(1-0.0049/4)^{800}$, so the eigenvalues of L lie in $[0.0049,8]$. Set $a=1.45,b=1.38$ and $T=(a^2+b^2-L)/(2ab)$ with scalar constants acting on the identity. Its spectrum lies in $[-1,1]$.

At a spectral value $\cos\theta$ of T, the required multiplier is $a|\sqrt{1-(b/a)e^{i\theta}}|^2$. Expand the inner square root through degree 560 and autocorrelate its real coefficients to get a cosine polynomial. Their absolute sum before squaring is at most two, since all nonconstant binomial coefficients in $\sqrt{1-z}$ are negative and their magnitudes sum to one. Truncation costs at most $(b/a)^{561}$. The recurrence for coefficients rounds down in units $10^{-24}$, costing at most $560\cdot561/(2\cdot10^{24})$ in total. The product error is bounded by four times their combined error using the checked coefficient norm.

The cosine recurrence applied to H rounds in units $1/(3\cdot10^{15})$. An error at one step propagates for k more steps by the second-kind Chebyshev polynomial, bounded by $k+1$ on this interval by the finite exponential sum. Sum those bounds in Euclidean norm using $\sqrt{6426}<81$ and the checked $\|H\|<120000$. The reader verifies combined absolute error below $10^{-6}$ per scalar value before final display arithmetic. Physical interpretation and discretization errors are separate.
