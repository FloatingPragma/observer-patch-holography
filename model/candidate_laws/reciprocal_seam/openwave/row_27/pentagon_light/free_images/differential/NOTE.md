# The late signal when two images arrive together

A single flash can give two images with almost the same flight time. What else reaches the receiver? Subtract both ordinary flights, without changing their gain, direction or timing. **A delayed component points back to the five-sector pole.** On the held placement both image peaks fall at appointment 708. The extra peak falls at 736. The receiver's material hand gives **27.994 to 28.007 radians** between the two events, rounded to the nearest thousandth.

This is a test of diffraction on the surveyed optical cone. The cone predicts the sign and size of the difference from an ordinary two-image superposition, including the bearing of the delayed component. A static cone with identical clock rates predicts it. The comparison gives no evidence of a gravitational redshift or a Shapiro delay of either direct ray.

[Protocol](DESIGN.md) · [Seven-channel counters](held.npz) · [Clock and bearing readings](readings.json) · [Replay](compare.py) · [Checks](test_compare.py) · [Derivation](LIMIT.md) · [Finite integration identity in Lean](Primitive.lean)

## One receiver and two matched paths

The source, triangle survey, c2 step and aperture follow the [single-flash experiment](../README.md). The calibration uses release 20261203-electric-seams-v1, Level 4, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. These are simulated follow-ups on the fully enrolled Level 11 construction. For the held check the solver only needs the fan through ring 591, inside the patch of ordinary faces around the comparison centre. No archived flash or measured material source is assumed.

On ring $r$ the transmitter at offset $b$ sends one electric circulation. The receiver at offset $3r-b$ keeps the magnetic report at its own face and the reports from its six neighbours. Call the resulting seven time series $B$. Two receivers on a separate ordinary patch at offsets $3r-b$ and $4r-b$ produce $P,M$ from the same launch procedure. Each uses its own local port order. Equal c3 appointments and a common positive launch are supplied calibrations.

The independent survey predicts the two lengths $L_+=2r-b$ and $L_-=\sqrt3r$. The two stations on the cone have equal developed distance $\rho=\sqrt{r^2-rb+b^2}$ from the pole. The two point arrivals should have signed time difference $(L_+-L_-)/c$, with $c=1/\sqrt6$. The [cone calculation](LIMIT.md) predicts a third contribution with a front at $2\rho/c$. Its incidence points toward the pole, at angle $-\arctan(\sqrt3 b/(2r-b))$ in the receiver's frame.

Use $B-M$ and $B-P$ for the two image comparisons. A small displacement $dx$ of the receiver changes an arrival time by $-n\cdot dx/c$, where $n$ is the direction to the incoming signal. Thus the gradient of the signed gap measures $-(n_+-n_-)/c$ and cancels any common arrival shift. Multiply the six neighbouring times by their unit vectors, sum, and multiply by $-c/3$. This recovers the direction exactly for a planar front. Here the finite aperture and lobe shape introduce errors. The held split estimated from the two directions is **29.808°**. Using the gap gradient alone and unit incident vectors gives **29.864°**. The survey predicts 30°. These two estimates use the same counters.

Use $P+M-B$ to locate the first positive lobe of the excess with its predicted sign. The [absolute amplitude comparison](LIMIT.md) keeps the original sign $B-P-M$. It combines the central magnetic records over a time interval fixed by the survey. Each ratio below divides that measured signed integral by the cone prediction. There is no fitted strength.

| Ring and offset | Signed image gap | Late peak after later image | Pole bearing forecast | Measured bearing | Integral ratio |
|---|---:|---:|---:|---:|---:|
| 144, 24 | +34.989 | 11.043 | −8.948° | −9.401° | 0.9823 |
| 144, 48 | −22.584 | 14.076 | −19.107° | −18.730° | 0.9802 |
| 180, 30 | +44.020 | 13.166 | −8.948° | −9.366° | 0.9887 |
| 180, 60 | −28.481 | 16.997 | −19.107° | −19.012° | 0.9874 |
| **168, 45 held** | **+0.056** | **27.850** | **−14.994°** | **−15.016°** | **0.9860** |

The first four comparisons set the aperture and tolerances. At the [held placement](DESIGN.md) the geometric gap is 0.03788 comparison. The late peak at 736.052 lies 1.875 comparisons before the point-front forecast. The signed integral is $-0.086274$ with rounding allowance $0.000739$, against $-0.087503$ predicted. Both image comparisons subtract reference signals. In particular the held experiment cannot separate the simultaneous directions from peak times on the central channel alone.

## What the controls distinguish

The sum of the two ordinary records with no other component cancels exactly by construction. Delaying the ordinary plus arm by one comparison gives an excess pointing along that arm at 0° in all five cases. Moving the origin of all three records by one comparison preserves the measured intervals and angles. A deliberately arranged third emitter or an uncalibrated scatterer could give an additional component. This comparison tests the specified one-emitter construction.

The fixed temporal filter and first local maximum measure a lobe. Parabolic interpolation through three samples supplies the fractional times in the table. The clock test uses the two **integer** appointments where the peaks were found. The receiver samples a phased exchange hand on matched copies at 17 settings, each with two quadratures of $2^{22}$ simulated outcomes. The [hand decoder](../../../charged_wave_ranging/clock_reader.py) allows an unknown starting phase and uses a joint 99% sampling budget over all 170 bins. The clock gain of one radian per comparison is commissioned. Its sampling interval excludes uncertainties in the pulse shape, apparatus calibration and c2 propagation.

The counters are simulated means quantized at $10^{-10}$. For perturbations of up to $5.2\,10^{-11}$ per input, the smoothing weights sum to one. Add the allowances for subtracted inputs. For the accepted peak each neighbour is lower by more than twice this combined error $e$, and each earlier candidate either misses the cutoff by more than $e$ or is below a neighbour by more than $2e$. If $a,b,d$ are the three samples at a peak, its interpolated offset $u=(d-a)/(2H)$ with $H=2b-a-d$ changes by at most $e(1+4|u|)/(H-4e)$. The reported angular error uses the norm bound on the sum of these changes and the arcsine of its ratio to the measured norm. The integrated error uses the full sum of absolute triangular weights. No finite mesh convergence rate is assumed. The direct magnetic and circulation recurrences agree on all rounded held counters.

## What would a gravitational time delay change?

Both ordinary images are locally straight on their developed charts. After subtracting the known lengths, the point fronts have zero residual timing shift. The late component has a different bearing and arrives by diffraction. Assigning its lag to one direct ray would misidentify which signal the receiver timed.

A separate sensitivity calculation asks what a weak static lapse $N(x)=1-\mu/x+O(\mu^2)$ would do on the same chords. This radial dependence is the weak exterior prediction of the [static Einstein chain](../../../../experiments/static_exterior/README.md). Its mass and geometry premises are **not** established by the conical survey. Suppose the actual spatial lengths of both paths are independently known. A receiver at radius $\rho$ reads $N(\rho)\int d\ell/(cN(x))$. Subtract the spatial lengths divided by $c$ first. To first order the remaining integrand is $\mu(1/x-1/\rho)/c$, so perturbing the chord contributes only at second order. For a reference chord of length $L$, integrate with $x^2=\rho^2-L^2/4+s^2$, $-L/2\le s\le L/2$. The predicted signed residual is

$$
 \frac{\mu}{c}\bigl[F(L_+)-F(L_-)\bigr]+O(\mu^2),\qquad
 F(L)=\log\frac{2\rho+L}{2\rho-L}-\frac{L}{\rho}.
$$

Since $F'(L)=L^2/[\rho(4\rho^2-L^2)]>0$, a positive weak source predicts opposite signs at the two development offsets, and a very small contrast at the held near-coincidence. Direct quadrature gives derivatives per unit $\mu$ of +3.969 and −2.602 on ring 144. Subtracting the ordinary **lobe** time differences instead gives −0.703 and +0.444 comparisons. These signs reverse the weak-lapse prediction. The cone also changes the waveform, so the lobe bias cannot measure a lapse. A common shift on both paths is invisible to the signed gap. An independent proper length calibration and a front reader separating diffraction would make this comparison sensitive to the differential lapse.

## Replay

Run from the repository root with the research Python environment and a C++17 compiler. Omit `--acquire` to check the readers using the stored counters.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/free_images/differential
m=model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.free_images.differential
python -B -m "$m.compare" --acquire --verify
python -B -m pytest -p no:cacheprovider -q -W error "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Primitive.lean")
~~~
