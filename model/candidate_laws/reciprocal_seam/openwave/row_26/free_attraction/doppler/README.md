# A moving optical receiver for the 57 aperture

Three stationary observers compare where an optical beat passes and which phase their instruments read at that crossing. They can recover a moving clock rate without supplying a time dilation formula. Two overlapping electric signals then give a **measured directional rate product**. In the regular long wave limit it has the frame dependence of a radial stress of $-\rho/2$ and zero transverse stress in the screen plane.

This is a result for a specified optical relay. A control with identical signed launch readings and a different second quadrature gives $+\rho/2$. The original records at 57 alone do not pick a propagation sense. Identifying the measured product with the conserved gravitational source is open.

[Readings](measurements.json) · [Optical hand](receiver.py) · [Electric receiver](polarization.py) · [Comparison](measure.py) · [Finite identities](Crossings.lean) · [Independent checks](test_doppler.py)

## What is received

The [Level 1 two-pulse test](../../../row_19/active_profile/aperture_wedge.py) supplies the two signed records of observer 57. The arms are from 59, 77, 54, in that order. Close exactly one contact at 59. Read the first column at the launch of loop 18, the second in units of 1/18 after one free field step from loop 22. The held loop 13 gives the same second column. The two launches use matched copies.

| Closed contact | First column | Second column | Silent arms of nonzero columns |
| --- | --- | --- | --- |
| 57 | $(0,-1,1)$ | $(0,0,0)$ | 0 |
| 58 | $(0,-1,1)$ | $(-1,1,0)$ | 0, 2 |
| 56 | $(0,-1,1)$ | $(1,0,-1)$ | 0, 1 |

The second column is **timed**. A scheduled blank alongside a present first mark produces a zero product. The absolute determinant on any pair of arms is zero for the blank and one otherwise. It measures the extra hexagon of the marked optical face. The outside loop receivers independently determine the area. The two nonblank masks have equal weight in the [first-service preparation](../../operational_coarea/consensus_code/README.md), including its specified stock tilt. We average those two masks to read the gain on the area contrast, keeping all three in the record.

## A phase hand and a speed reading

We use the [measured seven-face impulse and material range](../../../row_21/signal_order/phase_frame.py) from the Level 202 investigation. The measured origin rim and the hashes of the Level 1 journal and both release manifests appear in the receipt. The run is `20261203-electric-seams-v1`. The regular continuation is a commissioned periodic chart of size $N$ in each face direction. No connection from the Level 1 patch to this periodic chart was observed. Releasing the aperture columns as long waves is a separate experiment.

The neutral two-contact calibration gives the coordinates $X=m+n$, $Y=(n-m)/\sqrt3$. In units of $a=2\pi/N$, a winding $(p,q)$ has wave vector

$$
k=\big((p+q)/2,\sqrt3(q-p)/2\big).
$$

Every station counts its own field updates from the agreed launch. The commissioned calendar gives one free step $h=1/3$ per local record for this comparison. The common labels track equal stationary preparations. The moving hand is a separate measured phase. No update number is assigned to a moving body as its elapsed time.

Release two integer circulation patterns by rounding $2^{38}$ times the cosine and sine quadratures at each face. Keep both as complex notation for matched real experiments. Read the first two magnetic records starting with $B_0=0$. A stationary scan finds both signed windings and the selected frequency from $\cos\theta=B_2^{(1)}/(2B_1^{(1)})$ on that Fourier component. At subsequent events each station uses the local pair $B_{j+1}-e^{i\theta}B_j$. The unwanted temporal branch cancels. The receiver keeps the other harmonics introduced by rounding. The code checks local phasor errors below $10^{-4}$ against a pure wave. A separate $(1,1)$ wave gives the speed unit $c_N=\theta_{11}/a$.

For each motion use three windings with a fixed transverse component $Q>0$ and longitudinal components $P-\delta,P,P+\delta$. The two outer waves define a moving coincidence by their zero phase difference. Read it at the origin and at two successive stations along the motion. Two adjacent local records bracket the crossing, interpolated in measured phase. The middle station checks the timing and the hand. Reflect the station sites and longitudinal windings for the opposite motion. The speed and moving interval are measured separately,

$$
\beta=\frac{\Delta X_{\parallel}}{c_N\,\Delta j},\qquad
\tau=\frac{\Delta\phi_{\rm center}}{\theta_{P=0,Q}},\qquad
\ell=\frac{\tau}{\Delta j}.
$$

The hand's reference release has zero longitudinal winding and the same transverse winding. The hand uses neither beat frequency. The interval is measured between crossings of the moving pattern. We have not followed a material receiver through these events.

The finite prediction checked independently from the triangular Fourier symbol is

$$
\theta_{pq}=2\arcsin\left[h
\sqrt{\sin^2(ap/2)+\sin^2(aq/2)+\sin^2(a(p-q)/2)}\right].
$$

The beat velocity uses the centered difference of these frequencies divided by $2a\delta$. In the long wave limit the speed unit tends to $h\sqrt2$ and $\omega=\theta/(ah\sqrt2)$ approaches $\sqrt{P^2+Q^2}$ for fixed windings. There is also a bandwidth limit. At fixed $P,Q,\delta$ the difference remains a secant. To get the derivative take the ratio $P/Q$ fixed, $\delta/Q\to0$, and $aQ\to0$. The symbol divided by $ah\sqrt2$ is $|k|(1+O(a^2|k|^2))$ with gradient error $O(a^2|k|^2)$ away from zero, by expansion of the three sines. Thus $\omega\beta=P$ in the derivative limit. The phase reading gives $Q\ell=\omega-P\beta$. It follows that

$$
\omega\ell=Q,\qquad \ell^2+\beta^2=1.
$$

For any finite secant on the ideal cone, $Q^2(\ell^2+\beta^2-1)=(P-\omega\beta)^2$. The negative residuals on the finite charts therefore resolve dispersion beyond the secant effect. These limit statements are for resolved Fourier components. Further refinement of local integer launches requires keeping rounding errors resolved, for example by increasing circulation scale. Only the four finite periods in the receipt were simulated.

## An electric relay that preserves the aperture readings

Each nonzero column has one silent arm. On a regular chart a plane wave parallel to an owner seam gives exactly zero electric reading on that seam. Its bordering faces have identical phase, so their contributions cancel at every step. The other two readings are opposite. This makes the silent arm useful.

The incoming directions reconstructed at 57 are

$$
n_0=(1,0),\quad n_1=(-1/2,-\sqrt3/2),\quad n_2=(-1/2,\sqrt3/2).
$$

Use the three windings $(f_0,f_0),(0,-f_1),(-f_2,0)$ with frequencies indexed by $(5,6,7)$, then repeat with $(11,7,3)$. On the receiver's three faces $(0,0),(-1,1),(0,1)$ take consecutive differences of the integer circulations. The sine launch gives the three distinct nonzero columns in the table exactly, in independently measured single-arm units. With this common orientation and a single incoming plane wave per nonzero column, each column selects a unique branch. The two waves overlap. The receiver sees their **sum** on three electric seams.

The first column is silent on the radial seam. In the scheduled observation window the radial reading is either zero throughout or it identifies the second wave. The receiver compares $E_1/E_0$ on that component to the pilots $2\cos\theta-1$. The nearer residual never exceeds 0.01 of the farther one. On the silent arm of the second wave, the first is alone. Subtraction now recovers both three-component readings. Only this protocol with the calibrated first mark and two distinct second frequencies is claimed.

For electric fields with the magnetic launch zero, the two-record analyzer is

$$
Z_j=\frac{E_{j+1}-e^{i\theta}E_j}{e^{-i\theta}-1}.
$$

Read the arrival amplitude in stationary pilot units, with the sign of the sine launch. Multiply by the phase advance between the two moving events, divided by $\theta\tau$. This is the signed **phase passage rate** relative to the stationary source. The denominator uses the separate hand above. It contains no inferred stress or Lorentz factor.

Each recovered column sums to zero. All three absolute minors agree. For a resolved wave in the derivative limit its rate multiplier is $D_i=(1-\boldsymbol\beta\cdot n_i)/\ell$. The nonblank gains are $D_0D_2$ and $D_0D_1$, respectively. Average over the two equal nonblank mask weights and the two drift senses. Using $n_0+n_1+n_2=0$ gives

$$
M=\frac{1-\beta_r^2/2}{\ell^2}.
$$

Thus if the reading is contracted as a stress tensor, the inferred pressure relative to the rest reading along the velocity is
$[(1-\beta^2)M-1]/\beta^2=-\cos^2\chi/2$ for angle $\chi$ to the radial arm. The comparison never uses this expression to calculate a crossing or a received rate.

## Measurements and counterchecks

At $N=4096$ the electric relay returned the following. The ideal radial gains at speeds exactly $3/5,4/5$ are $41/32,17/9$. The measured speeds and the finite symbol account for the small departures.

| Motion | Speed from wave crossings | Hand rate | Gain | Inferred pressure ratio | Held frequencies | Second sense reversed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Radial | 0.599811 | 0.800116 | 1.281055 | −0.499854 | −0.499856 | +0.500217 |
| Radial | 0.799427 | 0.600608 | 1.886331 | −0.499453 | −0.499456 | +0.501069 |
| Transverse | 0.599682 | 0.800160 | 1.561875 | +0.000548 | +0.000549 | +0.000548 |
| Transverse | 0.798777 | 0.601578 | 2.763223 | +0.000257 | +0.000258 | +0.000257 |
| Oblique, −30° | 0.599682 | 0.800160 | 1.351245 | −0.374528 | −0.374530 | +0.375624 |
| Oblique, −30° | 0.798777 | 0.601578 | 2.102072 | −0.374807 | −0.374807 | +0.375321 |

* Replace only the second wave by its negative spatial conjugate. The entire signed sine launch is identical. The cosine preparation changes. Reciprocal averaging now gives $(1+\beta_r^2/2)/\ell^2$. The last column tests the sign choice.
* Amplitudes alone give unit gain within $10^{-5}$. In a separate comparison, transmit one signed amplitude on each ray, then take the two minors containing the radial ray. Its rate gain agrees with the electric relay within $10^{-5}$. Dividing each rate by a contemporaneous pilot on its own ray recovers the original mark exactly. Turning that communication scheme through a right angle rotates the recovered pressure axis.
* The independent Fourier check predicts the recorded gains for every mask and both motion senses to $10^{-5}$ for both frequency triples. A separate two-dimensional periodic array checks the reduced circulation procedure.

The response is about comparing pairs of signed rates. The first pulse is common to every mask. Counting distinguishable trigger messages is a different measurement. Neither entropy per trigger nor the number of independent source records per moving interval follows from the determinant. The construction yields no third spatial bearing, no conservation test for the inferred stress, and no active coupling to a falling mass or an external light ray. OW-19 and OW-26 require a further implication to those observers' motion and light records.

## Replay

Run from the research repository with the sibling Collider and Node available.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.free_attraction.doppler
dir=model/candidate_laws/reciprocal_seam/openwave/row_26/free_attraction/doppler
python -B -m "$pkg.measure" --verify
python -B -m pytest -p no:cacheprovider -W error -q "$dir"
(cd Lean && lake env lean -DwarningAsError=true "../$dir/Crossings.lean")
~~~

The Lean file checks the algebraic clock and secant implications, electric minor identities, reciprocity, orientation control and pressure residual. The sampled wave traces, signal identification and limit argument are separate checks described above.
