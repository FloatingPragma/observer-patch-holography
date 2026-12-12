# One marked pulse, one hand and one release

**The seven-face source can give all four signs together.** On matched copies the marker moves inward, the nearer colour hand loses more phase, and the same signed pulse arrives later and turns inward. The comparison also separates this result from universal gravity. Changing just the receiver's common exchange reverses the optical responses while leaving the work, hand and marker unchanged.

[Pulse and stock paths](../NOTE.md) · [Source rate](../RATE.md) · [Calculation](read.py) · [Readings](readings.json) · [Independent tests](test_light.py)

## Fixed settings

A at the centre changes its addressed colour from blue to red on the c5 blank. B measures the [clock or marker](../../../NOTE.md) and a row of receivers records the [signed plane mark](../../../../beam/NOTE.md). Keep the same face pattern $F=8I-H$ at both contacts, where $H$ is the triangular Laplacian. A single lap uses the complete relative write $4F\delta_x$ in circulation units. Keep both exits. As in the [two-contact comparison](../../mixed/INDEPENDENT.md), the two colours have separate storage and swap in for their booked operations. Field propagation pauses during each word. Use independent choices among $D=3$ gateways, one for the local hand and two spare. The pilot couples at all three.

A positive ticket $+j$ uses $j$ laps and common exchange $\pi/2$. A negative ticket uses the same laps and $3\pi/2$. The colour exposure is always $\pm h$, $h=1/3$. We compare three choices.

* **Inverse** keeps the previous single inverse lap at A and B.
* **Forward reader** changes only B to one forward ticket.
* **Same draw law** uses an independent fair choice between $+1$ and $-2$ at each end. Two is the smallest second winding available for this equal-share test. The larger negative winding raises the sender's excess work. Its visibility at B is strongly suppressed. The additional choice is deliberate.

These are mixed derivatives in A's activation probability per count and B's probability per address and count at zero. The [finite polynomial identity](../Rate.lean) applied twice selects the terms with one operation at each end. The no-contact difference vanishes. A's two colours deliver identical mean current at any incident angle, so a later A cannot change a prior B's contribution to the mean signed mark. At equal count the magnetic shift is zero. A preceding A changes B's fluctuation reading even in the presence of the pilot, by the two-exit identity. No positive-rate steady emission or multi-hit linearity is needed.

## From two local readings to a propagation operator

Let $G_n(x)$ be the free response including $F$ at both contacts. Write $w_i=4|i|$, $\epsilon_i=\operatorname{sign}(i)$, $S=\sin h$, $C=\cos h$, $\kappa=18$, $V=0.8128883957$ for the shaped visibility. For one lag and receiver ticket $j$ define the loss of the mean cosine
$$
 U_j=-\frac S D V^{w_j^2}
 \mathbb E_i\big[\epsilon_i(1-\cos(w_iw_jG_n/\kappa))\big].
$$
The [two-exit calculation](../../mixed/NOTE.md) gives the fractional hand loss and the negative slope of the signed current
$$
 L=\frac{SC}{D h}\mathbb E_j U_j,\qquad
 \chi=\frac C{2\kappa}\mathbb E_j[\epsilon_j w_j^2 U_j].
$$
Sum these over available positive lags at every appointment. In a separate calibration a unit point circulation gives incident shaped field $b_1=-h(HF)_{00}=-6h$. One count after the encounter, the change of the central signed mark is $d_2=6h\,\chi_j(\kappa/w_j)\sin(w_j b_1/\kappa)$ for that receiver ticket. Thus B can recover each slope before averaging. The tests integrate both exit amplitudes and opposite pilot signs.

At appointment $x$ the incident mark is $(Fb)_x$, and the current it returns has shape $F\delta_x$. For the whole slab, setting $\chi$ to zero outside the allowed **centres** gives
$$
 J=-F\,\operatorname{diag}(\chi)\,F b,\qquad
 z_{t+1}=2z_t-z_{t-1}-hH(hz_t+J_t).
$$
Here $b$ is the blank signed magnetic trace and $z$ its change. The outer $F$ also writes beyond terminal rows. The calculation applies the two factors separately, pulling the final detector back by reciprocity. The tests instead inject the seven components of individual events directly, including both terminal rows.

For frozen spatially uniform $\chi$ the mode with stiffness $\lambda$ has $4\sin^2(\omega/2)=h\lambda[h-\chi(8-\lambda)^2]$ to first order. Consequently the long-wave fractional slowness slope is $N=64\chi/(2h)$. This is a local calibration in the slowly varying limit. In an inhomogeneous slab the exact operator above is necessary.

## How much optical change accompanies a clock change?

For the inverse sender and either single reader the local ratio is exactly $N/L=\pm64 D\,16/(4\kappa S)$ wherever $L\ne0$. In particular changing the sign of the reader preserves the entire clock and marker history. For the same draw law the ratio varies with signal. Its far horizontal limit follows from the [axis proof](../AXIS.md). Put
$$
 m_2=\mathbb E_i[\epsilon_i w_i^2],\quad
 J_2=\mathbb E_j[w_j^2V^{w_j^2}],\quad
 J_4=\mathbb E_j[\epsilon_j w_j^4V^{w_j^2}].
$$
The same proof before spatial differencing gives $\sum G_n^2\sim A_2/R$ and negligible fourth powers. For the sum over all lags,
$$
 R L\ \longrightarrow\ -\frac{CS^2m_2J_2A_2}{2hD^2\kappa^2},
 \qquad \frac N L\ \longrightarrow\ \frac{64D J_4}{4\kappa S J_2}.
$$
Here $A_2=115.75963658$. In the fair mixture $m_2=-24$ and $J_4>0$ since $16V^{48}<1$. This sign persists for nearby visibilities. The finite calculation separately checks the signs over all sampled appointments.

| Programme | A excess work | Limit of $R L$ | Limit of $N/L$ | Limit of $R^2$ times impulse |
|---|---:|---:|---:|---:|
| Inverse | 0.387786 | 0.056056 | −130.401 | −0.000073732 |
| Forward reader | 0.387786 | 0.056056 | +130.401 | −0.000073732 |
| Same draw law | 0.581679 | 0.042050 | +130.276 | −0.000055309 |

Work is outgoing field work per activated sender. The impulse uses a uniformly sampled address of the 121-site real packet at release, as in the [original reading](../NOTE.md). The velocity formula gives $h^2\sum_z q_z L_z/121$. For the derivative per address multiply this column by 121. The predicted slowness per clock loss is far from the factor two of the usual static weak Schwarzschild comparison in isotropic coordinates.

## One time and bearing from the same trace

Use the [previous independent schedule](../../mixed/INDEPENDENT.md) with the [same aperture](../../../../beam/NOTE.md). A may emit on paired counts −352 through 352 relative to launch. The plane of opposite signed marks starts at row $j=-40$ at count zero. Receiver centres satisfy $|j|\le40$, $|2i+j-40|<120$ on counts 0 through 352. B is at $(0,40)$, the blank impact is 20 face pitches, and the near hand is at $(20,0)$. All clocks use their own continuing records, paired by c3. Opposite launch signs identify the pilot to first order. Use the same causal width-48 filter for the intensity centroid and the transverse arrival slope. A negative angle is inward.

The unperturbed centroid is 196.3461 counts. With normalized blank intensity $y_n$ the endpoint hand gives $\delta T_B=\delta T-\sum_n y_n\sum_{i<n}L_i(B)$. This counts the varying loss from launch to each possible arrival on independently calibrated copies. The hand response to the weak signed mark itself is even. The aperture compares neighbouring traces on paired counts, with B's hand used for the elapsed-time reading.

| Programme | Near loss at launch | B loss at launch | Paired delay | B hand delay | Bearing, rad |
|---|---:|---:|---:|---:|---:|
| Inverse | 0.002714 | 0.001378 | −31.0872 | −31.3578 | +0.93575 |
| Forward reader | 0.002714 | 0.001378 | +31.0872 | +30.8166 | −0.93575 |
| Same draw law | 0.001859 | 0.001008 | +26.1335 | +25.9356 | −0.35373 |

These numbers are **slopes**. For a single random pair of appointments divide the timing and bearing by $705\cdot3{,}416{,}687$. In the last comparison this gives $1.077\,10^{-8}$ hand counts and $-1.469\,10^{-10}$ radians. The marker's four launch comparisons at radii 16, 32, 48 and 64 are all inward. These are predictions of ideal ensemble means. No measurements at this resolution are claimed.

## Extending the lead

Take the plane limit and the rate derivatives before sending the lead to infinity. At fixed aperture and travel time the resulting summed response is independent of the absolute launch count. Compute every cosine through lag 704. At each address use the [independent Parseval integral](../NOTE.md#independent-finite-distance-calculation) for the remaining square sum $P$. Replacing the remaining cosine differences by their quadratic terms costs at most $(w_iw_j/\kappa)^4 P^2/24$ per ticket pair. Take absolute weights through the clock and both aperture readers.

| Programme | B hand delay | Cosine bound | Bearing, rad | Cosine bound |
|---|---:|---:|---:|---:|
| Inverse | −31.71582 | 0.00156 | +0.93845 | 0.000058 |
| Forward reader | +31.17166 | 0.00156 | −0.93845 | 0.000058 |
| Same draw law | +26.20165 | 0.00664 | −0.35575 | 0.000244 |

Numerical integration errors are separate. Changing quadrature order from 224 to 288 gave absolute-weight differences under $1.4\,10^{-10}$ counts and $6.6\,10^{-12}$ radians. This is a refinement check. The mixed programme's cumulative response is positive for both local coefficients throughout this slab in both tests. Individual lag contributions can reverse sign.

**Scope.** The same commissioned programme and source preparation give the four desired signs on independent reading copies. The hand and marker determine neither the optical sign nor its normalization. Selecting a common physical receiver, accounting for the source's activation and inertia, and establishing a common gravitational metric remain open. The infinite-lead calculation describes the slope at zero rate. It gives no steady state at finite positive rate.

Run from RER alongside the Collider checkout.

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.flower.light
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m "$p.read" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
~~~
