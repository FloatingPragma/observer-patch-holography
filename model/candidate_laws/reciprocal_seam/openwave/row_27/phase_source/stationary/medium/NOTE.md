# A weak exterior medium can slow a wave and turn it inward

**The source changes the response of material at distant stations.** A local contact with three exchange routes converts that change into a reduction of the magnetic restoring term. Its leading fractional speed change falls as inverse range. A closed circulation by itself gives an inverse cube. A dark copy, a reversed drive and two equally heavy sources distinguish this effect from ordinary gravity.

[Design](DESIGN.md) · [Apparatus and calculation](response.py) · [Local readings and ray forecast](response.json) · [Independent checks](test_response.py) · [Derivation of both powers](LIMIT.md)

## The comparison

Use station A and its [weighed neutral group](../../../../row_26/vacuum_release/retarded/groups/NOTE.md). A drives all contacts with the same smooth schedule as in its release comparison. Keep its repeated isolated-phase correction, source rate $\epsilon$, transverse reference, chart and field clock. A [parked chart](../../../../row_26/vacuum_release/retarded/optical_recoil/NOTE.md) transfers an independent weak pulse identically for the two source settings. Here remote matter may exchange during propagation. These are new simulated comparisons on a regular chart.

Outside A, six observers share a hexagonal face $f$. Choose a corner uniformly and pair it with the neighbour directly outside. Put a lower and a colour in a balanced, real positive superposition of their two orders. Put two other colours at locations paired by inversion about the midpoint of that contact. The [coordinates](response.py) keep all five other face owners in the upper single. Inversion gives equal isolated energies. No pair phase correction at this station is needed.

The observers can measure three odd probabilities. For the first they use the outward exchange. For the others a sequence of full swaps takes the inside stock around the face, the holders apply the outward exchange, then undo the entire tour. There is no field step within this appointment. Diagonal terms are constant on these equal loads. The full-swap phases of a tour and its inverse cancel. The seven [electric writes](response.json) for a colour inside first are

$$
 p d,\qquad p(d+l),\qquad p(d-l),\qquad p=-4 .
$$

Here $d$ is the outward unit link and $l=C_f$ is the oriented face circulation. The reverse order gives the negatives. The same preparations support all three readings. A weak contact has the same two electric alternatives, with the zero write on its unswapped arm. Measure the swap visibility $V=1-2P_{\rm odd}$ on fresh copies. In isolation these values are $F,FL,FL$ with $F=0.96051418$ and $L=0.55756971$. Reflection through the outward link makes its transverse covariance with $l$ zero.

Use signed exchange exposures $\lambda(2L,-1,-1)$ on these three routes. The ratio is set in isolation. The negative signs require inverse exchange operations, obtainable by the periodic unit-gap hand with the field step held. They can also be implemented for the derivative by contrasting two positive schedules. The latter compares two optical experiments. It does not implement a single medium. A uniform density $\rho$ here means the derivative in the probability per face of placing this cell. Start in a bounded region, insert **one** cell at a time and sum its changes. Overlaps and the interaction of two medium cells have no first-order weight. Only after taking the derivative may the region grow. Linear order in $\lambda$ similarly sums single appointments. This gives the mixed coefficient in $\rho\lambda\epsilon$. There is no claim at fixed nonzero density or exposure.

## What light measures

With a tagged signed pulse let $U_n=h\sum_{j<n} E_j$ be its integrated electric field, $h=1/3$. Set the initial magnetic perturbation to zero, so that $B_n=-C^\top U_n$. For a write $k$ the pulse changes the exchange phase by $-k^\top U_n/\kappa$, with $\kappa=18$ in the [two-write calibration](../../README.md#why-the-pilot-readings-suffice). The real part of the two-word coherence is $V/2$. Keeping all exits gives the electric current derivative $-V k k^\top U_n/(2\kappa)$ per exposure and unit incident amplitude. Subtract both the unilluminated trial and the parked source. Hold the pulse outside the source's causal reach throughout. The incident displacement then commutes through every prior source appointment. With $\dot V$ denoting the source-rate derivative, the remaining current coefficient is

$$
 J=-\frac{p^2}{2\kappa}\left\langle
 2L\dot V_0 dd^\top
 -\dot V_+(d+l)(d+l)^\top
 -\dot V_-(d-l)(d-l)^\top
 \right\rangle U_n ,
$$

where brackets average the six outward contacts. A gate at comparison $n$ contributes $hJ$ to
$U_{n+1}-2U_n+U_{n-1}=-h^2 CC^\top U_n$. The positive $ll^\top$ term reduces the restoring coefficient. The [limit](LIMIT.md) gives the local increase in index relative to the unperturbed speed $c=1/\sqrt6$,

$$
 \eta=\frac{p^2}{4h\kappa}\left\langle\dot V_++\dot V_-\right\rangle
      =\frac{m D}{R}+o(R^{-1}),\qquad
 D=\frac{p^4 FL A_s\pi K^2}{16h\kappa c}
   =2.81405873\times10^{-4}.
$$

Here $m=1,2$ counts identical source groups, $R$ is in face pitches and $A_s=5.89539935$ is the [independent electrical scan](../../../../row_26/vacuum_release/retarded/groups/SCANS.md). The inverse-range coefficient depends on the apparatus. In particular changing the sign of all three exposures reverses it. Dephasing the pair suppresses it since neither order has an interfering partner. A straight contact alone leaves a term proportional to $dd^\top$ at order $R^{-1}$. That changes the dispersion differently.

## Local tests

At each appointment send real and imaginary quadratures of the same small circulation pattern on the centre and six neighbouring faces. For incident direction $k$, give face $y$ the complex weight $e^{ik\cdot y}$ and take $U=C$ times these weights on the tested links. This can be launched one comparison earlier by electric loops of amplitudes divided by $h$. The calculation uses the infinitesimal illumination limit. The detector projects the emitted electric field back onto those weights. Sum the two real quadrature readings and divide by $2h|l^\top U|^2$. This retains the edge and cross terms as well as the scalar. Use six bearings 30° apart at $|k|=0.3$ radians per pitch. The largest fractional difference from $\eta$ among 168 projected readings is **0.801% or less**. The [test](test_response.py) independently projects the full operator in face coordinates.

| Wait | Source groups | Range | Local $\eta$ | $\eta R/(m D)$ | Pure loop / inverse cube |
|---:|---:|---:|---:|---:|---:|
| 334 | 1 | 32 | $8.78078\,10^{-6}$ | 0.99850 | 1.02966 |
| 334 | 1 | 64 | $4.40227\,10^{-6}$ | 1.00121 | 1.00592 |
| 392 | 1 | 32 | $8.71665\,10^{-6}$ | 0.99121 | 1.02966 |
| 392 | 1 | 64 | $4.40218\,10^{-6}$ | 1.00119 | 1.00616 |
| 392 | 2 | 32 | $1.70780\,10^{-5}$ | 0.97101 | 1.28263 |
| 392 | 2 | 64 | $8.88239\,10^{-6}$ | 1.01006 | 1.06098 |

The scalar ratios over all seven positions and both waits are 0.9912–1.0025 for one group and 0.9710–1.0231 for two. Changing the covariance extrapolation at the first wait moves the index by less than 0.022%. This checks numerical sensitivity and supplies no physical resolution estimate. The [equal-inertia sources E and F](../../../../row_26/vacuum_release/retarded/groups/MATCHED.md#keep-the-centre-fixed-in-each-trial) each have translation inertia 72 and rim work $21/8$. At 64 pitches their single-group index ratios F/E are 1.49321 at both waits. Their independent electrical scans predict $121/81$ asymptotically. Halving all source coherences halves the response while doubling the translation inertia. Changing receiver winding in the original release apparatus has no role in this optical test. A source mixture preserving each nearest correlation gives the same linear response.

## One pulse, two predictions

In the geometric optics approximation use exterior stations at $x=-s$ and $x=s$, initially a distance $b$ above A. The sender launches a narrow band packet horizontally. An array at $x=s$ compares the passage time and outgoing wave normal of the same packet, with its own field comparison count paired to the sender's by c3. Calibrate both on copies with the same medium and zero source drive. For a single source, integrate the first-order slowness and the downward transverse gradient of the index along the unperturbed segment. This forecasts

$$
 \Delta T=\frac{2D}{c}\operatorname{asinh}(s/b),\qquad
 \Delta\theta_{\rm inward}=\frac{2Ds}{b\sqrt{b^2+s^2}} .
$$

Use $s=b/8$, so the flight takes about $0.612b$ comparisons. Take the launch after the source plateau reaches the segment and leave the weak source running. For $b$ large the packet can pass before any part of its illumination reaches A, since the microscopic bound is one face per comparison. For the illustration $b=48,s=6$ the coefficients are **+0.00017188 comparisons and +0.00000145434 radians inward**. These are evaluations of the leading formulas. They are not a finite packet replay at those distances. The approximation requires a wavelength large compared with one pitch and small compared with the span of the segment. The aperture and packet must also be chosen accordingly.

No speed change arises here in the absence of the programmed exterior material. The time conversion, passive selection of a medium and the inference of a common gravitational metric remain open. The recorded local pilot response, the large-distance calculation and the conditional ray forecast answer different questions.

Run from RER.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium
python -B -m "$m.response" --verify
d=model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/medium
python -B -m pytest -q -p no:cacheprovider -W error "$d"
~~~
