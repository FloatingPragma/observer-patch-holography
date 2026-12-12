# Does the optical response predict the pull better than the total energy?

At four regular hexagons near the Level 4 pentagon the observers can measure a scalar $V$ with separate light pulses before they introduce a charged tag. **Its slope predicts the leading inward acceleration on the smooth cone.** The radial comparison at the two inner test positions on the sphere overpredicts the scaled response by 3.2–3.5%. Changing the number of wedges in a separate disc gives an optical ratio of 2.833, compared with 2.909 for motion and 1.986 for the [total field energy excess](../energy/). The sphere discrepancy exceeds the counter and filter bounds.

[Acquisition](scalar.py) · [Readings](scalar.json) · [Tests](test_scalar.py) · [Derivative and normalization](SourceLaw.lean)

## Measure the scalar without a moving probe

Use the same fully enrolled Level 4 sphere as the [six-site release](../cone/). Faces 4, 9, 43 and 21 are at depths 2, 4, 6 and 8 on one bisector from face 0. The release and archive hashes are in the receipt. The new pulse comparisons are simulations on the archived wiring. Keep the c2 step, c3 calendar, c4 action and c5 radiative preparation.

* At each face send the six signed unit crossings one at a time. On each occasion use only the emitting seam's own mean electric returns. The [previous pulse filter](../../../row_27/pentagon_light/local_response/) gives six single-crossing costs $K_i$. It reads $1/\Omega$ on positive modes and zero on the static component, with $\Omega=\sqrt{\lambda(1-\lambda/36)}$.
* Add the six crossings coherently as a single circulation. The linear field update lets the program sum the six traces before applying the loop counter. Read the central magnetic mean $B_f(n)$ and use the same filter on $z_n=1+\frac13\sum_{j=1}^n B_f(j)$. This gives $P_f=[1/\Omega(M)]_{ff}$ for $M=A^{-1/2}C^TCA^{-1/2}$. Indeed the electric field is $Cz$ with $z$ initially the unit face vector. Updating $z$ by $B/3$ gives the usual second-order recurrence with $A^{-1}C^TC$, similar to $M$ by a diagonal change of basis. That similarity leaves each diagonal return unchanged.
* Form $V=12P_f-4\sum_i K_i$. This compares two local responses to disturbances. It does not use a two-hop overlap, release position histogram or fitted strength. The [material comparison](../clock_gradient/) tests the exact packet formula separately.

## Derive the coefficients

In the [smooth cone calculation](../cone/README.md#analytic-long-wave-prediction), let $H(x,y)$ be the cone-minus-plane correction to the inverse-power kernel. Evaluate derivatives on the diagonal after taking the indicated partial derivatives. At leading order the two changes are

$$
 \delta P=-\tfrac32\Delta_y H,\qquad
 \delta\sum K_i=3\,\partial_x\cdot\partial_y H .
$$

The first relation uses the long-wave stiffness $-(3/2)\Delta$. The second follows by expanding each single-edge difference in both arguments and summing the six unit-direction outer products, which give $3I$. Since the kernel is symmetric and $\Delta_xH=\Delta_yH$ by heat evolution in either argument, radial differentiation on the diagonal doubles the corresponding partial derivative of each trace.

Write $a=\partial_{x,n}\Delta_y H$ and $b=\partial_{y,n}(\partial_x\cdot\partial_y H)$ along the outward unit direction $n$. Then $P'=-3a$ and $(\sum K_i)'=6b$ for the leading correction. The [six-direction theorem](../cone/Cone.lean) gives the inward contraction $(9a/4+3b/2)/12$. This equals $-V'/192$. With that normalization, 12 and −4 are unique among linear combinations that match each derivative separately.

For angle $2\pi/p$, put $g=(\sqrt3/2)/(2\pi(3/2)^{3/2})$. In the smooth image formula, $\Delta_y H$ and the mixed trace have integrands $-g/(2R\cosh(u/2))$ and $-g\cosh u/(2R\cosh(u/2))$ against the same angular weight. Thus

$$
 \delta V = gJ(p)/R,\qquad
 a_{\rm in}= -\frac{\alpha e^{-\alpha K_2}}{192}\,\partial_R\delta V
            = \frac{\alpha e^{-\alpha K_2}g}{192}\frac{J(p)}{R^2}
$$

to leading order, with $\alpha=q^2/(4\kappa)$, flat two-hop cost $K_2=0.543868239$ and the [angular integral](../cone/measure.py) $J$. This is an independent scalar prediction on the stated smooth branch. Lean checks the derivative combination, uniqueness, image coefficients and two-radius cancellation given their hypotheses. The kernel and continuum transfer assumptions remain those of the cone calculation.

## Check finite records

For a pair of radii $l,r$ on either side of each test position report

$$
 Q=\frac{V(l)-V(r)}{g(1/l-1/r)}.
$$

This removes a constant offset and returns $J$ exactly for a constant plus $gJ/R$. The comparison column divides the previously calculated $R^2 a_{\rm in}$ by the flat prefactor $\alpha e^{-\alpha K_2}g/192$. The earlier results were known when designing this test.

| Sphere depth | Pulse $Q$ | Colour | Weak lower |
|---|---:|---:|---:|
| 4 | 3.44896 | 3.33964 | 3.34252 |
| 6 | 2.86231 | 2.76560 | 2.76760 |

The [receipt](scalar.json) also gives the ordinary finite difference per unit radius. Applying that interval average directly at the midpoint overshoots the colour acceleration by 37.7% and 16.4%. The inverse-radius comparison tests the analytic profile. It does not establish that profile on a finite sphere.

The electric and loop counters have divisions $10^{-10}$ and $10^{-12}$. Over 2,240 records the latter causes at most $2240/(6\cdot10^{12})$ error in $z$. With the [filter bounds](../../../row_27/pentagon_light/local_response/README.md#finite-frequency-range-and-error), including the coefficient norm below $400/3$, the error is below $7.58\times10^{-7}$ in $V$ and 0.00014 in either $Q$. This covers truncation and mean counter rounding only.

For the [wall-20 control](../energy/) subtract the six-wedge reference and evaluate the same scalar directly from its positive modes. At depth six the four- and five-wedge values are 6.04825 and 2.13508. The colour comparisons are 5.76454 and 1.98184. Neither an area deficit alone nor the total c5 energy captures this change. The local gradient improves the prediction while retaining a finite discrepancy.

**Physical scope.** $Q$ measures a property of optical correlations near a specified receiver. The two test intervals do not return one conserved mass. No argument here identifies $V$ with a regional modular Hamiltonian, proper area or an active ordinary mass. The probe factor depends on charge and preparation. The measured gradient alone therefore supplies no universal Newton constant.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
D=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/source_law
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.source_law.scalar --verify
python -B -m pytest -p no:cacheprovider -W error -q "$D"
proof="$PWD/$D/SourceLaw.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$proof")
~~~

The replay needs the sibling Collider. The Lean check uses mathlib with its calculus modules built. The local RER cache lacked these modules, so the successful check used the same Lean 4.29.1 toolchain in the sibling `../everything-settles/Lean` directory.
