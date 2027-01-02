# Can two different clock rotations still give a gravitational test?

**2a and 2b · OW-27 · Conditional.** Yes, if a measured correlation stays away from zero and the first probe's determinant phase is stable. We can drop the assumption of identical doublet rotations in the [four simultaneous readings](TRACE_CLOCK.md). A second measurement can use the [directions of massive probes](PILOT_BEARINGS.md) to predict a phase with one hold withheld. This links the microscopic and macroscopic descriptions on a common comparison.

[Replay](mixed_phase.py) · [Actual seven histories](SEVEN.md) · [Scalar shift control](TRACE_CLOCK.md#what-still-imitates-gravity)

## Four binary results per shot

Keep the randomized settings, independent detections conditional on the shot, common sampling distribution across settings and three-level apparatus of [the binary experiment](TRACE_CLOCK.md#four-split-paths-and-only-binary-detections). Slots 1 and 2 each receive a pure input in the excited doublet. Slots 3 and 4 receive the isolated reference level. Denote the four complex estimators by $X_j=2 e^{-i\chi_j}D_j$ with $D_j=\pm1$ and independent uniform quarter-turn choices for $\chi_j$. On a given shot let their conditional means after averaging the phase choices be

$$
c_1\langle u|A|u\rangle,\quad c_2\langle v|B|v\rangle,\quad c_3,\quad c_4.
$$

The two relative doublet unitaries A and B may differ and vary across shots. Let $z=\det A$ be fixed within this exposure. Each scalar has modulus at most one. Require $c_1\overline{c_3}$ real on each shot. The amplitudes can differ. Slots 2 and 4 can even have unrelated phases.

For each axis x, y, z of the doublet take the two Pauli eigenstates. A **same** pair uses equal signs, an **opposite** pair different signs. Average both choices of the first sign with equal weights. For each row add the x and y averages and subtract the z average.

| Reading | Product to average | x and y | z |
|---|---|---|---|
| U | $X_1 X_2 \overline{X_3 X_4}$ | opposite | same |
| V | $\overline{X_1} X_2 X_3 \overline{X_4}$ | same | opposite |

Then **$U=zV$**. Test that the measured complex V is bounded away from zero before dividing.

**Proof.** Write $A=aI+\mathbf b\cdot\sigma$, $B=dI+\mathbf e\cdot\sigma$. The first sign average on axis j gives $ad-b_j e_j$ for opposite signs and $ad+b_j e_j$ for equal signs, apart from the scalar factors. Both sign choices are essential when A and B differ. Hence the first row produces

$$
ad-\mathbf b\cdot\mathbf e
=\tfrac12\{\mathrm{tr}(A)\mathrm{tr}(B)-\mathrm{tr}(AB)\}
=\tfrac12\det(A)\mathrm{tr}(A^\dagger B)
$$

by the two by two adjugate formula. Conjugating the first expectation and reversing the pairings gives $\bar a d+\overline{\mathbf b}\cdot\mathbf e=\mathrm{tr}(A^\dagger B)/2$ in the second row. The two scalar factors $c_1c_2\overline{c_3c_4}$ and $\overline{c_1}c_2c_3\overline{c_4}$ coincide. The identity therefore survives any common sampling of the shot variables under the stated conditions.

**Failure controls.** A fair independent sign on B can make both averages vanish. A quarter turn on the third scalar alone changes the ratio by a factor of $-1$. If the scalar phase difference between slots 1 and 3 is constant instead, it adds twice that difference to the phase. A setting offset that stays fixed across hold lengths cancels below. A changing offset can mimic the signal. With variable determinants this ratio of complex averages need not be in the unit disk.

If the complex errors on U and V are bounded by $e_U,e_V$ and $|\widehat V|>e_V$, the phase error in chord distance is at most $(e_U+e_V)/|\widehat V|$ before any systematic bias. For each row an error e on each of the six input-pair means contributes at most $3e$. Project estimates onto the closed disk for use in products. Projection cannot increase the distance to the true unit phase.

## Predict the sixth phase without a vacuum profile

Use [the seven allocations](SEVEN.md) of opening 1486. On each priority the report at observer 3's receipt 28 separates the three totals 144, 147 and 150 at 40, while 19 counts 198. Label the classes a, b and c. Use matched copies with independent checks of pooling, stationarity and the launch and reunion procedures. The counts label trials. No square-root clock law is needed.

On each class send two massive pilots at calibrated distinct local speeds from 19 to the sphere of 40. The [two-speed comparison](PILOT_BEARINGS.md#two-speeds-determine-the-rate-without-that-rule) gives $x_i=1/N_i$, the rate of 19 relative to 40. Require direct crossings and the same comparison during the clock experiment. Form $s=(x_b-x_c)/(x_a-x_c)$ where the denominator excludes zero and $0<s<1$.

For hold length t on 40, require $z_i(t)=\exp(i[d_i+f(t)+\Omega x_i t])$ as in [the held phase test](TRACE_CLOCK.md#a-prediction-on-the-repair-records). The unknown common function and class offsets cancel, so

$$
z_b(T)=z_b(0)\,z_a(sT)\,\overline{z_a(0)}\,\overline{z_c(sT)}\,z_c(T).
$$

Use the five products on the right to predict the sixth. Sum the individual complex error bounds for a comparison. Uncertainty in the holds and in the transfer from the pilot readings needs a separate phase bound. This test still needs control of the trace shift in the doublet generator. A differential scalar shift can imitate a gravitational signal even with a perfect determinant measurement.

Run **python3 -IBS mixed_phase.py** here. The reader checks the receipt classes, 1,344 synthetic comparisons with nonzero denominator, 960 blind comparisons, a relative phase error and a synthetic held phase. The binary fringe means use direct sums over both outputs and all four phase settings. Neither the coherent apparatus nor the free pilot bearings have been measured in these histories.
