# Does the entropy reading weigh each material contact?

**Yes, for variations at fixed vacancy probabilities.** The [five observers](../README.md) can predict the change in the generator of any local material exposure. They can also reconstruct it by kicking each of the two mobile labels. Changing the vacancy probabilities requires extra terms that the same observers can measure. A proper clock interpretation requires further calibration.

[Predictions](readings.json) · [Replay](measure.py) · [Independent checks](test_stress.py) · [Lean identities](Temporal.lean)

The preparation, c5 fields and unit-gap hand follow the [ten-word release](../../RELEASE.md). The replay verifies the Level 4 archive and manifest of 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. These are commissioned comparisons.

## What weights measure

Write $H_e=(1-S_e)/2+8(L_i-L_j)^2$ for the full material generator of contact $e$. Change its exposure factor to $1+\epsilon w_e$. The derivative of the Hamiltonian with respect to $\epsilon$ is $\sum_e w_e H_e$. Equivalently the time part of the material action $-\int dt\,\sum_e (1+\epsilon w_e)\langle H_e\rangle$ has that negative derivative per unit exposure, with the history held fixed. This defines the measured time variation in hand units. An interpretation as variation in proper lapse would need that clock relation independently.

For the opening isometry $J$, let $K_e=J^\dagger H_eJ$. The compressed first derivative is exact. At zero exposure a single insertion in any of the $N$ appointments is sandwiched between $D^jJ=J$ and $J^\dagger D^k=J^\dagger$ after removal of the common field phase. The sum cancels the factor $1/N$. No long-time projection or final selection enters this statement. Of the ten potentially active contacts only nine touch occupied sites on each word. A swap leaving the ten still contributes its diagonal half. The four occupied outward contacts lead outside and every other off-rim contact acts trivially at the opening.

Let $v_i$ mark the vacancy at cyclic station $i$. With $p_i$ the odd probability on the rim contact from $i$ to $i+1$,
$$
 \langle K_i\rangle=p_i+8\langle v_i+v_{i+1}\rangle,\qquad
 \langle K_{i,\rm out}\rangle=\tfrac{17}{2}(1-\langle v_i\rangle).
$$
The extra terms sum to 50. At the uniform reference the binary entropy derivative is $\dot S_i=b\dot p_i$, $b=\log(3/2)$. Thus for arbitrary rim weights $w$ and outward weights $u$,
$$
 \dot E_{w,u}=\sum_i w_i\dot S_i/b
 +\sum_i[8(w_i+w_{i-1})-\tfrac{17}2u_i]\,\delta\langle v_i\rangle .
$$
This holds for all traceless Hermitian changes. With finite contrasts use the reference modular reading in place of the derivative of entropy. The same response applies to a chosen time-dependent exposure at each instant of the reduced comparison. The weights are independent test settings. This result does not select a spatial kernel.

## Independent measurement and control

For either label $q$ the opposite phase impulses of the [motion experiment](../README.md#measure-the-energy-from-motion) at owner $i$ return $r_i=(x_{i-1,q}+x_{i,q})/2$. On the odd rim
$$
 x_{i,q}=r_i-r_{i-1}+r_{i-2}-r_{i-3}+r_{i-4}.
$$
Use the two recovered transfers and the quiet pair probability $Q_i$ to obtain $p_i=(1-Q_i-x_{i,1}-x_{i,4})/2$. Compare weights $(1,2,3,4,5)$ around the rim and $(5,4,3,2,1)$ outwards.

| Opening contrast | Total work | Weighted work | From finite kicks |
|---|---:|---:|---:|
| Positive minus negative pair at hole 0 | −0.962086 | −2.886257 | −2.886188 |
| Same at hole 256 | −0.962086 | −3.848343 | −3.848251 |
| Vacancy exchange pair $L_0,R_4$ | −0.997587 | −4.987936 | −4.987815 |
| Sharp $L_1$ minus $L_0$ | 0 | −16 | −16 |

The last comparison gives only −0.5 from the weighted parity change alone. The extra terms give −15.5. For the real inputs here, the finite kick means use exposure 0.01 with $2^{32}$ field steps. The [rate error](../README.md#measure-the-energy-from-motion) is below 0.000256 per site per input. Two inputs, five terms in the alternating sum and rim weight sum 15 give at most 0.0384 in the last column, conditional on exact mean and population readouts.

## Conserved quantity and current

Under the reduced motion $K=\sum_e K_e=52I+B$, the rates obey $\partial_t\langle K_e\rangle=\sum_f\langle i[K_f,K_e]\rangle$. The two directions cancel pairwise. Weighting the sum gives the exact continuity identity with weight differences. Constant weights conserve total energy.

This current belongs to the reduced description. On the disjoint contacts 0–256 and 512–768 the full material terms commute, while the reduced current has operator norm $F_1F_4/4=0.23994108$. A two-hop path can go through an omitted alternative. For $P=JJ^\dagger$ the difference between the full projected commutator and the commutator of projected terms is $PH_f(1-P)H_eP-PH_e(1-P)H_fP$. Lean checks this decomposition, the five-term inverse and the weighted correction. The replay checks the operators.

We have the temporal material response on the chosen clock. The complete stress needs independently justified proper units, spatial variations and the field and support ledger. No conservation of the full alternating material and field action follows here.

From RER run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.stress.measure --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/stress
~~~
