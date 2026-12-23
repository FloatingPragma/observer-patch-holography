# Can another instrument read the same step?

**Question 2a.** This [planned follow-up](TRANSFER_PLAN.md) uses the [384 matched pairs](README.md) with the same Spindle and Loom manifests, receivers 0 and 319, and initial contrasts. The field step is already measured and the hand rate per field unit is supplied. The final law remains open.

Read the sign of a triggered hand at the first active report. Start it at the reset vector. Separate its triplet into the fixed axis and orthogonal complement, keeping the doublet as the third summand. Apply each contact turn, and when the transaction calls for exchange, transport each summand to the receiving home. The only required links are the first ones prepared by the opening contrasts. Retain the exchange count of the hand that actually arrives at the analyser. Each component acquires just one free phase at the start. In the [resulting projection](transfer.py) the probability of a positive sign at setting $h$ is
$$
 p_i(h)=\left|\sum_{j=1}^3 c_{ij}e^{-i\omega_j h}\right|^2 .
$$
Use $\omega=(\pi/2)(0,1,(3+\sqrt5)/2)$ on Spindle and $(\pi/2)(0,0,1)$ on Loom. These are engineering calibrations in the experiment. No sign direction enters a coefficient. The field detector and hand errors belong to separate streams, and the hand sign has no effect on a reset or on the stopping decision.

Use $h_*$ from the field measurement. Assign $w_i=p_i'(h_*)$ and form the weighted count $S$ of positive signs. The prediction is $M(h)=\sum_i w_i p_i(h)$. Under the stated independent sign model, conditional on the field record and settings, Hoeffding's inequality gives
$$
 |S-M(h)|\le \sqrt{\log(2000)\sum_i w_i^2/2}
$$
except with probability at most 0.001 at the true setting. The eight allowances add to 0.008. The signs in a pooled comparison include the signs in its three parts. The pooled result is no independent repetition.

For an interval check form $D_{jk}=\sum_i w_i\overline{c_{ij}}c_{ik}$. Evaluate the finite sum $M(h)=\sum_{jk}D_{jk}e^{i(\omega_j-\omega_k)h}$. Cover $[0,\sqrt{1/2}]$ with 100,000 equal cells. Add the cell half-width times $\sum_{jk}|D_{jk}|\,|\omega_j-\omega_k|$ to the allowed deviation at the midpoint and add $10^{-7}$ for numerical evaluation. The derivative bound covers every point of the cell. The numerical margin is an assumption. The [checks](test_transfer.py) also compare coefficients with the existing polynomial reader and differentiate by finite differences on an archived settlement.

## Which readings agree?

The midpoint from the field is 0.33964 rounded. The [weighted counts](transfer.json) agree with its prediction in all eight comparisons. The largest deviation divided by its allowance is below 0.79. The step $1/3$ is retained and a zero turn is excluded in every comparison.

| Route | Signs per law | Spindle retained step | Loom retained step |
| --- | ---: | ---: | ---: |
| No exchange | 6,070 | 0.3072–0.3730 | 0.2625–0.3945 |
| One exchange | 41,651 | 0.3233–0.3505 | 0.2908–0.3455 |
| At least two exchanges | 11,054 | 0.2941–0.3578 | 0.2729–0.4030 |
| All routes | 58,775 | 0.3242–0.3475 | 0.2986–0.3457 |

Intervals are rounded outwards. Intersect all four comparisons within each law with the common range of the two field blocks. Spindle retains 0.3261 to 0.3475 and Loom 0.3261 to 0.3455. This uses a common step within each law. The four field allowances and the eight hand allowances together total 0.012, under the detector assumptions and numerical margins. The two laws share the field observations.

## 2b · Physical interpretation

The first free turn occurs before any transfer. The field step is inferred from the change between the first and second reports. Identifying their durations is a hypothesis tested through the prescribed clock rates. Reading exchanged hands tests transport and compatibility with that hypothesis. An exchange count supplies no length of a trip. In particular this experiment gives no time dilation measurement. Rescaling the hand rate changes the time inferred from these same signs. A separate range and clock comparison remains necessary for a claim about proper time. The final law remains open.

~~~sh
python -B -m model.candidate_laws.unison_spindle.relative_orientation.transfer "$REPEAT"
~~~
