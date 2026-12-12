# What happens if the field takes one more step?

**One additional field comparison changes the stopped tag's current outward** in the high-minus-low source response at all 24 settings, on both regulators. The [cold release](../DESIGN.md) measures an inward initial acceleration with field advance parked. The two readings use different clocks.

A runs the same weak source schedule. B sets the tag's phase and stopping kick for its own record $T$ as in the [original scan](../measure.py). On matched copies read the instantaneous tag velocity by opposite terminal kicks. On the second set leave B's material parked for one more c2/c4 field comparison, then read velocity in exactly the same way. Keep the original preparation and stopping kick. No new source operation in that last slot can have reached B. Count all landings. The recorded change is the derivative at zero drive of the high-minus-low velocity difference, per unit source work, between these two trials.

| Spacing | Tag charge | Parked inward acceleration | Inward velocity change after one field step |
| ---: | ---: | ---: | ---: |
| 42 | −3 | +1.108 × 10⁻⁷ | −1.051 × 10⁻⁶ |
| 55 | −3 | +6.458 × 10⁻⁸ | −2.071 × 10⁻⁷ |
| 42 | +1 | +1.308 × 10⁻⁸ | −5.932 × 10⁻⁶ |
| 55 | +1 | +7.623 × 10⁻⁹ | −1.775 × 10⁻⁶ |

The table uses width 5.25, $T=334$ and the fine regulator. The two columns measure face pitches per squared exchange exposure and face pitches per exchange exposure respectively, in the same source normalization. The [simulated means](readings.json) also give the transverse response and the ordinary blank drift. For example, in the third case the blank drifts outward by 0.0005834 before comparing source settings. It is excluded by the source contrast.

## Keeping the original phase setting

The [replay](measure.py) reuses the retarded kernel and the initial kicks $k$ and their source derivatives $k'$. For a bond $i\to j$ let $d=x_j-x_i$. In the one-hop complex convention the factor is $e^{i k\cdot d}$ and a ket picks up $e^{-iV}$ per free step. The isolated tag phase is compensated through $T$ only. At $T+t$ restore
$$
 e^{it(V_i-V_j)},\qquad V_i=\frac{q}{54}\sum_a q_a G(i,a)+\text{constant},
$$
where $a$ runs over the three fixed companions and $G$ is the owner inverse Laplacian. Write $b_t$ for the blank one-hop comparison and $r_t$ for its source derivative as returned by the original reader at $T+t$. With the reader's weights $w$, the velocity response is
$$
 v'_t=\sum w d\,\operatorname{Im}\!\left[
 e^{i(k\cdot d+t(V_i-V_j))}(r_t+i(k'\cdot d)b_t)\right].
$$
The stopping scan gives $v'_0=0$ to numerical tolerance. The inward change is $(v'_0-v'_1)_x$. Replacing it with $(v'_{-1}-v'_1)_x/2$ changes the fine result by less than 0.5%. Compensating through the extra step changes it by less than 0.021%. The [tests](test_step.py) check the electrical phase against the full quadratic price and the current sign against a two-position commutator.

For a continuous generator $D+\lambda M$, with field generator $D$ commuting with position $Y$, material generator $M$ and $V=i[M,Y]$, the acceleration would be $\lambda^2 i[M,V]+\lambda i[D,V]$. The extra comparison tests the change of $V$ under the discrete field step. It does not supply a continuous generator or the ratio of field and material times. Adding the columns, identifying a sustained force, or inferring a proper acceleration would require additional evidence.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.free_step
python3 -B -W error -m "$p.measure" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${p//.//}"
~~~
