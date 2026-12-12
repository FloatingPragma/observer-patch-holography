# Which Einstein premises have the observers established?

**The five owners establish an entropy balance and a material response.** The Einstein argument needs those readings in the proper geometry and clock units of the same region. The proof can supply the area change and the distant acceleration. Measuring either tiny effect directly is optional.

**New independent calibrations.** The [contact sign](clock/NOTE.md) gives the material coefficient from the two frequency weights. Its required mean first-exit exposure is 0.129064. The [five-port timing and distance checks](clock/exit/NOTE.md) exclude the tested first marks as that calibration. The [optical power and rank tests](optical/NOTE.md) distinguish a lost port but fail to recover the required boundary cost. At other centres [two local work readings](../../../../operational_coarea/rotating_rim/return_area/NOTE.md) predict the change in angular area after conditioning on a birth. Neither experiment identifies the proper ball of the other.

[Two readings](readings.json) · [Replay](check.py) · [Lean comparison](TwoReadings.lean) · [Transfer into the rest theorem](../Transfer.lean) · [Regional comparison and exterior](../../../../../experiments/static_exterior/README.md)

## One source, two independent changes

Use the [same Level 4 preparation](../virial/total/NOTE.md) of owners 0, 256, 512, 768 and 1024. Take first variations from the uniform opening toward each stationary preparation. Vary the exchange correlations with the probabilities of all ten sharp words fixed. The signs below use the convention that increasing a contact's exposure gives its material work. The simulated [two-return inversion](../virial/total/test_total_response.py) separates that contribution from the variation of the field overlap.

| Reading summed over the five contacts | Extra work hidden from one weak encounter | Same work as reference |
|---|---:|---:|
| Material work $x$ | 0.00835460929 | 0 |
| Response $y$ to unit change of log overlap | 0 | −0.06647806965 |
| Interior entropy slope $s$ in nats | 0.00338750256 | 0 |
| Conditional entropy slope of the outside record | −0.00338750256 | 0 |

The slopes use the [record result](../README.md) $s=\beta x$, $\beta=\log(3/2)$. The entries are derivatives with respect to the mixture fraction at zero. They are not the entropy changes at a finite mixture. At fixed words a [single colour report](../partition/bit/NOTE.md) at each setting already suffices. The archive identity and input hash are in the readings. The two columns remain independent even allowing total errors of 0.00000501 on work and 0.0000426 on overlap response per comparison. The absolute determinant exceeds 0.0005547 under those budgets. The [checks](test_calibration.py) test all sixteen corners. These budgets cover the stated inversion tolerances for simulated means, without any assumption about physical shot noise.

## The smallest test on this span

On these two directions only, write $Q=wx+ky$ for the physical modular stress integral and $B=ux+vy$ for the fixed-volume proper boundary cost $\eta\,\delta A|_V$. This parametrizes their first derivatives if they exist as linear functionals on the span. It supplies no values for the coefficients. In the [material variation](../virial/total/NOTE.md) the weights reduce to their means because each contact has the same two derivatives. Terms diagonal in the sharp words cancel. This is helpful even if individual weights differ.

| Einstein input | What is established | What would finish this input |
|---|---|---|
| Bulk first law $Q=s$ | The time-dependent material generator responds to local exposures. In the first column even a nonuniform Gaussian overlap perturbation cancels. | Derive $w=\beta$ and $k=0$ from the independently calibrated ball generator including any response of supports. |
| Stationarity $s+B=0$ | The measured conditional entropy gives $-s$ at the reference. | Prove that the proper boundary at fixed volume counts these continuations with $u=-\beta$, $v=0$, or derive the same identity by another calibrated boundary construction. |
| Shape and units | The small-ball expansion fixes the sign and factor for a proper ball. | Identify that ball, its rest clock and the independent area unit on the same comparison, with the stated approximation error. |

[Theorem two_tests](TwoReadings.lean) proves that the two checks suffice for every linear combination **on this span**. They are minimal for arbitrary linear functionals on two directions. With one direction only, adding a nonzero multiple of a linear functional vanishing there cannot be detected. An independently proved restriction on the readers may reduce the number of checks further.

The second column is a control. A candidate bulk reader $Q=\beta x+y$ passes the first column and misses the second by 0.06648. A candidate boundary reader that counts reserved slots equally for every exchange gives zero on both columns and misses the first by 0.0033875 nats. Neither counterexample requires an observer to resolve gravity. They demonstrate what the two calibrations must distinguish. The null entries for the physical calibrations in [the replay](readings.json) mean unavailable.

## How this would predict a pull

In the rest frame put $C=4\pi\ell^4/15$. In the small-ball approximation $Q=2\pi C\,\delta T_{uu}$, and the shape identity is $\delta A|_V=-C\,\delta G_{uu}$ at fixed reference term. The [exact residual identity](TwoReadings.lean) is

$$
 \eta C\,\delta G_{uu}-Q=(s-Q)-(s+B).
$$

Thus the two calibrated equalities imply the rest Einstein relation. With bounded errors add their magnitudes and the independent geometric error times $\eta$ before dividing by $\eta C$. A cancellation of two errors cannot establish either premise separately.

The [binary and ternary comparison](../capacity/README.md) and [Transfer.lean](../Transfer.lean) give a route that does not measure the source's area response. If independently identified proper patches add and order by lossless coding, a binary patch of surplus area $a$ fixes $\eta=\log 2/a$ and hence $G_N=1/(4\eta)$. Choosing $a$ to recover a measured pull would defeat the test. The [static spherical proof](../../../../../experiments/static_exterior/README.md) uses a calibrated mass integral, matching through the source and rest and radial frame comparisons in vacuum. It gives $-d^2r/d\tau^2=G_N M/r^2$ at release and clock and bearing predictions. The five settings alone supply neither that radial comparison nor an exterior geometry. The [driven release](../../../retarded/NOTE.md) has a different source and cannot supply the missing calibrations.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/calibration
python "$d/check.py" --verify
python -m pytest -q "$d/test_calibration.py"
f="$PWD/$d/TwoReadings.lean"
(cd Lean && lake env lean -DwarningAsError=true "$f")
~~~
