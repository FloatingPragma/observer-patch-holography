# One release histogram suffices to predict both signs

The six holders in the [mutual experiment](mutual.md) can omit the second
charge histogram from the [two-stop comparison](port_control.md). On fresh
copies at release, compare the fifteen lower-pair frequencies and the four
separate mode populations 1, 2, 5 and 6. The latter require the supplied
spectral resolution. Use the same three-count sweep and calibrated phase
branch as before.

The [check](test_port_minimal.py) predicts these 19 readings for the +i
preparation using the [saved one-sweep ports and populations](mutual.json).
The sharp-layout histogram is proportional to 1 − Im Uⱼⱼ. These are simulated
predictions, with no new pulse run. For **any stationary mixture** consistent
with those readings the reciprocal response before multiplying by β² obeys

| Period in sweeps | Nominal | Allow 10⁻⁶ per reading |
|---:|---:|---:|
| 440 | R < −.02497 | R < −.0208 |
| 420 | R > +.05039 | R > +.0462 |

Let Hx be the 19 readings of a normalized mode population vector x. For
−r₄₄₀ and +r₄₂₀ respectively, the test writes the response row as Hᵀd
plus two positive multiples of coordinate vectors (9,10) or (11,12).
Those two populations can only raise the result. The maximum coefficient
residual is below 10⁻⁸ and ‖d‖₁ < 4130, so the extra cost of the stated
reading error is at most .00413. The mode basis and kernels stay fixed.

**Control.** Retain both histograms but replace the four separate populations
with the two signed line weights. The check constructs another positive
mixture matching both histograms and both population differences to within
10⁻¹⁰. Its 440 response remains negative while its 420 response falls from
above +.077 to below −.12. These comparisons establish sufficiency on this
prepared guide. They leave open smaller detector sets and an intrinsic
interaction scale for [row 23](../row_23/README.md).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_port_minimal"
~~~
