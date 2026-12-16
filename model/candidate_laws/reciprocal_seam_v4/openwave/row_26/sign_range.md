# How far can the measured sign entropies move?

**Even adding the two appointments, the entropy of the retained signs changes by less than one bit.** On exactly the same preparations the [full spectral entropy](shared_source.md) can change by ln 2. The distinction matters when using a measured [first derivative](sign_entropy.md) to infer a finite change.

[Bounds](sign_range.json) · [Checker](sign_range.py) · [Controls](test_sign_range.py) · [Positivity certificate](bit_range.py)

## 2a · Three records from the same contacts

Use the [six named holders](regional_null.md) at entry 1235, Level 202 r13952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are calculated bounds for simulated follow-ups. Use steady three-upper preparations whose exterior on 1,2,5,6 equals the exterior of I/20 **at both cuts**. Stop before B=(23,45) or one continuing write later before A=(12,34,56). Use independent copies of the same preparation, no earlier reading and calibrated exchange analysers.

Keep the whole string of active signs, only its odd count, or separate binary frequencies for each link. For the last choice sum the marginal entropies, counting each link once. Compare any two allowed preparations. The table bounds the absolute entropy differences in nats, rounded outward. These are upper bounds, not estimated extrema.

| Retained information | B | A | Sum on independent copies |
|---|---:|---:|---:|
| Whole string | .37702 | .33068 | .57037 |
| Odd count | .28175 | .33068 | .39496 |
| Separate links | .37468 | .11472 | .48940 |

For example, replacing the blank by either complement extreme (I±U)/20 leaves every separate odd rate at .3. The probability of three odd answers changes from .05 to 0 or .1. The spectral entropy decreases from ln 20 to ln 10.

## 1 · Why the bounds cover every preparation

Use the [twenty integer test rays](bit_range.json) on the four matched directions. Writing 20ρ = I + Σ tᵢ Mᵢ, positivity on each ray gives a necessary linear inequality in t. The normals span four dimensions and have a strictly positive combination summing to zero. Thus the region is bounded. Solving every independent set of four equalities and retaining feasible intersections gives 46 vertices by exact rational arithmetic. This region may include unphysical tables.

For each sign string multiply the commuting even and odd projectors, pulling the A effect back through B. The effects times 128 have Gaussian-integer entries. Their probabilities are affine in t. **All vertices give nonnegative, normalized probabilities** for each appointment, enough for the entropy calculation.

For each recording rule take the minimum vertex entropy as a lower bound by concavity. For an upper bound take the maximum vertex expectation of minus log blank probability. Relative entropy is nonnegative and the expectation is affine. Sum the two appointments **at the same vertex** before either extremization. The checker uses 128-bit interval logarithms and rounds each endpoint outward to 10⁻⁵ nats. No arbitrary binning, sequential measurements, or independently chosen exterior reference is covered. The bounds do not identify the entropy of a physical ball or its area.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.sign_range"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_sign_range"
~~~
