# A signed comparison across successive Loom writes

**2a · Observer measurements.** Homes 0 and 79 or 319 can use their
matched records to test how a ring's two-level trace changes as repair
continues. On 14,400 L2 readings, the signed detector favours the
predicted height over either unit magnitude or squared magnitude with
the same orientation. A second calculation discards all phase information
and tests the predicted square. Both use the same reports.

[Reader](lapse.py) · [Results and individual audit](lapse.json) ·
[Checks](test_lapse.py) · [Eight deliveries](manifest.json)

This retrospective comparison takes every hexagon on the first 24
active writes of each settlement, keeping shorter histories. It uses
the [reader's window](READER.md) and the [first-write comparison](AXES.md).
The index counts active records of origin, starting at zero in the
formulas. The heights have no time units. To identify a physical clock
would require a separately running clock compared at matched events.
Loom is a candidate. The final law remains open.

## Two ways to read the height

Let \(C_f\) be the oriented column of the six seams around corner f.
Start at the least incident home and visit its smaller ring neighbour
first, as in the recorded detector. Let \(b\) be its reported complex
two-block trace, with variance three on each quadrature. Write
\(z_0=\sqrt{s}(\mathrm{lo}_0-\mathrm{hi}_0)/2\) for the vector of
opening contrasts and \(e'_u\) for the central electric signal at the
close of write u. Here \(s=h=1/3\). The [determinant identity](SWEEP.md)
gives

\[
 \theta_{tf}=\tfrac12 C_f^T(z_0+h\sum_{u<t}e'_u),\qquad
 E[b_{tf}]=2 e^{-i\theta_{tf}}w_{tf},\qquad -1\le w_{tf}\le1.
\]

All expectations condition on the contrast and transaction records.
The [independent calculation](reader.py) predicts both the electric
signal and the complex trace from those inputs using the declared
Loom calibration. Its real half trace after phase removal is the
reference w. The calculation uses no observed loop, closing, opening
average, hand value or private link. The [sweep](SWEEP.md) also
considers consistent global orientation. Here each detector retains
its own orientation and the accumulated phase is kept without taking
a principal argument.

**Signed reading.** Estimate each earlier \(e'_u\) by averaging its
closing report and the mean of the next opening pair. These two
measurements each have independent error of variance three. The opening
mean is independent of the difference that drives the comparison.
Stopping depends only on the load history. The phase estimate
\(\hat\theta\) then has centred Gaussian errors with covariance

\[
 \Sigma_{tf,ug}=\min(t,u)\, C_f^T C_g/24,\qquad
 v_t=\Sigma_{tf,tf}=t/4 .
\]

The factor \(1/24\) is \((h/2)^2(3/2)\). Set
\(Y_{tf}=e^{v_t/2}\Re(e^{i\hat\theta_{tf}}b_{tf})/2\).
For centred phase error D, \(E[\cos D]=e^{-v_t/2}\), so Y has
mean w. Applying the same formula to the sum and difference of two
errors gives, with i and j indexing ring and write,

\[
 \operatorname{Cov}(Y_i,Y_j)=
 w_iw_j(\cosh\Sigma_{ij}-1)+\mathbf1_{i=j}\tfrac34 e^{v_i}.
\]

By write 24 the correction multiplies noise amplitude by 17.73.
Detector variance alone rises from 0.75 to 235.64. We downweight
late signed readings by \(e^{-v_t}\). The covariance calculation
keeps both the shared seams and the shared history of each ring.

**Squared reading.** Without the electric reports, use
\(Q=(|b|^2-6)/4\). The second and fourth moments of the two
independent normal quadratures give mean \(w^2\) and variance
\(2.25+3w^2\). Conditional on the design the Q readings are independent
across rings and writes. All have weight one. Keep even negative Q
and signed Y outside the noiseless range. Q alone loses the sign.

## Which alternatives do the reports separate?

Write m for the reference mean and a for a rival, with weights d
as above. Hold the electric signal, phases and detector noise fixed
when comparing rival response curves. For either reading R use
\[
 g_i=d_i(m_i-a_i),\qquad
 \hat\lambda=\frac{\sum g_i(R_i-a_i)}{\sum g_i(m_i-a_i)}.
\]
The reference predicts one and the rival zero. The standard error
uses the square root of \(g^T\operatorname{Cov}(R)g\) divided by
the same denominator, summed in the numerator variance over independent
settlements. For the signed reading the code sums covariance increments
over writes. At increment t each later reading includes the same
preceding phase errors, so its contribution uses the remaining sums
of \(g_i m_i\) by ring. The tests compare against the full covariance
built from the original detector error columns.

Use \(\epsilon=\operatorname{sgn}(w)\) for the predicted sheet, taking
+1 at zero. Negative forecasts occur on 468 of 1,710 L1 readings and
3,202 of 14,400 L2 readings. The shorter L2 panel omits L2-6093 and
contains 10,800 readings. Entries are coefficients ± standard errors
under the reference.

| Reference | Rival | L1 | L2 | L2 without longest |
|---|---|---:|---:|---:|
| w | 0 | 1.034 ± 0.069 | 0.984 ± 0.032 | 0.975 ± 0.037 |
| w | ε | 0.827 ± 0.095 | 1.005 ± 0.043 | 1.024 ± 0.049 |
| w | εw² | 1.107 ± 0.272 | 0.925 ± 0.123 | 0.856 ± 0.142 |
| w | absolute value of w | 0.962 ± 0.108 | 1.024 ± 0.058 | 1.003 ± 0.068 |
| w² | 1 | 1.016 ± 0.070 | 1.016 ± 0.024 | 1.012 ± 0.027 |
| w² | w⁴ | 0.961 ± 0.272 | 0.875 ± 0.091 | 0.856 ± 0.106 |

For L2 the four comparisons with ε, εw², 1 and w⁴ are respectively
17.24, 8.34, 31.80 and 10.50 standard deviations from the rival
means using each rival's own variance. The errors after transformation
are non-Gaussian. These are conditional second-moment diagnostics,
with overlapping data. Do not combine them as independent tests.

Dropping write one gives 13,800 L2 readings. Against εw² the coefficient
is 0.830 ± 0.155 and against w⁴ it is 0.859 ± 0.093. Dropping
the longest settlement as well gives 0.751 ± 0.179 and 0.831 ± 0.108.
The comparison concerns the calibrated detector response. A different
generator of the same conditional readings remains possible.

**One corner.** In L2-7093, home 0 carries corner 43 in its own
packet. At write one the phase is 0.30510 radians and the complex
report is −0.01423 − 3.68253i. The signed reading is 0.54630 against
a forecast of 0.25805. The full 24-write audit gives 0.190 ± 1.020
against unit magnitude, too imprecise to separate the two readings.
Every forecast at this corner is positive, so the absolute value
comparison is undefined there. The JSON records this as null and
lists all 24 reports.

~~~sh
python -B -m model.candidate_laws.unison_loom.lapse
python -B -m pytest -q -p no:cacheprovider model/candidate_laws/unison_loom/test_lapse.py
~~~
