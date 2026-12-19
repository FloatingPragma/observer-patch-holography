# Can the two instruments establish their relative report offset?

**2a · Observer measurements.** Use the [reflection panel](MIRROR.md).
Fix this additional test during simulation, before inspecting its
answers. The 64 earlier starts informed the four-report interval.
The final law has not been found.

Use all the available reports from the selected comparison to
settlement, with no 48-report cut. Retain the reflected difference
of electric readings at seams with distance at least seven. Use
four-report intervals with two spare reports on either side.
Compare the change in mean opening minus the four transfers with
the sum of the signed adjacent loop impulses in the same interval.
The loop instrument is the [central circulation reading](../../unison_loom/balance.py),
including its orientation and area factors. Use only delivered
meters. No calculated branch or hidden sign enters.

Build five instruments from the corresponding change of closing
readings minus transfers, shifted by −2 through +2 reports.
A close supplies a second measurement of the next opening.
The instruments use that alignment. For each of the five
instruments accumulate the products with the opening change
and with the loop impulses shifted by −2 through +2. Use the
exact conditional noise of each product including overlapping
intervals. Test a common linear relation in the conditional
means with these five loop coefficients.

At simultaneous 99% coverage across five two-sided normal
comparisons, check the unit response at zero shift. Cover all
real gains for each pure shift. For a nonnegative mixture with
unknown positive total gain g, bound the fraction away from
zero and the mean shift. Use the triangle inequality on the
meter noise after dividing by g. Optimize the resulting linear
constraints in the five fractions and 1/g. Retain a tie if the
data do not rule out a shift.

**2b · Scope.** This compares instruments on the distant field,
including its background. The pulse test separately asks if
those meters respond to the sign. A common response across
report addresses would give a relative registration of these
readings. A physical duration per report and a clock independent
of both instruments would still need evidence.

## Calculation

Write $J_i$ for the signed transfer and $E_i$ for a measurement
of the opening electric value at report $i$. Use the average
of the two openings for the answer and the close of report
$i-1$ for the instrument. Their independent meter variances
are both three. Form

$$
X_i = E_{i+4}-E_i-\sum_{j=0}^3 J_{i+j},
\qquad Y_i = F\sum_{j=0}^3 L_{i+j}.
$$

Here $L$ is two fifths of the imaginary triplet trace minus
three fifths of the imaginary doublet trace. Its noise variance
is $3(13/25)$. For an oriented loop of length $m$ the column
of $F$ is its signed incidence times $-2/m$.
Use the reflected difference on the distant seams for both
vectors. This projection removes the undisclosed transfer
itself and commutes with the distance mask.

For each of the five closing instruments $w$ take the inner
products $a=\langle w,X\rangle$ and
$G_k=\langle w,Y_{\cdot+k}\rangle$.
Condition on the comparator settings, initial contrasts and
closing readings. The opening averages and loop errors are
independent of these settings under the specified detector law.
The field evolves from the initial contrasts and transfers.
The closing instrument can therefore include measurements on
both sides of an interval without using either answer error.

Extend the weights by zero. The squared standard errors are

$$
s_E^2=3\sum_i\lVert w_{i-4}-w_i\rVert^2,\qquad
s_L^2=\frac{39}{25}\sum_i
\left\lVert F^\top\sum_{j=0}^3 w_{i-j}\right\rVert^2.
$$

Shifting the entire loop calculation keeps its norm. Under a
single shift $k$ with gain $b$, the standard error of
$a-bG_k$ is $\sqrt{s_E^2+b^2 s_L^2}$. Check unit gain directly.
For a conservative interval over either sign of gain, use
$s_E+|b|s_L$. For the mixture let $q$ be its five fractions
and $u=1/g$. The triangle inequality gives

$$
|Gq-au|\le z(s_L+u s_E)
$$

on the simultaneous coverage event, with $z$ the 0.999
standard normal quantile. For any one true mixture the five
inequalities hold together with probability at least 0.99.
Inverting these tests covers that mixture without selecting
a gain or shift before inference. The [calculation](offset.py)
optimizes over the closed simplex and $u\ge0$. Including zero
inverse gain is conservative. [Independent tests](test_mirror.py)
scatter the overlapping weights onto the raw channels and
enumerate the vertices of the feasible set.

## A missed check on the new recordings

The [new 96 starts](offset.json) give 6,853 intervals from
93 starts. At unit gain and zero shift the five standardized
residuals are −3.409, 0.088, 0.488, 1.476 and 3.062. The
first fails the limit 3.090. The relation at the declared
gain therefore fails this test on this panel.

The conservative pure-shift intervals exclude both signs of
gain at each nonzero offset. The zero-offset outer interval
is 0.942 to 1.048. It overcovers. Substituting the exact
standard error in the first and last inequalities requires
gain at most 0.98135 and at least 0.99827 respectively. No
single gain passes both. For the mixture the outer bounds
on mean offset are −0.088 to 0.278 reports. The bound still
allows all weight away from zero. These limits alone cannot
establish an instantaneous response.

### Why did it fail?

Only after recording the result, [audit the detector draws](audit_offset.py)
from the Collider seed. Neither receiver gets these draws.
The [kernel](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/loom.js)
draws the two opening errors, the four ring errors per corner
and the closing error on each report. Check the initial loads
and ballots, both copies of each opening mean and the
preceding closing mean. The two noise contributions to the
first residual in raw units are −16,449.74 and −4,314.71.
Their sum accounts for the miss. Removing the known errors
in this simulator audit leaves a maximum one-step discrepancy
below $10^{-12}$. This verifies implementation. The recorded
test remains a miss.

Apply the same test retrospectively to two disjoint older
panels. The [first 288 starts](../registration/local_turn.json)
give 18,856 intervals. The [second 288](../reunion_clocks/repeat.json)
give 19,242. Ten starts in each have no usable interval.
The largest absolute unit residual is 1.432 on the first
and 1.304 on the second, rounded up. Both exclude the four
nonzero pure shifts in the stated class. Combining only these
older panels bounds mean offset between −0.089 and 0.094
reports. Up to 84.7% of the weight can still be off centre
in the conservative bound. This comparison concerns the
entire distant field including its background. It does not
measure the pulse travel time.

The [replay commands](README.md#replay) reproduce the new
test. For the audit of the earlier records, first generate
the [local turn panel](../registration/LOCAL_TURN.md#replay)
as `temp/held`. Generate the second with the same Collider.

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.reunion_clocks.fresh" temp/returns "$LDC"
python -B -m "$p.surface_memory.audit_offset" temp/surface-mirror --earlier temp/held temp/returns
~~~
