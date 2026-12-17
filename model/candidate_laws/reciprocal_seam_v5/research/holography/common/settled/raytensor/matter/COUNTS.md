# Can one recorded mark count as a unit of spacetime volume?

**2a · Observation.** For the sharp source, the log ratio of H's two activation frequencies at pilot 55 is $-.00082929$ with interval $[-.00085054,-.00080804]$. It contains the predicted log four-volume ratio $-.00082456$ under the nominal scalar calibration. **This agreement fails on a second comparison.** The other settings predict an interval disjoint from the observation, even if both the overall conversion and the field amplitude are left free.

[Reanalysis plan](COUNT_PLAN.md) · [Existing counts](../cone/dipole.json) · [Reader](counts.py) · [Tests](test_counts.py) · [Paired geometry](REVERSAL.md)

## 2b · The causal-set identification to test

In the [causal set approach](https://arxiv.org/abs/1903.11544), the number of elements in a region can carry volume information under a suitable continuum approximation. Here this is a hypothesis about a particular collection of records. Use two matched small regions and the sign-reversed scalar branch. Since $g_\pm=e^{\mp\phi/2}\hat g$ in four spacetime dimensions, the local densities satisfy
$$
 \frac{dV_+}{dV_-}=\rho^4=e^{-2\phi},\qquad
 \rho=d\tau_+/d\tau_-,\qquad
 \phi=-\tfrac12\log(dV_+/dV_-).
$$
This offers a way to reconstruct the field independently of the clock ratio. It requires an event selection with calibrated density, common region matching and sufficient resolution. If every element is matched one to one and every element has the same physical volume in the two preparations, that interpretation forces $\rho=1$. Matching the experimental boundaries does not require equal numbers of interior events.

Let $\ell_y$ be the log ratio of the two observed activation fractions, pooled over the opposite bearings at position $\pm y$. The candidate rule assigns each active mark equal four-volume per nominal opportunity, up to an overall ratio independent of position. On the [sharp initial data](BALANCE.md) this requires
$$
 \ell_y=b+c\,T_y,\qquad T_y=\sqrt{1-|y|^2}\,(u\cdot y)^2 .
$$
The constants absorb both a relative density and the scalar amplitude, including the common change from imposing proper rather than round initial coefficients. The same shape test applies to a three-volume with a different multiplier.

## The comparison

Use the [v5 fork 204 registration](../cone/DIPOLE.md) of H (1600534556), D (1600534782) and B (1600534777), Level 202 job `20261216-v5-r13952-02`, shot 0. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. This reanalysis of prior simulated follow-ups uses the fraction D or B among admitted marks with blanks retained. The reference is one admitted offer at H. The [original journal](../cone/dipole.json) retains the rejected proposals separately. Neither the admission counter nor the list order is calibrated to proper time.

Use $Y=(0,.8,0)$, $Z=(0,0,.8)$, $v=(7,7,-7)/16$. Estimate the three components of $u$ from the earlier axial raw signs alone. The X, Y and Z records used for this purpose already existed. Use $Z,Y$ to predict the activation at $v$ via
$$
 \widehat\ell_v=(1-w)\ell_Z+w\ell_Y,\qquad
 w=(T_v-T_Z)/(T_Y-T_Z)\in[.99541,.99675] .
$$
This is a new comparison on those tapes. No records at $v$ set the prediction.

| Input | Predicted log ratio at $v$ | Recorded log ratio | Recorded minus predicted |
|---|---:|---:|---:|
| Sharp | −.00095880 | −.00082929 | [.00008594,.00017308] |
| Polarization reversed | −.00095781 | −.00082931 | [.00008493,.00017206] |
| Admission pilot shuffled | .00000359 | .00000200 | [−.00004407,.00004090] |

Every fraction pools $2N$ marks with $N=2^{38}$. Bound each by $\sqrt{31/(4N)}+10^{-12}$. Include the three earlier axial sign means with the [registered bounds](../cone/DIPOLE.md#held-comparisons-and-sampling). The union exception on 24 fractions and three sign means is at most $54e^{-31}<2\cdot10^{-12}$ under the generator's count model. Propagate intervals through the logarithm and the weight, keeping the same weight on the two terms. No independence between the sign and activation estimators is needed. The axes of the reversed control are taken as the negatives of the sharp ones by construction. Shuffling is a zero control. Assigning volume to blanks also fails with the opposite sign. Counting all admitted offers yields exactly zero log ratio by the stopping prescription and cannot select a nonzero field.

**Why the discrepancy occurs.** The activation instrument instead gives
$$
 \tanh(\ell_y/2)=\epsilon\,[1/6-(u\cdot y)^2]/14 .
$$
It lacks the position-dependent factor $s_y$. Inverting this relation and supplying the factor and the scalar calibration gives a prediction for the log four-volume ratio at pilot 55 of $-.00082564$, with interval $[-.00083742,-.00081387]$. That is another estimate of the source folded through a model. It cannot validate the model as a volume measurement. An independently identified causal interval and event density, or an independent proper clock, would make the proposed comparison physical. The exclusion is specific to equal weight per mark in this instrument.

Run from RER

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.matter
.venv/bin/python -B -m "$m.counts"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_counts"
~~~
