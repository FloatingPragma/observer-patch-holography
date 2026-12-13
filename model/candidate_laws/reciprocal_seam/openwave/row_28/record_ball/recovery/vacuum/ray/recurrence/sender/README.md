# Can the sender date the pulse without driving a clock?

**One local contact and two ordered terminal readings identify ages 2
and 3.** Sender 1597173417 can tolerate an absolute error of 0.1 charge
third on each difference. No equal spacing between appointments is
assumed. The [receivers](../../transfer/ground/README.md) can compare
their results against that same released transfer.

[Question](DESIGN.md) · [Exact replay](read.py) · [Nearest alternatives](record.json)
· [Independent checks](test_sender.py)

## Remove the other transfers

Use [formation 30004791520251](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r3000&id=30004791520251)
of release **20261203-electric-seams-v1**, run **level202-r3000**,
manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**.
Keep the closed 27-face aperture and the free c2 advance. Compare
[openings 0 and 43](../../../../../../../../particles/observer_census/free_modes/photon/README.md).
The electric draws agree except for −3 on 71 from 1597173417 to
1597173422. The archive supplies the contacts and the sharp Near
and Far trace for shot zero. All sender measurements are simulated
follow-ups. Use passive electric readout on separate copies stopped
at each appointment. Leave the source and its partner in place.

At 1597173417 the [earlier dates](../README.md) used the **total**
on contact 70 toward 1597173419. At ages 2 and 3, transfer 114
contributes −19/27 and −7/9 to the shot-zero values −13/9 and −137/81.
Subtract the blank at each appointment. The difference is identical
across all 32 matched pairs. The free update is linear, so any common
initial field with finite means cancels under this comparison, including
a magnetic contribution. The other five sharp transfers, apparatus
gain and field advance count must agree within each pair. An unmatched
background can mimic a different date.

The replay advances the difference using integers and checks every
age from 0 through 3,000. It compares **magnitudes of differences of
means**. Taking the magnitude before averaging would be a different
meter. Gaps below are rounded down.

| Contact | Age | Signed change | Closest other age | Gap |
| --- | ---: | ---: | ---: | ---: |
| 70 | 2 | −20/27 | 756 | 0.00027413 |
| 70 | 3 | −74/81 | 1,217 | 0.00117539 |
| 71 | 2 | −41/27 | 4 | 0.00365797 |
| 71 | 3 | −95/81 | 1,178 | 0.23510973 |

Searching **unsubtracted** readings from all 64 sharp openings for
the new magnitudes on 70 gives smaller gaps of 0.00000405666 and
0.00004995093. Those additional alternatives lack the matched
comparison.

## The benefit of knowing which appointment came first

Read the original sending link 71. Allow any two ages $t≤u$, including
a parked interval. For $u≠3$ the second magnitude differs by more than
0.235. For $u=3$ the first can have age 0, 1, 2 or 3, with magnitudes
$3,7/3,41/27,95/81$. Every alternative to 2 differs by at least
$28/81$. The bound is sharp to displayed precision since $(2,1178)$
is allowed. Thus errors of 0.1 on each comparison leave disjoint
acceptance intervals. Without the order requirement $(4,3)$ would
be a close alternative. No light speed enters.

Use the [displaced c5 ground](../../transfer/ground/README.md)
with fixed central readings. For signed seam by face incidence C,
$K=CC^T$ has spectrum in $[0,12]$ by bounding each squared difference
by twice the sum of the two squares and counting six sides per face.
The electric covariance is $9\sqrt{K/(1-K/36)}$. Since $K_{71,71}=2$,
Cauchy–Schwarz bounds the square of the variance by
$81·2/(1-12/36)<16^2$. Direct diagonalization gives variance 7.721213.
A difference of independent means with n trials per arm has Gaussian
variance at most $32/n$. For two appointments the probability that
either error exceeds δ is at most $4\exp(-nδ^2/64)$. At δ = 0.1,
**40,000 copies per arm per appointment** suffice for under 1% risk.

If the common nonzero gain is unknown, measure the release difference
too. Multiply each observed magnitude by three and divide by the
observed release magnitude. All candidate magnitudes are at most
three. If errors on the three differences in input units are at most
δ, the resulting errors are at most $6δ/(3-δ)$. At δ = 0.05 this
is $6/59$. With 170,000 copies per arm per appointment the bound
$6\exp(-nδ^2/64)$ is below 1%. Both budgets assume ideal readout
and independent matched repetitions. They are predicted sample sizes.

## Which clock does this calibrate?

The ordered comparisons date two stopping points from a known
opening. They do not require a c4 phase hand or a continuing
intervention on the signal. The order of stops and matching across
trial arms must be established separately. At incompatible waits the
experiments use fresh copies. The calculation has no measurement
backaction from an earlier read on the later copy.

To test the [c3 and c6 correspondence](../../../../../../../../SPEC.md#declared-construction),
the source owner would also have to commit its local records from
release, retain the counts at the same stops and compare those counts
with the decoded ages. A skipped commit can leave both field values
unchanged. The deposited trace contains no such joint sender record.
No absolute duration or synchronization of distant clocks follows.

From RER run the following. The mounted check also validates the
receiver trace used by the parent comparison.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.ray.recurrence.sender
d=$(printf %s "$m" | tr . /)
root='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m "$m.read" --mounted "$root" | cmp - "$d/record.json"
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
~~~
