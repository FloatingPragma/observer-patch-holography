# Does the difference survive the released field?

Yes. On the complete Level 1 sphere, the holders of the 105 enrolled links compare electric displacements on independent copies in the same probe class. They also compare the displacements of the 27 faces. At the end of the [uniform release](../../row_13/uniform_release/readings.json), the neutral class has more work in the fluctuations on both placements. This follow-up uses the same preparations after inspecting the gradient result. The numbers are calculated expectations over the 81 charge assignments in each class.

| Probe address | Neutral centered work | Positive centered work | Difference | Gradient difference | Without the cycles |
|---|---:|---:|---:|---:|---:|
| 7 | 0.580543253174 | 0.360701094456 | +0.219842158717 | +0.219842133853 | +20/27 |
| 9 | 0.601603568704 | 0.379552790848 | +0.222050777856 | +0.222050756714 | +20/27 |

The last three columns give neutral minus positive. Units follow the [registered face step](../../../SPEC.md#electric-seams). [Exact readings and inputs](full.json) · [Independent calculation](full.py)

## Calculation

For two copies with electric and face displacement differences E and B, the comparison is half the average of

$$
W(E,B)=(E^T E+B^T A B-E^T C B/3)/18.
$$

This equals the average work of displacements from the class mean. The comparison concerns the two reported displacement components under the common field calibration. It supplies no joint measurement of noncommuting vacuum fluctuations.

The opening field and all pulses before the service are identical on both copies. Their differences vanish by linearity. At the service appointment the varying electric reading is the current from each occupied address to 37 along the [enrolled tree](../../row_13/uniform_source/readings.json), weighted by its charge difference. The face difference starts at zero. Apply the eleven blocks of the [closing cycle programme](../../row_13/uniform_release/word.json) with ten free intervals between them. Each receiver uses its own continuing records under c3.

The replay propagates the ten address columns with a common integer denominator. It checks every outward sum and one further free interval of conserved work. Contracting the resulting quadratic form with the charge covariance evaluates the two-copy comparison. The gradient check inverts the graph Laplacian with a rank-one term for the constant mode. The centered charge has zero sum. In all four cases the extra centered work lies between zero and the total excess over the gradient in the release receipt. Omitting both cycle sequences leaves only the tree currents in the differences, with work conserved over the free intervals.

## Does the sign distinguish a bound object?

For a control, place both charge classes on each disconnected set of nine sites from the [neutral](../../row_13/neutral_floor/readings.json) and [positive](../../row_13/charged_floor/readings.json) searches. Keep the same assignment statistics within triples. The probe has no variance in either class. For the gradient comparison its address drops out. The neutral excess remains **+0.214196417881** and **+0.233891380625**, respectively. These are new calculations on the deposited placements, with no release programme assumed on the disconnected controls.

The sign therefore survives separation. The work of the mean field includes the charged target's own field. Removing it changes the question from total work to the contribution of fluctuations. Neither the sign nor the size of this term establishes the rest energy ordering.

## Replay

From the RER root with Python, NetworkX, NumPy and SymPy, run the first two lines for an offline check. The last line also rebuilds the enrolments and chart from the mounted release. Both paths compare exact results with the deposited receipt. The receipt binds the Level 1 manifest, sphere archive and six source files by SHA-256.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.paired_work.full
python3 -B -m "$m"
python3 -B -m "$m" --archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
~~~
