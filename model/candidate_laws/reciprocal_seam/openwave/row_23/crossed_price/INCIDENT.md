# An independent incident scale changes the access price

The two visits in the [two-window comparison](README.md) address the same birth with the same physical colour. Hold the schedule fixed. Change the incoming spatial pattern. **The visitor pays a different price on its way in. Its response to the two earlier visits stays the same**, even adding all three links of the final path.

[Prior question](INCIDENT_PLAN.md) · [Observations](incident.json) · [Readings](incident-result.json) · [Chart replay](incident.py) · [Independent arithmetic](incident_read.py)

## What the observers measure

Use the same fresh Level 4 copies of the 3665–3676 birth from `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. No fresh primary service occurs during either wait, including while a returned double is next to a vacancy. The calibrated c1 echoes and probe movements are booked. The c2 field continues at one step per local record of the participants. Compare matching record counts. Every mask, trial, route and wait has an otherwise identical no-wave copy.

On commissioning copies add a transverse electric pattern E of norm one with either sign. The readers subtract the blank to retain its signed increment. Sum squared circulations around the enrolled faces divided by their corner areas. Divide by the sum of squared seam increments. The square root k measures spatial variation on the declared face chart. These patterns have one line each under the free update. At 3665→3667 the ratio of the next to the first increment on separate calibration copies is 1−k²/18. This checks the spatial reading with a clock. The mode selection uses initial access amplitude only. The incident preparation is supplied. It is a standing normal mode on a finite chart, with no assumed identification of k with a continuum momentum or with the timing scale q of the earlier price.

| Spatial k | Access increment at launch | After 256 records | Payment for positive wave minus negative wave |
| ---: | ---: | ---: | ---: |
| 0.518413 | 0.014814 | 0.014104 | −0.003134 |
| 1.731489 | 0.042147 | 0.025834 | −0.005741 |
| 2.624899 | 0.049496 | 0.039543 | −0.008787 |

The complete final transposition shifts the access by −1 third. Hence the predicted signed price difference is −2/9 times the arriving increment. The three predictions work for all five choices of u at the same total exposure. The access detects the radiation. The birth bridge contributes zero to these signed differences.

## Why no circulating input can change this crossed price

Write C for the face boundary and A for the diagonal areas. On the enrolled component there are 5,113 owners, 6,789 seams and 1,678 faces. The [pinned chart code](https://github.com/muellerberndt/large-defect-collider/blob/1a06d089ea593c5766fc8b0a6a825542faca4f7b/science/pair_field/chart.py) checks closed boundaries, areas and dual connectivity. The rank is 1,677. For every nonzero mode of C A⁻¹ Cᵀ, the electric vector lies in the image of C. At **either bridge** of this route the corresponding row of C vanishes. The same follows for any circulation by summing the divergences over either side. The field step adds only elements of the image of C. No such input can change the two bridge readings, at any wait. The argument covers all superpositions of these incident displacements. An external charge crossing such a cut would be a different preparation.

The acquisition prepares B = A⁻¹ Cᵀ E/6 in each incident copy, giving the centered first step above. The signed wave increment after t steps is E cos(t arccos(1−k²/18)). The replay propagates the complete signed fields with every probe arrival and departure and the five-word source column. The central phase is computed from the actual bridge readings. At every visit the other two net shifts are independent of the source word. Since the source changes only a bridge, the entire exterior wave is common within that schedule. No exterior relative phase enters either echo.

For each of the two exterior links let e be the final reading before the last crossing. The linear evolution makes e the sum of background, incident wave, first visit and second visit contributions. The square-work increment of a fixed transfer v is (2ve+v²)/18. Thus its mixed difference with respect to the two earlier visits is **exactly zero**. A coherent incident displacement leaves the common variance contribution canceled too. The complete-path and bridge mixed prices agree. They give 0.0625000, 0.0337689, 0.0277291, −0.0624710 and 0.0624214 at u = 0, 9, 10, 28 and 57, respectively, for every incident setting including silence. This addresses the net electric work of the final transposition on all three links. A complete controller balance and peak work are different questions.

The incident scale therefore cannot set a half point in this channel. The access is a working incident detector, yet the oscillating price arises from the timing of two charge histories and their active recombination. A test of running by incident spatial resolution would need a target whose charge alternatives themselves couple to a circulating input.

## Reproduce

Use the adjacent Collider checkout for the chart builder at the digest in the observations, plus NumPy, SciPy and NetworkX. From the research checkout run the following. The acquisition accepts `--archive-only` for the deposited chart alone.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.crossed_price
d=model/candidate_laws/reciprocal_seam/openwave/row_23/crossed_price
python3 -B -m "$m.incident"
python3 -B -m "$m.incident_read" | diff - "$d/incident-result.json"
python3 -B -m unittest "$m.test_price" "$m.test_incident"
~~~

In each row the first four entries are incident setting (0 for blank, then plus and minus for each successive line), u, x, y. Divide the rest by 10¹¹. These are the access reading before the terminal visit, access price, two bridge prices and two complete prices, masks 0 then π/2. The separate scale meter stores squared norm, weighted curl square, access increment and next increment. The mixed comparison allows 5 × 10⁻⁹, covering grid error amplified by 1/sin²(1/18). Four corruptions test the spatial meter, arrival, bridge and complete price independently. These numerical checks are not a sample precision claim.
