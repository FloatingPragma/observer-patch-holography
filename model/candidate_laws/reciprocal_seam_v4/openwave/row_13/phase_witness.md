# How many sweeps does a stationary comparison need?

**Eight sweeps suffice to separate the six compact launches from the sixteen prepared splits in mean. Seven cannot do it.** The two families of three compact launches, neutral N and positive P, need only two. This is the shortest **maximum delay** among phase comparisons of the form below, allowing repeated trials. The detector is designed after inspecting the [calibrated ports](../row_15/phase_price.md). It is a prediction on that calibration.

[Integer checks](phase_witness.py) · [Weights and bounds](phase_witness.json) · [Reference controls](test_phase_witness.py) · [Endpoint theorem](sweep_cuts.md)

## What to record

Use the same [signed ten](escape.md) and [22 preparations](../row_15/free_beat.md) on holders 1557806156 through 1557806862 with the moving companion, both vacancies, fixed zero exterior, parked faces and electric writes. This is a simulated follow-up on the Level 202 path in release `20261203-electric-seams-v1`. The receipt includes its manifest and the port digest. Each sweep U takes four matched continuing counts, including waits. The sixteen controls are the two neutral colour determinants with the specified central gap at minimum fourth-matching price. Other breakups are outside this comparison.

Send each fresh input through a coherent bypass and a free arm delayed j sweeps. Multiply the free arm by 1 or −i before recombining. Score the plus port +1 and the other −1, counting every outcome. The two means are Re and Im of the return amplitude. Randomly choose delay and setting with probabilities proportional to the absolute integer weights (in pairs from delay 1 upwards), reversing the score for a negative weight. The resulting observable is

    X = Σⱼ [aⱼ Re Uʲ + bⱼ Im Uʲ] / Σⱼ (|aⱼ| + |bⱼ|).

Here Re and Im are the Hermitian parts (A+A†)/2 and (A−A†)/(2i). Thus X commutes with U on the whole domain. Adding any number of complete free sweeps before the comparison leaves the mean unchanged. The [endpoint result](sweep_cuts.md) then forces incompatibility with a sharp endpoint colour-occupancy question at **either** end.

| Families in order | Maximum delay | First mean above | Second mean below | Gap above |
|---|---:|---:|---:|---:|
| Compact, split | 8 | .0034415 | .0034286 | .0000129 |
| Compact, split | 20 | .0034626 | .0015388 | .0019238 |
| N, P | 2 | .0054582 | .0033504 | .0021078 |

For N versus P use only delay two with weights (1,−1). All bounds include every coherent superposition and mixture **within** the corresponding input space. Each row uses its own fixed score. A midpoint comparison of independent repeat trials with signed gap g has worst-case error at most exp(−n g²/8) for n trials. Even the twenty-sweep gap can need millions of trials under this bound. The [one-attempt limit](../row_15/phase_price.md) still holds.

The bypass, phase lock, weights and repeatable preparation are supplied. A random relative arm phase uniform on the circle erases the signal. Even a fixed uncorrected quarter-turn per sweep makes all three first-minus-second worst-case gaps below −.006 in the [control](test_phase_witness.py). A known change of reference can be compensated before scoring. No energy scale, mass, binding threshold or stability follows from separating these preparations by mean.

## Certifying the two directions

Let Lⱼ = V†UʲV with V the 22 launch columns, recovered from the [two port probabilities](../row_15/phase_price.json). As in that comparison, assume absolute error at most 10⁻⁷ per probability including rounding. Each complex entry then costs at most 3 × 10⁻⁷. A d-dimensional compression of the normalized score costs at most d times that by the Frobenius bound. The weights were chosen numerically to raise the gap between the lowest eigenvalue in one family and the highest in the other. The verifier checks the proposed strict bounds against the deposited rational entries by realifying each Hermitian inequality and testing leading minors with integer arithmetic. Only then does it subtract the calibration margins.

For the converse, every phase-only outcome with delay through m has probability a trigonometric polynomial of degree at most m averaged over the input's sweep spectrum. Two ensembles matching all m complex moments give identical reports. For each Hermitian quadrature make a block matrix with its first compression and the **negative** of its second. Append diag(I,−I). Let F map a Hermitian matrix to its trace pairings with these 2m+1 matrices. A positive definite W in the kernel has two diagonal blocks of equal trace. Normalizing them gives the desired ensembles.

The verifier proposes a matrix W by numerical projection and rounds it to 10⁻⁹. It certifies the following inequalities with integers on the deposited entries, using the real Frobenius inner product and the row Gram matrix of F.

* Smallest row singular value above .02, W above .008 I, and ‖FW‖₂ below 10⁻⁶.
* For dimensions (6,16) at m = 7, ‖W‖F below 4 and calibration change δ in F below .000020.
* For dimensions (3,3) at m = 1, the respective bounds are 9 and .000002.

Indeed the change in F costs at most 3 × 10⁻⁷ √(2m(u²+v²)) for block sizes u,v. For **each** compatible calibration, correct W orthogonally to the true kernel. The required Frobenius change is bounded by

    (10⁻⁶ + δ ‖W‖F) / (.02 − δ) < .008.

Positivity survives. The matching preparations may depend on the calibration. Each normalized block of rank r has r² Hermitian perturbation directions on its support. If r² > 2m+1, preserve trace and all moments while moving in a nonzero direction until an eigenvalue reaches zero. Iteration gives matching ensembles of rank at most three through seven sweeps and **pure** matching launches at one sweep for N and P. Thus no uniform strict mean separation is possible earlier, even if the target class for a single linear score includes only pure launches. [Matching pure launches](pure_overlap.md) also exist through seven sweeps, so processing these phase means nonlinearly still cannot distinguish all inputs. Spatial and internal comparisons remain open. A [transfer test](split_phase.md) checks these scores after a different separation.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.phase_witness"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_phase_witness"
~~~
