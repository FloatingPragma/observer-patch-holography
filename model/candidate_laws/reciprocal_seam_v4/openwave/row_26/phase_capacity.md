# How much information can a boundary pulse carry?

**The five holders together lose .00321295 nats of capacity to distinguish a pulse when their entropy rises by .00321295 nats.** The cancellation is exact whenever replacing the sender leaves the same four-holder register. A second comparison exposes the limit. The same capacity can accompany at least .002007 nats more entropy.

[Replay](phase_capacity.py) · [Rates](phase_capacity.json) · [Tests](test_phase_capacity.py) · [Matched mass test](contrast_mass.md)

## 2a · The observers and the signal

Use the Level 4 release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups on 291–290–481–483–480. Use the [lag-two preparations](lag_reserve.json) A (reference) and B (rival), rounding as deposited. Each holder counts 18 continuing records, A layer first. The common exterior and electric phases stay fixed.

Before release 291 chooses a uniform native axis v and makes n pairs of [signed port exposures](../row_27/port_pulse.md), positive on v and negative on −v, each of magnitude π/6. Take n=0,4,6 with probabilities 1/12,8/12,3/12. Pad to twelve bookings with cancelling inverse pairs. Single-address control, preserved preparation between bookings and alignment are supplied. No entropy data select the angles or their probabilities.

Keep the transmitted label for sorting trials only. At 480, for v along (0,1,φ) with φ the golden ratio, read the aligned port. For n=0,4 the frequency is 1/3. At n=6 it is **.330695664 on A and .330795805 on B**. Errors of .00004 per frequency still distinguish them. The test checks the last setting independently by propagating a reflection through the eighteen visits.

## An information bound with a saturating pulse ensemble

For each sender label reconstruct the output from colour frequencies on fresh copies. Grant joint tomography, for instance by sharing all five outcomes from local [complete basis comparisons](../consensus/duration_source.md#two-ways-to-weigh-the-same-release). The simulation evaluates the equivalent output matrices directly. Define χ as the von Neumann entropy of the pooled output minus the mean entropy at fixed label. This is the Holevo information, an upper bound for a measurement of the label. No single-shot decoding theorem or collective communication rate is assumed.

Each pair rotates the colour by π/6 about v because the two ports are conjugate orthogonal rays. The twelve axes are the normalized cyclic permutations of (0,±1,±φ). They occur in antipodal pairs and their second and fourth moments are δᵢⱼ/3 and the sum of the three delta pairings divided by 15. This follows by summing coordinates with φ²=φ+1. For cosine c of the total angle, average conjugation of X over these axes. Expanding the rotation as cI+(1−c)vvᵀ+sin(angle)[v×] gives

    (c² + 2c(1−c)/3 + a) X + (a−b) Xᵀ + (a+b) tr(X) I,
    a = (1−c)²/15,    b = (1−c²)/3.

Averaging c=1,−1/2,−1 with the stated probabilities yields tr(X)I/3. Thus before the common release the pooled preparation is I/3 on 291 times the unchanged four-holder marginal. Every unitary code applied to 291 alone preserves that marginal. Subadditivity bounds the pooled entropy by log 3 plus its entropy H₄, and these pulses attain it. At fixed label all five together have unchanged entropy H₅, even after the release. Consequently

    maximum full χ over local unitary codes = log 3 + H₄ − H₅.

The result holds at every later common unitary stop. For this pulse ensemble the table compares the full χ with χ retaining 480 alone. The replay averages the channel explicitly and propagates the pooled and labelled outputs separately. Common rotations relate all axes at fixed angle, preserving either output entropy.

| Preparation | H₅ | Pooled entropy | Full χ | χ at 480 |
|---|---:|---:|---:|---:|
| A | 5.14537991 | 5.30969071 | .16431080 | .00001561 |
| B | 5.14859286 | 5.30969071 | .16109785 | .00001445 |
| Weak W | 5.15063792 | 5.31169803 | .16106011 | .00001558 |
| W + (A−B)/2 | 5.14659107 | 5.31169803 | .16510696 | .00001617 |

As a control, test the full exchange of two copies with either the same or independent labels. Twice the even probability minus one gives the respective purities. The log ratio of same to independent **increases** by .005832 from A to B. That simpler measure gives the wrong sign for a decreasing area.

## 2b · What would make this an area law?

The [lag-two identity](lag_reserve.md) fixes the four-holder marginal exactly on the ideal matched family. There H₅+χ is constant, including along mixtures. For the rounded A,B the pooled entropies differ by less than 10⁻⁹. This gives a source mechanism for entropy balance conditional on matching the retained register. The physical [G4 premise](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L281) additionally requires proper-volume matching and a positive calibration connecting the edge to surveyed area. The information identity alone supplies neither. In particular χ and H₅ share input statistics.

**A test independent of any proposed function of χ.** Use W from the [weak weights](boundary_signals.json), then prepare W+t(A−B) for 0≤t≤1/2 by directly mixing the calibrated stationary lines. All ten endpoint weights are positive and normalized. The signed expression describes probabilities, without subtracting any observations. The endpoint full χ values straddle A's by −.00325069 and +.00079616. Continuity gives a trial with exactly A's χ. Concavity of the pooled entropy bounds it below by the smaller endpoint value, hence at least .0020073 nats above A's. At equal χ the same increase is required in H₅.

Thus if this family has the same independently measured proper volume and H₅ is its bulk entropy, **no area determined by full χ alone** passes the [ceiling allowance](reserve.md) of .00060234 nats. A volume restriction that keeps H₄ fixed could avoid this failure. No gravitational mass is inferred.

These are numerical comparisons on the specified ensembles. As a sensitivity check allow trace distance 10⁻⁶ on every pooled and conditional output, preserving the continuous mixture protocol. Each entropy then costs at most 10⁻⁶ log 242 plus binary entropy at 10⁻⁶, below .000021 nats. Indeed measure in the lower-entropy matrix's eigenbasis. Diagonalization by this read can only increase the other entropy. Couple the classical outcomes with mismatch probability at most the trace distance and charge at most log 242 on mismatch in addition to the binary flag. Four entropy errors preserve the straddle, two preserve the pooled gap above the allowance. This is a required calibration, without a sampling claim.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.phase_capacity"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_phase_capacity"
~~~
