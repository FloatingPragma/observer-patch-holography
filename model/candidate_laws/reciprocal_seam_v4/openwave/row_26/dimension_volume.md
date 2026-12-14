# Can three spatial dimensions be necessary while the volume remains uncertain?

**Yes, even on the very records that require a third spatial direction.** In the stationary flat comparison below the same four observers enclose 408.6951555 or 440.7496775 cubic light ticks. Both placements satisfy every tested causal relation, with identical clock rates. This ambiguity of 7.84% relative to the smaller example is a lower bound on what the selected records leave undecided.

[Order and dimension proof](../slice202/ranges_space.md) · [Two placements](dimension_volume.json) · [Exact comparisons](dimension_volume.py) · [Independent volume test](test_dimension_volume.py)

## What the observers agree on

Use the seven Level 202 [histories](../slice202/ranges.md) with 86,526 commits and the home event of origin 1510014976. Radius 13,952, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Observer 0 starts at its own home. Different receptions of the same report remain distinct events.

The seven receiver histories alone fit two spatial dimensions. With the extra home event, three are necessary and sufficient for an exact flat description with stationary receivers and constant positive clock rates. The lower bound permits unequal rates and arbitrary starting epochs. The [two-report obstruction](../slice202/ranges_limit.md) excludes a stationary flat extension on a different enlarged set even with more dimensions. None of these statements establishes the dimension of every moving or curved reconstruction.

## The same readings permit different volumes

In both examples give all receivers equal units and simultaneous home events as a **choice of fit**. Set the limiting speed to one. Keep the previous positions and emission event except for N₂ and N₃, the suppliers 1597151119 and 1597151113 of observer 0. For the four vertices on the common rest slice take

    C  = (0, 0, 0)                B  = (3727.270, 0, 0)
    N₂ = (.530, −.645, z)         N₃ = (.530, −.645, −z).

For every .510 ≤ z ≤ .550 the squared distances increase or stay fixed with z, including those from the extra home. The endpoint checks use integer squares. Each of the 21 receiver distances remains strictly between its first arrival threshold minus one and that threshold. All seven first receipts of the extra report remain 9279, 9278, 9280, 9280, 7395, 7394, 7396, with the home spacelike to every receiver home. This checks the whole selected order because the receiver clocks run at the same constant rate in these fits. At z = .500, the two suppliers acquire an unwanted causal connection. At z = .600 both lose a required connection to C.

Volume has a precise meaning once the geometry and the region have been specified. The proper spatial volume of the tetrahedron bounded by the straight faces in this fit is

    V = |det(B−C, N₂−C, N₃−C)|/6 = 3727.270 × .645 × z/3.

The ratio of the endpoint volumes is 55/51. Counting the agreed events cannot select one of them. The same ambiguity affects the spacetime volume swept out by the static tetrahedron for one tick. A calibrated density of independent spacetime events would be extra information. For the distinction between causal order and the volume correspondence in causal set theory, see [Surya's review](https://link.springer.com/article/10.1007/s41114-019-0023-1). The observer journals have selected worldlines and repeated receipts. A constant event density throughout a spacetime region has yet to be shown.

## A comparison that would separate the endpoints

Let N₂ launch a pulse at a tick boundary and time **six immediate round trips** to N₃ on its own clock. Under prompt reflection and straight propagation at the limiting speed, the elapsed duration is 24z. The endpoints predict 12.24 and 13.20 ticks. With total error at most .19 tick, including accumulated turnaround and launch uncertainty, asking whether the final return has arrived by tick 13 distinguishes them. One round trip occupies the same integer arrival bin in both cases. Waiting for the next local commit on every leg gives 24 ticks in either fit. Thus forwarding a message between recorded appointments cannot substitute for this optical test. The journals contain no such echo measurement.

Even a successful optical test in a flat calibration would leave the [local clock scale in curved reconstructions](volume_glue.md) to establish. In a static description with optical spatial metric h and local clock ratio N to the chosen reference, the proper volume is the integral of N³ against the optical volume element. A calibrated map of clock ratios and optical distances could therefore supply a volume comparison. For the [finite gravity implication](lapse_volume.md) the region, its boundary and the reference must also be identified across preparations. This tetrahedron supplies no gravitational acceleration or lensing measurement. A [further recorded home](moving_volume.md) rejects the shared station placement of both examples.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.dimension_volume"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_dimension_volume"
~~~
