# What clock can the shared causal set support?

**2b · The same order constrains every receiver.** Home 0 and home 79 or 319 compare the [same delivered versions](manifest.json). On these graphs, even allowing **a different nonnegative volume for every individual version**, the reference order cannot make all four-write and eight-write diamonds accurate four-dimensional flat volumes with constant clock rates at their respective origins. Some relative error must reach **5/11**, about 45%. This finite result tests a particular identification of the events, clock and volume.

[Exact comparison](diamonds.py) · [All intervals and sign counts](diamonds.json) · [Literal enumeration and breaking control](test_weave_readings.py) · [Which order](CONSENSUS.md)

## The inference being tested

The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex), `prop:source-net-alexandrov-volume`, `thm:source-count-clock` and `prop:source-count-clock-error`, starts with a suitable population, a light-cone approximation and a volume estimate. In a flat four-dimensional diamond the target volume is proportional to the fourth power of the proper separation of its tips. A common volume weight then cancels in clock **ratios**. [SourceCountClock](../../../Lean/Time/SourceCountClock.lean) proves the positive-root and error arithmetic. It takes the volume comparison as input. The [synthesis](../../../paper/observers_are_all_you_need.tex), `thm:drawing`, gives embeddings with different curvature signs for the same finite order.

Take a candidate population that both receivers actually have. Each event is an active version at an origin, ordered by ancestry through the previous self and neighbour versions. Use all origins, count a shared event once, and keep the sides of the cone. A diamond at origin i runs from local version b to b+g. At offset t it contains all homes at graph distance at most min(t,g−t) from i. We check both including the tips and omitting just the tips. The [contact order](GAUGE.md) inside a write is finer and distinct.

## A finite bound, independent of the weights

Give event (j,b+t) any weight w ≥ 0, shared across every diamond containing it. Write S(b,g) for the sum of diamond volumes over **all** origins at this start and span. For every available start on both recorded meshes,

    S(b,8) ≤ S(b,4) + 4 S(b+2,4) + S(b+4,4).

Proof. Sum the number of times each event appears. At j the multiplicity in a layer of radius r is the size Bⱼ(r) of the ball about j by symmetry of graph distance. In these two delivered graphs B(1)=4, B(2)=10, B(3)≤19 and B(4)≤31 by enumeration. For offsets 1 through 4 the large multiplicities are at most 4, 10, 19, 31. The three smaller open diamonds together give 4, 10, 20, 40. The other offsets follow by reflection. Including tips preserves the inequality. Multiply by each weight and sum. The outer bounds use the actual networks. Degree three alone is insufficient.

Suppose origin i has ideal target kᵢ g⁴, with kᵢ positive and constant across these windows. Origins may run at different rates. If all fractional errors are ≤ ε, summing and dividing by the common short target gives 16(1−ε) ≤ 6(1+ε), hence ε ≥ 5/11. Even an exact fit with varying additive geodesic clocks would require **some four-write span to take at least two thirds of its enclosing eight-write duration**. Indeed, let q be the maximum short/long duration fraction. The two end halves sum to one, so their fourth powers sum to at most q⁴+(1−q)⁴. The middle contributes at most 4q⁴. Hence 5q⁴+(1−q)⁴ ≥ 1 and q ≥ 2/3.

For g = 8, 12, 16, 24 and 32 we also check every available 2g window. Five g intervals starting at offsets 0, g/4, g/2, 3g/4 and g with coefficients **1, 1, 3, 1, 1** cover the multiplicities. This gives ε ≥ 9/23. As a control, the first inequality fails on a cubic grid with nearest neighbours in the maximum norm. These checks use exact integer counts.

## What the two receivers find

Six spheres have at least nine active versions. Both seven-write runs lack the tips and are reported with empty comparisons. In L2-8303, home 0 has 18 and 93 open events at spans four and eight. In L1-7302, giving unit weight only to a triggered sign, the sum over origins for the first long interval is 2,116 against the bound 524 + 4×364 + 432 = 2,412. Moving the window changes these measured sign counts. The multiplicity proof covers any such changes.

This result extends the [fixed-count test](../unison_tide/ORDER.md). It permits shared event weights learned from the whole history. It does not test an arbitrary selected subset of centres, a different order, weights depending on both tips, or a reconstruction whose total finite-spacing, curvature and clock errors reach the bound. A weight belongs to the event for this argument. The interval along a body is a geodesic separation only if independently established.

## A different population suggested by the paper

The same paper's `prop:paired-distance` treats **matched pairs of reports** on two patches as events. It needs a common null label s, a fixed split a+b=1 of null momentum, independently variable transverse reports yA and yB and a free split of the longitudinal delay under tests of reachability. The extra coordinate is √(ab)(yA−yB). This gives a test before a spacetime fit. Hold the weighted mean ayA+byB and the longitudinal separation fixed. Increase the measured difference yA−yB. The predicted squared transverse range increases by ab times the change in its squared difference. Reserve one pair and check both arms can signal across the predicted threshold. Copying one packet to two homes supplies no independently variable difference. No such pair population has yet been identified on these spheres.
