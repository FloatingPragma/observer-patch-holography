# Can a gravitational comparison weigh one excitation?

**Only after establishing what the observers are enclosing.** A static exterior measures the total active mass length of a preparation. The difference between two preparations can include changes in the supports, internal motion, radiation and binding as well as the tested excitation.

**[A second sufficient comparison](lapse_volume.md)** combines a calibrated volume excess with the ratio between two clocks and a radial null inequality. [The collective measurements](group_return.md) expose the need for a source control even where the relative price is tightly bounded.

[The catalogue lookup](gravity_index.md) uses the actual central history. Under the stated assumptions it bounds the total mass length that could coexist with that history. The two synthetic loaded and blank measurements below test what a more complete survey could determine.

[Calculator](weigh.py) · [Synthetic controls](weigh.json) · [Checks](test_weigh.py) · [Whole energy versus rest mass](../rest_reference/stress.md#from-a-whole-source-to-one-rest-mass)

## A comparison with no fitted pull

Use the [static spherical branch](../row_27/exterior.md) with zero vacuum offset, a compact source, a transparent vacuum annulus and common units. Use the same inner area radius R on each arm. An observer marks one excitation in the loaded preparation. Repeat the preparation with the same trap, apparatus and surrounding records but no excitation. Account for any change needed to remove it. Repeat at several placements or with a second preparation if the common source is in doubt.

In units c = ℏ = 1, for each arm independently infer h = 2μ/R in three ways.

1. [Two volume-matched entropy comparisons](annular_mass.md) at R and 2R determine h if their geometric premises hold. Alternatively use independent proper volumes of those balls.
2. For [the tagged ray](../row_27/exterior.md#the-records) let z be the ratio of received and emitted proper intervals. Then h = (z²−1)/(z²−1/2). Retain the bearing as a separate prediction of this same geometry. The reply count at one station is a different observation.
3. A probe released at rest measures j = −d²r/dτ² initially. At x = r/R the same h must equal 2x²Rj. Take x = 1 and 2. A local ranging acceleration needs the conversion in [the release comparison](../row_27/exterior.md#released-probe-and-the-missing-source).

An empty intersection excludes this common interpretation at the stated errors. For loaded and blank intervals [u,v] and [x,y], and independently bounded other contributions [a,b] in units of mass length divided by R, the excitation's inferred interval in those units is

    [(u−y)/2 − b, (v−x)/2 − a].

The code uses exact rational interval arithmetic after the supplied readings. Its illustrative instruments use one part in 10⁹ absolute error on z and Rj and .00001 on each normalized ball gain. Two generated controls with h=.010 and .009 recover [.000499998,.000500002] for Δμ/R. Swapping the clock, inner ball or release data between arms defeats the consistency check. If the supports can contribute anywhere from zero to .0005, the same data admit zero excitation mass. Neither arm is a v4 detection.

## Which mass would that give?

Under the source normalization in [the static theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2471-L2507), G_N = 1/(4η). In ordinary units the active mass difference is c² Δμ/G_N with μ a length. Only with a length calibration, the coupling and an identified isolated rest preparation can this be used for kilograms. Energy is then mass times c². The weight of a supported object in a specified environment is a force and is a separate reading.

Require the same source on both sides of the theorem. To assign a rest mass to one excitation, verify zero net momentum in its rest comparison, control multiplicity, momentum spread, supports and binding, and establish equality of the active mass and invariant rest energy in the admitted limit or by an independent recoil check. For a moving source use a calibrated energy-momentum reconstruction. For a charged object with an exterior field include that field's stress or bound its effect before using a vacuum inversion. A signal can gravitate with no rest mass of its own.

This direction of inference can eventually weigh catalogue entries. **OW-26 tests the opposite direction.** Its prediction needs independent material stress and a coupling fixed before reading the releases. Using the inferred mass to predict the same pull would be circular. OW-27 also needs the time and deflection of the same signal.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.weigh"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_weigh"
~~~
