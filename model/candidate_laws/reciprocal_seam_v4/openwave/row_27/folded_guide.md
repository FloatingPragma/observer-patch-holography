# The six holders fold back in the signed port survey

**288 and 480 are five exchange links apart. Their chart displacement is exactly the same as from 480 to its neighbour 483.** The first signed responses take five and one records respectively. Converting that chart to a uniform physical ruler would require more than a common change of scale.

[Checks](test_folded_guide.py) · [Signed survey](../row_26/slab.md) · [First arrivals](../row_26/steady_front.md) · [Clock comparison](alternating_range.md) · [Regional overlap](../row_26/regional_overlap.md)

## 2a · The measured increments

Use the [Level 4 archive](../row_26/slab.json), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The enrolled links and port identifications come from the archive. The signed colour tests, aligned pilots and equal-link reconstruction are the [survey protocol](../row_26/slab.md). Write a²=(1+1/√5)/2 and b²=(1−1/√5)/2, both roots positive. Use x,y,z as in that protocol. Positions here are relative to **288**, distinct from survey observer 0.

| Guide index | Holder | Port pair to next | x | y | z |
|---|---:|---|---:|---:|---:|
| 0 | 288 | 1→2 | 0 | 0 | 0 |
| 1 | 291 | 1→2 | a | −b | 0 |
| 2 | 290 | 0→3 | 2a | −2b | 0 |
| 3 | 481 | 2→1 | 3a | −b | 0 |
| 4 | 483 | 2→0 | 2a | 0 | 0 |
| 5 | 480 | | a | 0 | 0 |

All five links are bridges in the full 5,113-holder component. Summing the survey residual over either side of a bridge leaves only the residual on that edge, which must therefore vanish. The positions follow exactly by adding half the outgoing minus incoming pilot vectors. The test checks the bridge cuts and the independently recovered coordinates.

## 2b · Two checks on the ruler

**Adjacent lengths.** The first four links have unit length. The last has length a≈.850651. Even a fixed positive definite inner product cannot give all five equal lengths. If (a,b), (a,−b) and (a,0) had the same norm, the parallelogram identity would force (0,b) to have zero norm. Thus the [common spacing D=T](../row_26/steady_strain.md#2b--what-physical-calibration-would-have-to-preserve) cannot apply to these displacements in any such calibration. A length assigned separately to each contact or a different spatial reconstruction needs an independent test.

**Arrivals.** Use the occupied [ordered reference](../row_26/ordered_reference.md) with fresh copies, signed launches and terminal colour passes. Count continuing records including waits. A serves 12 and 34. B serves 01, 23 and 45. These follow-ups compare the first nonzero pass difference, observed in both directions.

| Same displacement | Pair | First appointment | Further records |
|---|---|---|---:|
| (a,0) | 05 | B | 5 |
| (a,0) | 54 | B | 1 |
| (a,b) | 14 | A | 3 |
| (a,b) | 23 | B | 1 |

The first two rows use the same [±π/2 and common-ray protocol](../row_26/steady_front.md), also used for 23. The [14 comparison](outside_pulse.md) uses ±π/6 with an aligned first colour. The shortest sequence of active contacts accounts for each delay. At a common duration T the mean of opposite travel times cancels fixed clock offsets. A timing rule depending only on displacement with identical endpoint delays would therefore fail already on 05 and 54.

A causal **lower bound** from chart distance alone allows slower arrivals. It gives neither 3D on 14 nor 5D on 05, where D denotes one proposed physical link length. The [alternating-clock bound](alternating_range.md) needs a three-link lower bound. The endpoint test needs a five-link lower bound. Each requires independent evidence for the travel length or compulsory traversal of the intervening physical links. A colour response does not establish a light path.

## How much height is available?

Relative to **survey observer 0**, the residual enclosure of the [full reconstruction](../row_26/slab.py) gives

    −.400272720 < lowest z  < −.400272718
     .300903954 < highest z <  .300903956
     .088712711 < guide z   <  .088712713.

A distribution symmetric about any guide position and contained within this survey slab therefore has **|Δz| < .2122** in chart units. The upper face is closer. This applies even to locations between holders within the slab. The [regional calculation](../row_26/regional_overlap.md) tests that support assumption. No measured thickness of an effective energy distribution follows from a list of locations.

All guide bearings lie in the same plane. Neither long traversal adds a third independent direction. The earlier [angular obstruction at 290 and 481](../row_26/slab.md#2b--angular-comparison-at-the-gravity-sources) allows even the other surveyed holders. The broader chart resolves height, but those two centres still lack a positive round-sky quadrature.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_folded_guide"
~~~
