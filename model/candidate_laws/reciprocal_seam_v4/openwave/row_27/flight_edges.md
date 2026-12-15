# The pilot changes sign before the packet reaches either end

**Four readings cross the same threshold three times while the mean position moves left at every sampled stop.** The packet spreads to both sides. A receiver sampling the whole path gives a constant comparison, as expected from the carrier team's full-aperture conservation argument. The changes seen through two fixed taps therefore require no end reflection and give no evidence for a turning point of a body.

[Follow-up predictions](flight_edges.json) · [Integer propagation](flight_edges.py) · [Independent generator check](test_flight_edges.py) · [Seven-holder comparison](free_pilot.md)

## 2a · Keep the launch and move the ends out of reach

Use holders 570 through 586 inclusive in the carrier-motion team's 931-place path, numbered from zero. This is the same Level 202 registration as the [collision test](paired_ranges.md), run `level202-r3000`, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The receipt lists the 17 addresses in order from 1597603170 to 1597603694 and the 16 registered priorities. We selected the segment and window after exploring the paths. The flights are simulated follow-ups.

Enrol consecutive contacts, park faces, use a colour-1 background and zero link flux with a supplied fixed exterior. All three colours have equal charge. Prepare a single change at local position 7 (1597603159) in colour 2 or at position 8 (1597603158) in the equal positive sum of colours 2 and 3, with respective amplitudes 1/√2 and −i/√2. Let the [registered matching rule](../../dynamics.py) run without intervention. Stop fresh copies after two through five sweeps of five continuing records each, waits included.

On each copy draw one of positions 6 and 8 with equal probability, at 1597603156 and 1597603158. Use the same independent F5 pilot on the other arm, colour 2 with probability 1/4. Route to the original four receivers A through D, including silence. Record B for two marks and C for alternating reports 0101 or 1010. The supplied preparation, common colour basis, routing and pilot comparison are unchanged. On separate copies compare all terminal positions with no colour selection.

| Stop | Possible occupied interval | 1 − 16 C/B | Mean position relative to 7 | Left of both taps | Right of both taps |
|---:|---:|---:|---:|---:|---:|
| 10 | 4…12 | .84269 | .04511 | .12500 | .26072 |
| 15 | 3…13 | −.16019 | −.23600 | .50758 | .30492 |
| 20 | 2…14 | .85534 | −.60696 | .55312 | .28807 |
| 25 | 1…15 | −.16019 | −.76231 | .58160 | .31293 |

For a support bound include both movement and staying at every live contact. Neither endpoint is reachable until 26. The optional replay also runs all 931 positions with the registered nine visits per sweep. It gives identical two-tap populations and cross terms at counts 18, 27, 36 and 45. The matching here is by sweep. No equality of proper durations between the two guides is assumed.

## What changes in the aperture?

Let x and y be the two unit spatial columns propagated from 7 and 8. Each turn on adjacent amplitudes a,b sends a to ((1−i)a+(1+i)b)/2 and b to the exchanged expression. Thus the two colour amplitudes at a holder are x/√2−iy/2 and −iy/2. Sum |x|², |y|² and Im(conj(x)y) over the two taps to obtain X,Y,H. The [alternating detector](free_pilot.py) measures one quarter of the odd sign probability, giving

    B = (X+Y+√2 H)/16,      C = Y/256,
    B − 32 C = (X−Y+√2 H)/16.

The receipt stores X,Y,H with their common denominator. Bounding √2 between 1.4142 and 1.4143 gives signs +,−,+,− about the threshold 1/2, even allowing absolute errors .0002 in each of B and C. Both modes remain resolved in the ideal predictions, with tap determinant above .00007. The errors are requirements on total preparation, routing, detection and sampling.

* Remove the launch phase coherence. H drops out and X−Y still alternates. The two launch locations have different probabilities of entering the aperture.
* Choose one tap uniformly from all 17. Then X=Y=1 and H=0 at every count by orthogonality. Both rates above acquire the same factor 2/17. The contrast stays exactly 1/2.

**2b · Scope.** By [the four-reading obstruction](ThreeCrossings.lean) the two-tap record cannot be a fixed quadratic ratio with positive denominator on a single increasing parameter. This rules out that assignment of a single free trajectory to these pooled readings. Neither the path index nor the centroid is an independently calibrated spacetime position. The test leaves a field or extended packet description open and gives no gravitational bending measurement.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.flight_edges"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_flight_edges"
# With the original path available
.venv/bin/python -B -m "$m.flight_edges" --verify model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/collision_paths.json
~~~
