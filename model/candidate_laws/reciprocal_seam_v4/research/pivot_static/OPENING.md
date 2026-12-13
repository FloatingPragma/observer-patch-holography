# Does one fixed double energy pay for the strict write?

**No within this comparison.** The [fixed generator](README.md) conserves its mean during subsequent motion. A sharp double carrying a constant additional price cannot also pay for the [original opening](../../../reciprocal_seam/electric.py) across the following two preparations.

[Check on the complete four output terms](test_opening.py) · [Gauge check](GAUGE.md) · [Graph, reference and release](../pivot/WINDING.md)

Keep the same six holders, arm and active contacts. Start a double at 4, with 7 vacant. The six clockwise readings all equal r. Adding a common r is a circulation and leaves every outward sum unchanged. On independent copies compare the electric readings and the six exchange minus probabilities immediately before or after the completed 4–7 write. Count every collar outcome. No exposure interval elapses between opening and this test. Use the same phase calibration as the flight. The arm contributes the same constant to both readings.

Before opening all six pivot switches act trivially. After opening two of them move the occupied edge to different, previously empty edges. Each gives minus probability 1/2. The exchange mean therefore increases by 2g with g = π/4. The 4→7 reading becomes r or r+3 with equal weight. The other five stay fixed. For the sum of the two measured contributions the increase is

    Δ⟨H⟩ = 2g + ((r+3)²−r²)/216 = π/2 + (6r+9)/216.

With r = 0 and r = −3 the two increases differ by **1/12** in phase units. After subtracting the measured initial field, any fixed difference of rest prices between the double and the two singles cancels in this contrast. Errors smaller than 1/24 on each inferred increase separate the predictions. Changing a uniform rest price or adding a constant energy to the collar cannot do this work.

There is a second obstruction even for a single calibration. On the definite input the variance of H is zero. Immediately after the write the two outgoing exchange contributions have squared norms g² each and are orthogonal to one another and to the original occupied edge. On that original edge the two diagonal prices have variance ((6r+9)/216)². The total variance is therefore

    2g² + ((6r+9)/216)² > 0.

The test applies H to the actual columns, retaining the coin and contrast, and checks both moments. The variance argument assumes exact conservation of the energy distribution, which is stronger than matching the measured means. A sharp scalar energy offset cannot change the variance.

This excludes a closed energy-preserving write with only those fixed offsets, the stated extension of H to the unopened double and unchanged surroundings. A driven write, an incoming repair interaction with its own spread, a changing exterior or a different operational energy could change the prediction. To distinguish them, compare the change in the surrounding observers' readings at both r values against the independently predicted difference above. Assigning the measured deficit to a new balance by definition would supply no independent result.

    m=model.candidate_laws.reciprocal_seam_v4.research.pivot_static
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_opening"
