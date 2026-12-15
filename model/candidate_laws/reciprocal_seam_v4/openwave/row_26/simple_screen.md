# Three determinants give three flat triples through one sweep

**G, H and I compare three colour names after five continuing writes.** With a forward GH turn during preparation they all agree on 1/36 of trials. With its inverse they agree on 5/36. The difference gives an exact derivative at a blank with every triple label equally likely. A second, supplied comparison detects a change even where all the internal pairs have zero slope.

[Predicted records and holder IDs](simple_screen.json) · [Integer replay](simple_screen.py) · [Full marginal checks](test_simple_screen.py) · [Scalar identities](NestedScreen.lean)

## 2a · The reference and the shortest comparison

Use the [nine-holder comparison](nested_screen.md) on Level 202, release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups with equal-charge colours, fixed exterior and matched continuing counts including waits. Supply three independent normalized alternating colour triples on **ADG, BCH, EFI**. At launch each of **GHI, BFA, CDE** takes one holder from each determinant, hence has marginal I/27.

The released layers are DG, GH, GI with BC, CD with BF, DE with AB. DG and BC act within determinants before their members experience any nontrivial exchange. BC commutes past GH and GI. Both early turns give only phases on the blank. The remaining turns are internal to the measured triples. This proves flatness from launch through count five. At six the next DG changes the blank GH swap mean from 1/3 to 5/24. The reference has a finite lifetime.

Use fresh copies and a common colour basis. For a triple let S be the sum of its three swap means and C the real cycle mean. The determinant and symmetric probabilities are p=(1−S+2C)/6 and q=(1+S+2C)/6, leaving r=1−p−q. Invariance under common colour rotations makes the all-same rate 3q/10 and each two-name match rate (1+mean swap)/4. Thus ordinary names determine all three probabilities.

At the blank the logical entropy resolving two octets has slope −q′ log 10 − r′ log 8. This holds even if their degeneracy splits, since the blank is uniform inside the multiplicity block. Including the representation labels adds the opposite slope. These are separate records.

Before release prepare either the result of one native GH turn T=(I+iS_GH)/(1+i) or its inverse T³. This is a supplied preparation, with no alteration of released contacts. For any fixed reading the **difference** of the two means is exactly its derivative for exp(it S_GH) at zero, by expanding the two arms. No fractional free turn is needed. On GHI from count one to five this gives

    S′ = −4/3,   C′ = −4/9,   (p′,q′,r′) = (2,−10,8)/27.

The logical slope is +.23667847 nats per unit t. Take derivatives of the probabilities first. Subtracting entropies of the finite settings would measure something else.

## A separate comparison that leaves the pairs unchanged to first order

Supply coherent phases on the determinant and symmetric **GHI** sectors before DG. For the direction exp(it(5P_det+P_sym)), measure four settings, +i or −i on one sector while leaving the rest unchanged. For any projector P the half-difference of these settings gives the derivative for exp(itP). Weight the determinant contrast by five and add the symmetric contrast. This requires coherent sector control beyond the first experiment. The weights cancel the swap changes. They are not selected by the release.

| Count 1 through 5 | GHI | BFA | CDE |
|---|---:|---:|---:|
| Real cycle slope | −20/27 | 0 | 5/27 |
| All-same slope | −2/27 | 0 | 1/54 |
| Logical slope in nats | −.45834518 | 0 | +.11458630 |

All nine internal pair slopes vanish through five. At counts zero through two all **36** pairs are blind to first order. At count five, twenty cross-region pair slopes are nonzero. The equality concerns derivatives. The individual finite settings can change pair probabilities. The control rules out reconstructing these nonzero logical slopes by a differentiable function only of the internal one- and two-holder marginals at that stop. The exterior observers can recover the all-same event by subtracting their six name counts from three of each colour.

**2b · Required comparison.** If these disjoint triples could be registered as fixed-volume regions, stationarity with a single area coefficient η would require η times their respective area slopes to be +.45834518, 0 and −.11458630. This experiment supplies the entropy side. Matching the same regions and calibrating their proper volumes and areas independently remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.simple_screen"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_simple_screen"
~~~
