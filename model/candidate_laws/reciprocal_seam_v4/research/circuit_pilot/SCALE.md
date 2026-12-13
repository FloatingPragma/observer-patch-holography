# Does the scale follow the source when the ends are removed?

**The earlier peak does not survive this control.** On the two largest circuits the lower-second quartet has a root mean square colour distance of 4.14 links. The strongest raw static response moves from seven to eight links. After removing the lowest line at each nonzero wave number, the response continues changing up to half the circumference. The [earlier four-to-five-link feature](../free_records/README.md#23--what-do-the-test-charges-see) on an open path cannot by itself identify a physical core radius.

[Direct phase test](pilot.json) · [Independent pulse reconstruction](replay.py) · [Static calculation](bands.py) · [All modes](bands.json) · [Controls](test_pilot.py)

## What observers read directly

The [twelve holders](README.md#the-actual-operations) prepare the minimum line for the ordered quartet C L C C. The signed incoming link before its first rank is zero. This is a translation-invariant source around the ring. Each possible location of the first rank contributes equally. On two copies the holders apply phases exp(∓iεF) with ε=10⁻⁵, where F is the sum of the signed link readings over a chosen window. After two agreed intervals read that same sum. Divide the plus-minus difference by 2ε and by the number of links. All endpoints are actual enrolled owners. The phase pulse and matching of local exposures are supplied.

Measure every final link after perturbing a single link. Translation around the ring and linearity then predict the response to w consecutive pulses from the single-link record r. Add r[(i−j) mod 12] over every receiving and driven link in the window and divide by w. Compare with an independently applied window pulse. The RER calculation propagates the derivative of the launched amplitude directly.

| Driven width | Observed in the pilot | Predicted from one link | Independent links |
|---|---:|---:|---:|
| 1 | −.693489 | −.693489 | −.693489 |
| 2 | −1.030832 | −1.030832 | −.693489 |
| 3 | −1.173233 | −1.173233 | −.693489 |
| 4 | −1.243990 | −1.243990 | −.693489 |
| 6 | −1.319223 | −1.319223 | −.693489 |

The maximum difference between the direct and translated predictions is below 10⁻⁸. The independent derivative agrees within 10⁻⁶. Every induced reading on the vacant ring is zero. A spatially extended response of the prepared medium accounts for these data. The calculation needs no extra width-dependent coefficient. This dynamic reading is distinct from the static energy curvature below.

## A static comparison with no walls

At each length take the first lexicographic simple enrolled circuit of [the same Level 1 sphere](README.md#the-actual-operations). Its exact owner order is deposited in [the mode table](bands.json). The two source orders are L C C C and C L C C, with the other two obtained by reflection. Fix the incoming integer reading at zero before the first rank. Define the radius as the RMS of the three shortest graph distances from the lower to the colours, averaged in the unperturbed minimum. Form the same normalized second difference as on the open path, perturbing signed readings on w links. Use widths through half the circumference for endpoint separation. A perturbation of the entire ring is a pure circulation control.

With four occupied ranks write x for the first position and m for the ordered enclosed vacancy counts including the closing gap. Use states exp(i k x)u(m)/√n, k=2πq/n. A vacancy transfer across the first rank changes x by ±1, multiplying that matrix element by exp(±i k). All other transfers leave x unchanged. The resulting finite matrices are H(q). The lowest price E occurs at q=0 by taking absolute values. Use its normalized positive vector z. For every relative placement the link profile fⱼ(m) is fixed by the occupied cuts. Form

    yq(m) = z(m) Σⱼ fⱼ(m) exp(i k j)/√n.
    χq = (4/108) ⟨yq, (H(q)−E)⁻¹ yq⟩.

At zero wave number remove the component along z before solving on the orthogonal complement. For a window vector b with w ones, the normalized weak curvature is

    R(w) = 1 − Σq |Σⱼ bⱼ exp(i k j)|² χq / (nw).

This follows from differentiating the minimum line at zero source, as in the [open-path derivation](../free_records/README.md#23--what-do-the-test-charges-see). The constant one is the curvature of the frozen source. The factor nw follows by Fourier normalization and the frozen cost w/108. Negative values mean the source rearranges strongly in the chosen preparation. They give no negative bare coefficient. The weak external differential is an extra instrument.

Subtract the contribution of the lowest eigenvalue of each nonzero q block, including every vector in that line. Retain all other excitations and the complete q=0 response. The subtracted contribution describes the lowest propagating band. At large q it may include internal deformation. This subtraction is a diagnostic, with no assumption that it recovers a physical coupling.

| Seats | Rank of lower | RMS distance | Width of minimum R | Lowest band fraction of response trace | Width of minimum after subtraction |
|---|---|---:|---:|---:|---:|
| 12 | First | 3.479 | 4 | 91.98% | 6 |
| 16 | First | 4.294 | 6 | 95.08% | 8 |
| 20 | First | 4.688 | 7 | 98.16% | 10 |
| 24 | First | 4.835 | 9 | 98.83% | 12 |
| 12 | Second | 3.443 | 4 | 90.68% | 6 |
| 16 | Second | 4.043 | 6 | 90.86% | 8 |
| 20 | Second | 4.143 | 7 | 93.64% | 10 |
| 24 | Second | 4.144 | 8 | 95.45% | 12 |

A window shifts the mean flux as well as its two endpoint charges. A separate control replaces b by b−w/n around the entire ring. The endpoints agree, the circulation vanishes and the frozen price changes. The normalized result is [nR(w)−wR(n)]/(n−w). For the lower second the residual minima under this additional subtraction occur at 4, 8, 10 and 12 links. A fixed onset still fails. The [direct twelve-site check](test_pilot.py) reconstructs the susceptibility from the original charged columns without the Fourier reduction, verifies every wave number and compares both window choices.

The charge ruler here is one electric third, distances count enrolled links and the zero-cost exterior is specified. No charged excitation mass, continuum limit or conversion to physical momentum has been derived. The numerical control tests this source and two readers. It does not exclude scale dependence in other sectors of the interaction.
