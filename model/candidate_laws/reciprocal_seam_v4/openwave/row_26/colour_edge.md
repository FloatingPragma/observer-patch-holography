# Can the same colour contribution balance a moving charged preparation?

**The two ends of the positive guide require disjoint conversions.** Even giving each end an independent choice of mixture, no common multiplier on the measured log colour dimension cancels both entropy changes. This tests the same mobile preparations used to study binding and charge.

[Readings](colour_edge.json) · [Calculation](colour_edge.py) · [Checks](test_colour_edge.py) · [Separate volume comparison](end_volume.md)

## 2a · Start with one local setting

Use the two stationary lines of [N](../row_13/steady_floor.md) and of [P](../row_14/mobile_charge.md) on the ten-holder Level 202 path of radius 7,904. Release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Retain the companion at 1557806145, the exterior and the writes. The ordered holders and file digests are in the receipt. These are simulated follow-ups with supplied line preparations on the closed guide, before the [gap intervention](../row_13/gap_gradient.md).

On matched continuing records including waits, 1557806147 and 1557806862 each report vacancy, upper, lower or any colour. Retain every launch. Change the probability t of preparing line two, keeping the line choice unreported. Each end has a distribution q(t)=(1−t)q₁+tq₂. The full inventory distinguishes the four cases on the complement. Common colour symmetry gives three equiprobable colour labels within the last case. Hence the local invariant comparison has entropy H(q) and the missing colour index contributes Z=q_C ln 3. These follow from the recorded labels and sector condition alone.

For q′=q₂−q₁ a proposed stationarity of H+cZ requires

    c = (q′ · ln q) / (q′_C ln 3).

Since H″=−Σ(q′ᵢ)²/qᵢ, the required c lies between the two endpoint values over the entire line segment. This tests vanishing first variation, with one-sided derivatives at the endpoints.

| Reader | Z′ | Required c over 0 ≤ t ≤ 1 |
|---|---:|---:|
| N, either end | +.055079 | 1.7231 to 3.1937 |
| P, 1557806147 | +.010105 | 3.5649 to 4.2649 |
| P, 1557806862 | −.129321 | 1.3645 to 1.8957 |

The nominal values are rounded. With an independent ±.00005 allowance on each recorded input frequency, ball arithmetic keeps the P intervals inside (3.2,4.6) and (1.3,2), respectively. This is a conditional precision test. The [stationary-line certificates](../row_14/mobile_charge.md#which-charge-appears-at-which-distance) and [neutral comparison](../row_13/steady_floor.md#counting-the-lines-and-numerical-scope) specify their own sector and numerical allowances. A trial estimate would also need sampling errors inside the stated budget. At c=1 the two full P entropies move in opposite directions at every mixture. The [two additional phase settings](end_volume.md) test a much wider class of local area and volume prescriptions.

## What changes across the other eight positions?

Each preparation has nine interior cuts. The calculation also predicts the mean log dimension Z and both invariant entropy derivatives at t=1/2 by resolving the number of positives k, both neutral occupancies and the lowers on the prefix. The complement determines the same inventory. Flux follows from that inventory and the fixed incoming cut. For each layout the common six-positive singlet splits into conjugate representations across the cut.

| k | Dimension d and left × right multiplicities |
|---|---|
| 0 or 6 | 1 with 1 × 5, reversed at 6 |
| 1 or 5 | 3 with 1 × 5, reversed at 5 |
| 2 or 4 | 6 with 1 × 2 and 3 with 1 × 3, reversed at 4 |
| 3 | 1 with 1 × 1 and 8 with 2 × 2 |

Within each sector keep the layout and multiplicity amplitudes together as matrices B₁,B₂. Left and right comparisons have unnormalized blocks Σ BⱼBⱼ†/2 and Σ Bⱼ†Bⱼ/2 up to transpose. Their eigenvalues contribute −λ ln λ. Each full local entropy adds the shared mean of ln d once. A sharp layout measurement before the comparison would erase coherences. These interior predictions require supplied coherent tomography of the accessible multiplicities. Only the end test above uses ordinary local frequencies alone.

The calculation uses thin singular value decompositions on the occupied support, dropping singular values below 10⁻¹³. The checks compare direct entropy differences at the central cut, sharp end frequencies and all four offsets. Ideal line mixtures recur after four records. Only one visit crosses any particular cut. The other three act within the two sides, preserving sectors and both local spectra. Recurrence therefore makes these quantities constant through the crossing as well. This argument uses exact stationary lines. The finite numerical residual of one sweep alone would give no uniform-in-time guarantee.

At equal mixture, the P half cut has Z′≈−.029463 and full local derivatives +.095161 and +.038690 nats. Across the same line transfer the four-count action derivative changes by .0621054 radians on N and .0809489 on P. A nonzero action signal is compatible with the failed endpoint cancellation. No inference of proper area, fixed volume, free rest mass or a calibrated gravitational coupling follows from these label counts.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.colour_edge"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_colour_edge"
~~~
