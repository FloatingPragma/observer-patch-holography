# A charged excursion with the same path as its control

**Transfer into two calibrated charged lines differs by a factor of 30.66. After dividing by the same transfer with a booked crossing the strength is .499698 on both.** This cancellation holds at every delay for a single excursion out and back. A changed interaction on the same instrument breaks it.

[Readings](matched_return.json) · [Calculation](matched_return.py) · [Independent checks](test_matched_return.py) · [Two charged lines](charged_ports.md) · [OW-23](../row_23/README.md)

## Change just the crossing

Use the registered v4 ten from 1557806147 through 1557806862 on the Level 202 radius 7,904 guide, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These simulated follow-ups keep the zero exterior, stationary faces, all writes and four continuing counts A,B,C,D per sweep. Start before A with the [held N line x](../row_15/nine_meter.md). Holder 9 (1557806862) has an upper on N and a lower on P. In P the first nine have gained one unit of charge, with all ten still neutral.

Holders 8 and 9 now restore their scheduled exchange on C, alongside contacts 4 and 0. In the booked comparison they pay the held electric price on C and immediately apply one complete exchange including the write. Keep everything else identical. After the sweep the P frequencies are .034799954 and .069641961 respectively. Their ratio p = .499698076 is the only strength calibration below.

The design borrows the departure and return question from the [v3 experiment](../../../reciprocal_seam/openwave/row_13/collective_charge/temporary_return/HANDOFF.md). All rates, clocks and operators here come from the v4 guide.

## Predict two resolved transfers

Prepare the same two P reference lines t used in the [sign readings](charged_ports.json). The sweep angles come from the local two-quadrature contrasts at release and after one held sweep. On fresh copies send x through the restored sweep and compare the output with t using the even exchange of the two complete copies. Repeat with t as input and x as reference. Write W = 2 Pr(even) − 1. For pure copies W is the squared overlap. All attempts enter the denominator.

| Signed angle per sweep | Booked W | Native W | Native / booked | Changed / booked forward | Changed / booked reverse |
|---|---:|---:|---:|---:|---:|
| −.001375839 | .000006935 | .000003465 | .499698 | .55751 | .53645 |
| +.012760746 | .000212585 | .000106228 | .499698 | .11261 | .13646 |

Both original columns hold in both directions. In the booked sweep one can move the complete crossing from just after C to just after D at cost of a scalar phase on each successful direction. D exchanges only on link 3 and a complete crossing changes only flux 8. Thus booked W is exactly the squared modulus of the summed initial sign contrast from the earlier two-port trial, independently of the choice of split into two answers. Multiply this forecast by p to predict native W. The four predictions miss by less than 2 × 10⁻¹² in replay. The line choices were explored earlier.

The changed rule halves only the exchange coefficient on contact 8 when holder 7 reports positive, controlled coherently without recording it. Holder 7 idles on C. This preserves both free spectra. Its own opening ratio .183221 fails all four forecasts. The receiver resolves a spectator-dependent contact. Unequal ratios alone would admit that explanation.

## Why propagation cancels in the effective action

On every crossing between N and P the two orders are LU and UL. Flux 8 changes from 0 to 3 in thirds. That link's generator in the two orders is

    H = diag(0, δ) + g [[1,−1],[−1,1]],    δ = 9/108,    g = π/4.

All other terms in C commute with the exchange including its write. Both off-diagonals of exp(−iH) equal b = i exp(−i(g+δ/2)) g sin(Ω)/Ω with Ω² = g² + δ²/4. The booked off-diagonals are 1 from N and exp(−iδ) from P. Hence the forward and return blocks of the *entire sweep* equal their booked counterparts times b and exp(iδ)b. In particular p = |b|².

Let T and R be booked forward and return blocks and V the held P sweep. Eliminating one intermediate P amplitude from the linear transfer equations gives the excursion term in the inverse N equation, up to the common minus sign and two sweep delays,

    booked     R (I − sV)⁻¹ T
    native     exp(iδ) b² R (I − sV)⁻¹ T = i p R (I − sV)⁻¹ T.

Expand for |s| < 1. Every coefficient is proportional before projection onto any launch or receiver. Every visible pole has the same residue ratio, including after a common shift of the frequency reference. A zero in the booked reading supplies no ratio. This proof isolates one crossing in each direction separated by any held propagation. Repeated unrestricted visits with survival and other companion charges would require a different intermediate operator.

## A test of the complete returned signal

Retain the P answer after one crossing sweep. Wait 0, 1 or 6 further sweeps with exchange 8 held. Restore the same choice of crossing once and ask for N. Keep all misses. At counts 8, 12 and 32 the booked probabilities are .037360, .012644 and .016719. The native probabilities are .009329, .003157 and .004175, equal to the booked readings times p². No P line preparation is needed here.

To test the phase as well, supply a coherent equal choice between the two schedules. Leave no record of the schedule. The intermediate P flag and final N flag must preserve coherence within each answer. With unnormalized returned components X (booked), Y (test), the joint bright frequency B at relative phase −i is ‖X − iY‖²/4. Write a and d for the respective single-schedule success probabilities. Then

    ‖Y − i p X‖² = (1+p)d + (p²+p)a − 4pB.

At absolute error 10⁻⁸ per raw probability including rounding, freezing p at the inferred value costs at most (1+6p+p²) × 10⁻⁸ on this squared residual from the three rates. Relative to ‖X‖ the residual is below .0019 for native and above .30 for the changed contact at every delay. This bounds the whole output discrepancy on this input even without recording the internal arrangement. The receipt also gives the zero-phase bright frequency.

The opening calibration costs less than 2.2 × 10⁻⁷ on p. On either line a ratio W / W_booked costs less than .0046 at the same absolute rate tolerance. These are resolution requirements conditional on matched preparations, reference lines and coherent apparatus. The calculation does not certify sampling or implement a controller. The first line is closest in folded phase and the second has the lowest stationary duration price on the selected guide. Neither supplies an independently established lightest freely propagating charged excitation. This test isolates the scheduled crossing and bounds its normalized response. A running effective interaction in another process remains open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.matched_return"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_matched_return"
~~~
