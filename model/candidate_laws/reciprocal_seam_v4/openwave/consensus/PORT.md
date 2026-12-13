# Can a weak turn weigh the upper?

**The two receivers can detect a difference between the price paid in flight and the price paid by a reference. A common shift per upper leaves the booked reports unchanged.** Even a second pulse separated from the first by a free wait measures only a difference unless the instrument's cost of taking charge is known independently.

[Booked service](../../GAUGE.md) · [Calculation](port.py) · [Computed reports](port.json) · [Independent checks](test_port.py) · [Collision and companion comparison](PRICE.md)

## What the booked detector actually compares

Use the [balanced five-level launch](../../CELL.md#source-and-reference) at 16, with a vacancy at 12. The other four labels form the held reference with the four matching link readings. After two matched continuing records, 12 checks for delivery. Apply the booked chart and trial on arrival, with or without the inverse chart, and return the stock. Compare a blade sign at 16. Count every launch. The common electric and exchange calibration is that of the [free contact](../../SPEC.md#the-local-comparison). The held arms, their phases and a reversible source of charge for the driven detector are supplied.

Let a and r denote possible extra phases in radians per count, priced with the convention exp(−iH), for an upper in flight or in the held reference respectively. These are probes of identifiability. For input i the arriving amplitude acquires

    exp(−2i [a 1(i=4) + r 1(i≠4)]).

Exactly one upper occurs across the complete input. Setting a = r changes all amplitudes by the same phase. Any terminal word, including one mixing the two weak labels, gives the same probabilities. The terminal weak turn can draw charge but no free interval separates its components. The identity overlap in the [detector](../../delivery.py) uses only terms with zero residual link write.

On chart 30, 157 trials × 24 blades × two arms give 7,536 joint plus probabilities. Arrival is .99941686 and absence .00058314. The negative outcome on each trial is arrival minus its joint plus probability. Adding 1/18 to both prices changes no probability within 3 × 10⁻¹⁵. Adding it only in flight changes the corrected idle plus on weak diagonal blade 3 from .51628059 to .49418238. The reader resolves a difference even with a fixed terminal setting.

## A stronger Ramsey experiment

The [larger menu](../../test_menu.py) grants a compensated pulse outside the terminal booking. Test that proposal separately. Put an upper at 16, a vacancy at 12 and zero flux. At 16 use port 0 at +π/6 to split the weak alternatives. A local reversible store takes +3 in charge thirds on the lower branch. Use the bare v4 contact n times. At 16 analyse any remaining stock with port 0 or 1 at −π/6, with the same store retaining only the final draw. Record upper or lower at 16 or at 12. Every outcome counts. The shared link from 16 reads +3 only on lower arrival at 12. The store, coherent pulse timing and absence of any intermediate draw record are extra assumptions.

For setting j let uⱼ and lⱼ be the upper and lower contributions to the final upper amplitude at 16 with no extra prices. Calculate each by multiplying the [first pulse entry](../../charts.py), the free stay amplitude and the last pulse entry. Let r here be the extra phase price of the store holding +3 relative to its zero reading. Then

    pⱼ − |uⱼ|² − |lⱼ|² = 2 Re[uⱼ conjugate(lⱼ) z],    z = exp(−in(a−r)).

The two real equations recover both quadratures of z. Copying the intermediate draw destroys the cross term and gives zero in both. The table gives the unconditional upper probability at 16 with the second pulse at port 1.

| Count | Zero or matched shifts | a = 1/18, r = 0 | Smaller singular value |
|---:|---:|---:|---:|
| 0 | .84787436 | .84787436 | .075906 |
| 1 | .42337352 | .42069081 | .037964 |
| 2 | .00000913 | .00000913 | 0 |
| 4 | .86476009 | .84245921 | .075905 |

At count two the upper transfers with certainty. A missing arm makes the inference singular. At count one, absolute error ε per probability gives at most √2 ε/.03796 error in the recovered complex number with exact calibrations. Count zero checks the pulses alone. Count one identifies a−r modulo 2π and predicts the fourth power at count four. The example shifts test detector sensitivity.

## Why another echo cannot assign the cost

For the free and driven alternatives here write C,U,L for counts of colours, uppers and lowers, W = U + L, and Q = C − 3L. Every free exchange and booked port preserves C and W. If the apparatus holds charge R in thirds, compensation preserves Q + R. Consequently

    U + R/3 = W + (Q + R − C)/3

is common to every interfering path on those totals. Increasing a by δ and the store's price per charge third by δ/3 contributes the same phase on all paths at each matched count. Reversing pulses, varying their order or using a collision that preserves the totals leaves this ambiguity intact. A supplied clock for the rotations alone cannot determine the store's price. This argument covers equal elapsed counts and the stated charges.

An independently priced store could remove this particular ambiguity. A common price per occupied stock would cancel even then. The [two isolated nines](../row_15/README.md) differ by one upper, and the complete preparations include the compensating companion. Neither the [mass ordering](../row_14/README.md) nor the two rest energies follow from these comparisons.

## Replay

The enrolled edge comes from Level 1, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are predictions on prepared copies. From the research repository root, omit `--mounted` to check only the deposited wiring.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.port --mounted
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_port.py
