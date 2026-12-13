# Measuring charge about the fifth occupied seat

For seat j use the holder's right and left electric readings in thirds of e. Let c be the position of the fifth occupied seat, found from occupancy alone. Use actual links along the path, counting through the vacancy.

    qⱼ = (Fⱼ − Fⱼ₋₁)/3
    Sᵣ = Σⱼ qⱼ [|j−c| = r]                  r = 0,…,5
    H = Σᵢ Fᵢ²/108 + (π/4) Σactive i (I−Sᵢˢʷᵃᵖ)
    D = Σfour visits [Σᵢ mean(Fᵢ²)/108 + (π/2) Σactive i Pr(oddᵢ)]

The headline uses the means of Sᵣ over **all attempts**. Both sides contribute. Count a vacancy as zero, distinguish it from an occupied neutral seat, and use fresh copies at each chosen stop. The separate exchange test reads the odd outcome of the label swap including its link write. Use separate copies for incompatible settings. D is a duration response in radians per four records.

## Simulated releases

The ten holders in [the receipt](data/mobile_charge.json), from 1557806147 to 1557806862 in the order stored, count continuing records including waits. Start at the agreed release, with the faces parked. Repeat the contacts by left seat in four visits A (6,2), B (7,1,5), C (4,8,0), D (3), numbering from zero. Each visit uses exp(−iH). Holder 1557806145 on the left waits. The two exterior fluxes are zero. Keep the parked link in the electric sum.

| Launch | Mobile contents | Parked | Left flux | Mobile charge |
|---|---|---|---:|---:|
| N | 6 colours, 2 lowers, 1 upper, 1 vacancy | upper | 0 | 0 |
| P | 6 colours, 1 lower, 2 uppers, 1 vacancy | lower | −3 | +1 e |

Each colour contributes +1 third, each lower −3 thirds. Both neutral labels give zero. The totals are fixed. Interior fluxes add the mobile prefix charges to the left flux.

Prepare the two sweep lines of least stationary D within each supplied signed colour sector symmetric in neutral labels. The equal coherent sum over which neutral slot is vacant is preserved because a swap permutes or transports the slots and their electric writes agree. The [N calculation](https://github.com/FloatingPragma/observer-patch-holography/blob/f83a1f6176277981e59d6db839a95af0d05a51eb/model/candidate_laws/reciprocal_seam_v4/openwave/row_13/mobile_nine.md) and [P calculation](https://github.com/FloatingPragma/observer-patch-holography/blob/f83a1f6176277981e59d6db839a95af0d05a51eb/model/candidate_laws/reciprocal_seam_v4/openwave/row_14/mobile_charge.md) check mode selection. In [the source](https://github.com/FloatingPragma/observer-patch-holography/blob/f83a1f6176277981e59d6db839a95af0d05a51eb/model/candidate_laws/reciprocal_seam_v4/openwave/row_14/mobile_charge.py), `basis` and `lift` select and expand the P lines. `visits` propagates each pair on 2,520 layouts times five colour directions and computes the shell, square and odd reports above.

## Unread copies

The [changed rule](CONTROLS.md) records each layout after the first contact set and every later set. Reconstruct its shell matrices by the same arithmetic at each stored count. The transfer between visits then acts on layout probabilities by the squared exchange amplitudes, independently of the unrecorded colour. The full replay checks this reduction on each contact.

## Independent calculation from the records

Run `python3 -I -B headline.py` then `python3 -I -B test_headline.py` in this directory. For a hand check take each four-entry row of `shells` in [mobile_charge.json](data/mobile_charge.json). Entries a,b,x,y in billionths correspond to the two lines separately and their normalized sums with relative amplitudes 1 and i. The measured two-dimensional operator has diagonal a,b and upper entry x−(a+b)/2−i[y−(a+b)/2]. To check a strict lower bound f in the same units add the allowance to f and verify

    a > f
    4(a−f)(b−f) > (2x−a−b)² + (2y−a−b)².

Negate the entries and bound for an upper test. These are exact integer tests in [above and below](headline.py). They cover every superposition and mixture in that pair. One sweep only rephases the two coefficients. Thus the four offsets cover any later chosen count for exact lines with undisturbed evolution. The stored second cycle repeats the comparison. No continuous observation of one trial is assumed.

Use `profile` to compare the independent centre sums, `uniform` for the mixed control and `duration` to add pre-visit readings on each single line. Add 4 × 9/108 to the internal P price for its parked link. Superpositions can change a single sweep's cost. The stationary comparison uses individual line prices.

Offline arithmetic accepts the supplied records. Rebuild the simulation and calibrations separately in the matching RER checkout with its numerical dependencies installed.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs \
  "$m.row_13.test_mobile_nine" "$m.row_14.test_mobile_charge" \
  "$m.row_14.test_profile_control" "$m.row_14.test_marked_charge" "$m.row_15.test_nine_meter"
~~~
