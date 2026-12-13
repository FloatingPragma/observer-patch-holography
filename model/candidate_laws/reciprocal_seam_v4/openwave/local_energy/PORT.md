# Does the wider interaction preserve the signed charge comparison?

**For the original booked port, yes, given a coherent reference and a calibrated phase correction.** At holder 11 the arrival rate is about one third. Keep the failures in the denominator. Even so, the accepted stock still resolves all twelve signed directions at the port. Leaving a copy of the input label reduces the rank to six.

[Field operation](ISOLATE.md) · [Port and finite gauge theorem](../../GAUGE.md) · [Calculation](isolate_port.py) · [Probabilities and controls](isolate_port.json) · [Independent tests](test_isolate_port.py)

## Preparation and measurement

Use the same Level 1 chart and manifest as the [field comparison](ISOLATE.md#the-discriminating-records). Hold four singles along 10 → 36 → 39 → 37 → 78. For each possible input i at 10, the last four holders carry the other labels in the [balanced reference](../../CELL.md#source-and-reference). The flux on each oriented segment is the cumulative charge in thirds up to the preceding holder. With C the oriented face matrix, remove the transverse component by orthogonally projecting this flux onto ker Cᵀ, obtaining yᵢ. Removing a circulation preserves every charge. Supply a common transverse input at the minimum of the isolated mode, independent of the input label. This requires the continuous oscillators of the experimental operation.

For either construction, visit 10–11, 10–13, 10–11, 10–13 on four matched counts. Measure presence at 11 only at the end. Use a fresh copy for each detector setting. With charge qᵢ the actual write when the stock reaches tip j is −qᵢ on 10–j. Every reverse visit with that label undoes the write. The translated coordinates thus have the same transverse operation for all five inputs. On arrival the oscillator has exactly one quantum for every input and every interfering route. The other modes also carry no label information. The accepted amplitude has the form

    dᵢ = a₁₁ exp(−4i χ ‖yᵢ‖²),

up to a common phase. Here a₁₁ is the [three-amplitude rotation](ISOLATE.md#how-the-holders-can-tell-that-work-continued) for a centre launch. Correct the static phase on the held reference. There is no amplitude filter. The same correction works for both field constructions. Its omission moves some joint probabilities by more than .005 on chart 30.

Then book the original port comparison. Return label k by the original full exchange. For a net write qₖ−qᵢ the driver must take qᵢ−qₖ. The held detector distinguishes that residual exactly as in the [earlier comparison](../../GAUGE.md#follow-the-input-to-the-detector). Only equal charges contribute to interference with the idle arm. After phase correction each joint plus probability is the booked value times |a₁₁|². An unread copy of the input label instead adds the five probabilities without interference between labels.

| Supplied comparison | Arrival | Absent | Raw, corrected, joint ranks | Joint rank with label copied |
|---|---:|---:|---|---:|
| One extra linear pair | .343818 | .656182 | 9, 10, 12 | 6 |
| Five individual seams | .335716 | .664284 | 9, 10, 12 | 6 |

The calculation checks 904,320 joint probabilities per construction against the booked table. Maximum discrepancy after scaling is below 10⁻¹⁵. On chart 30 at rank threshold 10⁻¹⁰ the smallest joint singular value is above .0013 in both trials. The tests independently sum the held detector sectors and check the divergence of every launch, arrival and return.

These are predicted probabilities for a prepared apparatus. The booked operation, the phase correction, the drive and access to the held coherent reference are supplied. The common balance in the [field proof](ISOLATE.md#a-source-action-and-a-conserved-price) ends before the detector is connected. This checks delivery to the original finite gauge comparison. The measurement does not derive the port menu, the choice of coupled mode, the physical global quotient or a restriction to twelve directions for a larger interface.

## Replay

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.local_energy
.venv/bin/python -B -W error -m "$m.isolate_port" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_isolate_port"
~~~
