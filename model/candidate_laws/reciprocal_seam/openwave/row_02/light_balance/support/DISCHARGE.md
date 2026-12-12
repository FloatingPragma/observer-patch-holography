# Could the five-link price come out as light?

**If the source reads zero charge at the end, the three-hexagon apparatus cannot deliver 5/36 to light from the opening field alone.** Even if every other charge is allowed to scatter, the remaining electric readings require too much work. This is a conditional endpoint test. It makes no assumption about which microscopic stocks observers call a particle.

[Opening and stationary blank](README.md) · [Exact count](discharge.json) · [Calculation](discharge.py) · [Independent checks](test_discharge.py)

## Conditions

At footprint 79044661257994 let A (1553752664) and H (1553752688) each add the signed readings on their own incident links. Use the [same replicas](receipts.json) on release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are calculated comparisons. A zero cut means a zero charge reading in that outcome. A vanishing mean or a [silent distant observer](../../../row_13/local_response/dissolved/README.md) does not suffice.

Keep the aperture closed to material, balanced, and limited to ordinary repairs, their supported reversals, whole exchanges and free field updates. All 104 repair and exchange terms preserve the multiset of outward sums in thirds. A face update changes none of the sums. Six +1 and two −3 readings therefore persist somewhere, even when assignments are uncertain. A neutral packet cannot erase them on these operations. Charge-changing drives, exchange with outside matter and other effective charge definitions require separate tests.

Start with 355/1008 in the field. Allow no extra payment from the controller, matter, incident radiation or other sources. Count outgoing and retained radiation only once. The [positive field decomposition](../../dressed_charge/SCREENING.md#a-cut-measured-by-the-observers) reserves at least ‖E₀‖²/36 for the stationary gradient E₀ with the final outward sums. A release of 5/36 leaves at most 215/1008. Apply the balance per outcome only when energy is controlled per outcome.

## One necessary reading

Write D for outward sums. Let a be A's row of D, v the sum of the rows at both negative sites. For a zero reading at A, the vector u = v − (v·a)a/3 has u·E₀ = −6. Every other degree-three site touches A. If k of the negatives touch A, then ‖v‖² ≤ 4+k and v·a = −k. Thus

    ‖u‖² ≤ 4 + k − k²/3 ≤ 14/3
    ‖E₀‖²/36 ≥ 3/14 = 216/1008.

This already exceeds the allowance. Enumerating all charge assignments gives stronger bounds. The last column counts assignments at or below the allowance, with no claim of a route to them.

| Sites reporting zero | Assignments | Minimum stationary work | Within allowance |
|---|---:|---:|---:|
| No requirement | 36,036 | 47/252 | 24 |
| H | 13,860 | 29/144 | 5 |
| A | 13,860 | 59/252 | 0 |
| A and H | 4,620 | 85/336 | 0 |
| A, H and all three selected balancing sites | 28 | 11/36 | 0 |

All five passing assignments with H neutral have +1 at A. If only **mean** radiation reaches 5/36 and H always reads zero, the fraction p with A zero obeys p·85/336 + (1−p)·29/144 ≤ 215/1008, so p ≤ 3/13.

**Boundary control.** Add the complete hexagon across H–1553752691 with new sites vacant. The stationary difference is now 67/468 and the remaining allowance 79/378. With A and H both zero, two of 84,084 assignments pass, the lowest at 97/468. The three-face exclusion depends on its boundary. Neither an allowed assignment nor this bound weighs the isolated negative single.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support
python3 -B -m "$m.discharge"
python3 -B -m pytest -p no:cacheprovider -q --pyargs "$m.test_discharge"
~~~

## Which observers can exclude the same explanation on all five apertures?

Take the measured charge at **1553752664** and at **1553752999**, the other negative holder. The proposed blank has zero at the first and −3 thirds at the second. Their two reports suffice. This choice came from checking the records after the initial test. Keeping the original partner neutral as well can only tighten the bounds.

| Added face across | All assignments | Within the energy allowance | Also source zero | Also source and H zero | Source zero and other holder −3 | Minimum extra work under the last condition |
|---|---:|---:|---:|---:|---:|---:|
| None | 36,036 | 24 | 0 | 0 | 0 | 37/1008 |
| 688–691 | 360,360 | 134 | 33 | 2 | 0 | 23/1092 |
| 644–968 | 680,680 | 189 | 34 | 9 | 0 | 176/10269 |
| 996–999 | 360,360 | 4 | 0 | 0 | 0 | 1/63 |
| 968–1016 | 680,680 | 189 | 34 | 14 | 0 | 176/10269 |

Short addresses use the same offset 1553752000. Each row tests its own [corrected stationary difference](PHASE.md). The zero-count column uses the two named observers alone. On every allowed assignment matching them, the least possible static field price exceeds the allowance by at least **1/63**. A combined error in that comparison below 1/63 preserves the exclusion, assuming correct signed labels. Even if the readings merely bound a mean output, the same conclusion holds when both observers give the required answers on every trial.

Among subsets of the 13 original individual signed sums, each required to match its blank reading, no single answer excludes all assignments across all five apertures. Exactly three pairs do. Each uses 999 together with 664, 996 or 1016. This minimum concerns the necessary energy condition. A surviving assignment may be unreachable. The result allows an external supplier, a larger chart or a different preparation to give another answer. It sets no rest mass.

[All counts and extremizers](pairs.json) · [Enumeration by occupied sites](pair.py) · [Independent solutions of the cut and loop equations](test_pair.py). Run `python3 -B -m "$m.pair"` and `python3 -B -m pytest -q -W error --pyargs "$m.test_pair"` with the module prefix above.
