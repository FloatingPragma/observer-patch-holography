# Does the measured electric price change on a longer tree?

**The return probability changes. The price difference per extra wait agrees on all four comparisons.** A and B can predict their two readings on the larger trees from the [three-holder calibration](calibrate.md) without fitting any response to those trees. The local electric coefficient recovered from each added arm is 1/108. An artificial 10% change on one arm is detectable.

[Source records and results](wait_tree.json) · [Calculation](wait_tree.py) · [Independent check](wait_tree_test.py) · [Row 23](../row_23/README.md)

## Keep the source and open two more contacts

At A = 3361, H = 3372, B = 3363 use the same sharp source as in the [complete-sphere comparison](complete.md). The lower is at A, the upper at H and B is vacant. Two more contacts of H are enrolled. C = 3375 reports a single with charge +1 in thirds. V = 3366 is vacant.

| Contact | Priority | Primary write in thirds |
|---|---:|---:|
| A–B | 3 | 0 |
| A–H | 8 | −3 |
| H–C | 41 | 0 |
| H–V | 42 | 0 |

These five material records match across the complete spheres at Levels 8, 10 and 13. Observer 0 received the initial loads at A,B,H,C,V at versions 115,114,116,115,117 via slot 2 on Levels 8 and 10 and slot 0 on Level 13. The levels are separate runs. Each archive uses release `20261203-electric-seams-v1`, seed `2026120113`, shot zero. Each [source record](wait_tree.json) includes the [verified manifest and journal digests](complete.json), endpoint rows and home arrivals.

On fresh copies isolate A–B and A–H with neither extra contact, either one or both. Hold excluded arms fixed. Align continuing records from release including waits. All contacts occupy successive records in priority order, then A–B acts again. Prepare initial electric readings by adding the listed primary writes to zero, repeating with the A–B reference set to −1. Supply the balancing exterior, isolation, release and alignment. Use colour 1 as a representative of C's +1 reading. Permuting the three colour names leaves every measurement here unchanged since the only other labels are weak stocks and vacancies. These are simulated follow-ups on the measured contacts.

Let m count the waits of A–B after its first visit. On independent terminal copies take the A–B odd sign at count 1+m, and ask B whether it received the lower at count 2+m. At the zero gate reference the comparison gives

| Extra arms | Waits | Odd probability | Negative at B | Probability of changed stock at the extra leaf |
|---|---:|---:|---:|---:|
| None | 1 | .468822 | .621198 | — |
| C | 2 | .448277 | .616657 | .499759 |
| V | 2 | .448277 | .616657 | .375000 |
| C and V | 3 | .428091 | .610440 | .499759 at C, .437498 at V |

A separate copy at 1+m checks the stock of each extra leaf. Their different transfer probabilities show that A–B alone cannot distinguish these two one-arm extensions.

## Why the earlier calibration predicts the larger trees

Use the [two measured quadratures](calibrate.md#recovering-the-wait-and-checking-the-charge) of the one-wait factor Z at each gate reference, and keep the same r, t and L from the active contact calibrations. The two predicted probabilities on the larger trees are

    Oₘ = 1/2 − Re(r Zᵐ)
    Pₘ = L + 2 Re(t Zᵐ).

Indeed each added visit acts entirely beyond A and B except for the electric prices of inactive links. The complete A–B exchange changes only its endpoint labels and its own link reading. Every other term of the added visit commutes with that exchange, the B charge reader and the A–B electric price. In particular the H–C and H–V exchanges leave the A–H link untouched. The remote part can therefore be passed through either terminal detector, including the final A–B visit, where it cancels with its inverse. Only the extra electric phase of A–B remains.

The only interfering pair in the [original calculation](calibrate.md) differs by placing the lower at A or at B. Each additional wait multiplies that cross term by the same relative electric phase. This proves the power rule under the registered additive generator with fixed exterior and matched records. It does not assume that a general noisy channel repeats independently. The direct replay evolves the complete supports of 6, 24, 12 and 60 words respectively and agrees within 10⁻¹² at both references. The larger-tree calculation is a held prediction from the prescribed local response. The experiment was selected after inspecting the records.

## Separate the changed duration from the electric difference

Use the calibrated two real equations on each tree to recover a complex factor Zₘ(f) from Oₘ and Pₘ. This inversion uses no power rule. At each setting f in {0,−1}, the gate reads f before the lower moves and f+3 after transfer. Form

    Yₘ = Zₘ(0) conjugate[Zₘ(−1)]
    χₑ = −arg(Yₘ₊₁ conjugate[Yₘ])/6.

In each ratio add exactly one named arm e to an otherwise fixed tree. The ordering is always the registered one. For a local quadratic price χ E² the two gaps are 9χ and 3χ. Any added displacement phase independent of f cancels. Subtracting the two trees removes the waits and calibration common to them. On the branch where the incremental gap contrast has magnitude below π this returns the electric coefficient of the added wait. Without that bound it determines the contrast modulo 2π. Without a quadratic price assumption the raw observation is a finite difference at two settings. A reference-dependent exterior effect or a change of the active comparison itself could confound this inference.

| Added arm | Arm already open | Registered χₑ | Changed control |
|---|---|---:|---:|
| C | None | .00925926 | .01018519 |
| V | None | .00925926 | .00925926 |
| V | C | .00925926 | .00925926 |
| C | V | .00925926 | .01018519 |

The changed control increases the A–B electric price only while H–C acts. It leaves all three-holder calibration readings intact. It tests the detector's ability to locate a changed response, and is outside the registered predictions.

A single added arm suffices for one difference. Two permit a matched-duration comparison between distinct active neighbourhoods. Two field settings remove a free common phase offset. Two real outputs recover the complex cross term at each setting without a unit-modulus assumption. The [interval calculation](wait_tree_test.py) varies active and terminal calibration probabilities and the held outputs by 10⁻⁷ around the recorded values. At that resolution the power predictions for each registered probability are within .0001 and the inferred coefficients within .00002 of their targets. No experimental sample size is presumed.

For [row 23](../row_23/README.md) this identifies a change in terminal response explained by wait count at fixed coupling. The test varies the tree and wait duration. It provides no independently calibrated momentum scale or intrinsic running threshold. A common phase for a fixed inventory drops out of every comparison here.

## Replay

The first two commands after setup work offline. The last verifies the complete run manifests and compressed journal hashes, the first material window of each sphere and the selected home arrivals.

~~~sh
module=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
dir=model/candidate_laws/reciprocal_seam_v4/openwave/slice202
.venv/bin/python -B -m "$module.wait_tree"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true "$dir/wait_tree_test.py"
.venv/bin/python -B -m "$module.wait_tree" --archive '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
~~~
