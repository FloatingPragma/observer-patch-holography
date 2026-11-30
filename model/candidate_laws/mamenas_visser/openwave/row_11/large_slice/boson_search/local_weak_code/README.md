# Can a heralded local code give a weak doublet?

A local two-line code on the two archived scalar gateways reproduces the dark return of a weak doublet in a half-turn order test. Both banks resolve that return on all 530 offered preparations. The same fixed code gives out-of-plane clicks under the independently calibrated booked turn. Interchanging its two labels leaves the calibrated charge reading unchanged. [Frozen comparison](design.json) · [Observer receipt](receipt.json) · [Executable](__main__.py)

## Independent readouts at the same appointments

The ordinary paired replay compares the original source with the parked source at matched elapsed receiver clocks. The enrolled receiving contacts are (2,10) of row 6,396,871 and (3,8) of row 7,961,450. This verifies 6,344 original comparison bits and 720 terminal bits. On separate copies of the actual paired stocks the collective clock reads the rotational scalar. The changed order instrument addresses one port while its partner stays parked. All failed plane heralds contribute zero to the attempted return. [Paired archive replay](../scalar_material_probe/README.md) · [Collective clock calibration](../collective_scalar_clock/README.md)

The count-four marked gateway calibration fixes the first axis $a$ and its angle $\theta=0.484861446476$ rad. The first nonparallel archived centre axis fixes the perpendicular $b$ by projection. Use the plane of $a,b$ for both local orders, with independent projection onto its normal $n=a\times b$ to check closure. The supplied local control applies half-turns at physical axes $a$ and $(a+b)/\sqrt{2}$. The native fractional control applies the actual count-four turn about $a$. The exact reference for either basis follows from the same axes, frozen before the input preparations are read. [Booked weak-axis calibration](../scalar_neutral_mixing/README.md)

## Dark return and out-of-plane click

In the ordered frame $a,b,n$ the two local half-turns restrict on the plane to the real matrices $\operatorname{diag}(1,-1)$ and the swap of its two basis lines. Their products in opposite orders differ by sign on the plane and agree on its normal. The dark-port detection probability per offered start equals the plane-herald probability. A reference which retains only successful heralds gives conditional dark probability one. This preparation passes the order criterion even though the two physical axes are at 45°.

For the booked fractional material turn the normal captures a fraction $\sin^2\theta=0.217235954451$ of a prepared $b$ input, and zero for $a$. For each offered stock the joint probability of the plane herald and an independent subsequent normal click is this fraction times its original $b$-line probability. The receipt checks the amplitude calculation on each unconditioned preparation. An exactly closed two-line weak action would give zero at that normal read on every encoded input. Reconstructing the projected pulse as a closed unitary would discard the measured escape events.

| Receiver | Prepared arms | Dark order resolved at both labs | Out-of-plane click resolved at both labs | Independent scalar differences |
| --- | ---: | ---: | ---: | ---: |
| 6,396,871 | 324 | 324 | 297 | 51 of 162 |
| 7,961,450 | 206 | 206 | 179 | 30 of 103 |

Each of the two independently seeded simulated banks uses 1,048,576 trials per panel. The simultaneous 99% probability margin is 0.002553. It includes the scalar clock, plane herald, order reader, escape reader and separate charge calibrations. Scalar responses compare the original and parked-source preparations on independent copies without the plane filter.

## The signed charge step

The same Coulomb clock standard distinguishes one marked unit from its clear reference using two isotropic comparison stocks. Both local code lines read one marked unit. Exchanging them has exact calibrated charge change zero, for either direction. Separately preparing one clear and one marked reference gives opposite charge jumps for a supplied interchange. Both simulated stations resolve the positive jump relative to zero on that control. The simultaneous absolute margin for the step is 0.169 source units. Thus the order reading gives a dark return even though its candidate local ladder has no charge step in the tested observer meter. [Independent Coulomb clock calibration](../../lepton_search/electron_spin_charge.md) · [Finite charged-current unit step](../../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean)

The dark return is a positive order comparison on the heralded local instrument. The fixed code fails closure under the booked turn and its measured charge step is zero. This excludes using this local code as the charge-stepping action of the finite weak doublet. The archive supplies the preparation, paired clock dates and the fractional setting. The local half-turns, projection and reference are added controls. A different code or an independently coupled shared phase must supply its own closure and charge readings.

Replay from the research root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.local_weak_code
```
