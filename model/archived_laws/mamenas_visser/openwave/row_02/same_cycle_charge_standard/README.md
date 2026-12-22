# Source work against a population-resolved charge reference

The two stations replay the authenticated split-return contacts for owners 185 and 1642. Each of the four blank, single and paired lots starts with two marked returns. A mark counts as withdrawn when it leaves its return, including trials that stop short of the held material address. The pair trials leave both returns empty in 32,751 and 32,750 of 32,768 starts, while both requested placements succeed in 30,939 and 30,951. The difference is a recorded withdrawal without arrival. All population records retain the refusal and restoration books, including separate operating and supplied reset work. [Design](DESIGN.md) · [Complete route and refusal tapes](../closed_return_cycle/README.md) · [Calibrated counts](records.json.gz)

The independent bench clocks a marked-sector work rung and exchanges one charge at a time with a compensating lender. Its supplied reversible pulse deposits either one rung per withdrawal or two on the first withdrawal and one on the second. Both directions recover the announced population and work record. The calibrated rung is 0.336707 and 0.335787 in inverse native exposure at the two stations, each with simultaneous radius below 0.007908. The source test uses the booked cold placement of the archived local comparator as its work chart. Carrying that chart onto the long return and attaching the charge dispenser are supplied operations. The archived material restores its addresses under the route instrument. [Source cold-clock comparison](../charge_sector_floor/README.md)

At the held cut, the field meter reads the signed edge coordinates and forecasts electric energy for the same load. A separate electric energy bank verifies the forecast. The held pair includes the charge-neutral triangle. The banks then report gross preparation work, signed reverse work and separate operating debits. If (S) is the held source cost, (F) its electric work, (C) the forward operating charge and (R(k)) the reference energy with (k) marks, the forward meter reads (S+F+C+R(k)-R(2)). Subtracting the field and operation and adding the independently calibrated reference credit (R(2)-R(k)) gives (S) in the lender's convention. The signed refund gives the same result. With the linear credit, the measured source costs span 0.543612 to 0.544560 for a single load and 1.087258 to 1.089113 for both, with simultaneous radii below 0.008263 and 0.016171 respectively.

| Work control | Raw connected work after field and operating costs | After population calibration |
| --- | ---: | ---: |
| Linear reference | −0.000053 to +0.000071 | −0.000053 to +0.000071 |
| One additional rung per source load | +0.000030 to +0.000213 | +0.000030 to +0.000213 |
| Nonlinear reference | +0.336148 to +0.336258 | −0.000458 to +0.000395 |
| Paired source debit | +0.336242 to +0.336326 | +0.336242 to +0.336326 |

The ranges include both stations and both directions. The simultaneous raw radius is below 0.001420, as is the corrected radius except for the nonlinear reference, where it is below 0.009328. The additive control increases each single load by 0.336179 to 0.336328. That change cancels from the four-load contrast. A nonlinear reference and a supplied pair debit each produce a raw connected signal of one rung. The independently booked population correction removes only the reference effect. [Finite work identities](SameCycleChargeStandard.lean)

A uniform per-mark energy shift leaves every compensated transition unchanged. Comparing terminal energies across initial combined inventories of zero, one and two marks would insert zero, one and two times the same arbitrary shift. Repeating the forward and return experiment inside each conserved inventory gives no such term and cannot set the common zero. The calibrated result is reversible charging work relative to the supplied lender and its clock. A physical OW-02 claim requires an independently grounded charge transfer and native field and operating-work measurements on the freely returned source.

## Replay

From the repository root:

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_02.same_cycle_charge_standard
```

Add `--archive PATH` to reauthenticate the original sparse sphere data. The reference and work records are seeded draws of the declared instruments. The replay independently rebuilds the native transport counts and checks the archived upstream receipt. Run the exact work identities from `Lean/`.

```sh
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/same_cycle_charge_standard/SameCycleChargeStandard.lean
```
