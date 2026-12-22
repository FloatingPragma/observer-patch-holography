# Cold charge work relative to an occupied reference

The held source is the formed material at 185/1 or 1642/1 on the authenticated level-13 sphere. Each source comes with its recorded clear neighbour at port 0. Both stations herald the lowest clock line of the marked and clear orbitals. They recorded 57,861 to 68,715 double heralds per 1,048,576 starts, depending on source and station. Each retained sign then prepares two coherent placements of one mark and one clear stock. An observer delays the address read and holds the registered native generator at one address. The relative phase is read with a terminal comparison and an independently supplied quadrature reader. [Design](DESIGN.md) · [Formed source and return records](../native_cut_calorimetry/README.md) · [Joint counts](records.json.gz)

Holding the source gives a signed cold placement gap from **+0.543429 to +0.544474** in inverse native exposure. Holding the return address reverses the sign and gives **−0.544867 to −0.543509**. Holding both addresses gives readings consistent with zero. Recording the location between the two signs erases both phase quadratures. The independently clocked difference of the clear and marked rung spacings agrees with the signed placement measurement. The largest phase counting radius is 0.006329 at simultaneous 99% coverage. The measured change in the placement gap when the other owner switches from clear to marked ranges from −0.000324 to +0.001045. Its simultaneous radius is below 0.012650. These four-load comparisons concern two disjoint booked instruments.

The work reference keeps one mark and one clear stock. Its lower work setting has one marked rung, while the upper setting has one clear rung. Separate clock banks calibrate the difference. In the supplied matched conversion the two stations read forward work of 0.545062 and 0.545169, with the sign reversed on refund and a simultaneous radius below 0.017343. Every matched pulse transfers both the location mark and the work setting. The separate switching-work readings are compatible with zero within 0.004392. Using the upper clear rung instead changes the transfer rate to 72.08–72.17%. An independent switch meter then records +0.63471 to +0.63564 work units per forward start. These pulses are declared couplings. The upper-line control tests whether a displaced energy reading can be supplied by the switch.

The native-only first-contact comparison moved the mark on 524,588 and 524,560 of 1,048,576 starts, with no rise on the work shelf. At zero and full contrast, the two turns used by the matched instrument preserve the marked and clear rung sums separately in the common clock frame. The ordinary delivery and retained comparison preserve the same sums. The desired shelf transition decreases the marked total and increases the clear total. The matched native operations alone therefore cannot implement this shelf on that domain. The reversible supplied pulse mixes these two totals while conserving their calibrated sum on the matched pair. [Exact implications](ChargeSectorFloor.lean)

If (d_s) is the cold marked-to-clear energy at the source and (d_r) is its counterpart at the reference, the fixed-charge exchange reads (d_s-d_r). One mark occupies either position throughout. Adding any common constant to both costs preserves every count in the exchange and every work credit. The experiment therefore fixes the relative cold work for this apparatus. An independently grounded charge reference, together with a signed native field and complete work measurement on the free returned source, is required for the absolute OW-02 rest-energy comparison.

## Replay

From the repository root:

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_02.charge_sector_floor
```

Use `--archive PATH` to authenticate the source and the surrounding gateway records on the formation disk. The herald, interference and work banks are seeded draws of the finite instruments using those preparations. Run the finite check from `Lean/`.

```sh
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/charge_sector_floor/ChargeSectorFloor.lean
```
