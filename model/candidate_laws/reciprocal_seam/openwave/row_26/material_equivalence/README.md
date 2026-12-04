# What motion do outside observers record when the birth source can recoil?

The six source owners and exterior ring belong to the two Level 202 cuts in
the [material source and force experiment](../source_force/README.md).
The shared guard is 1597173357. Its exterior neighbour 1597173359 is the ring
mouth. On independent preparations the guard opens as either an upper single
or a vacancy. A source comparison must specify which bonds can act between
the launch and the readout.

With all twelve source bonds and six ring bonds active, the two neutral
probe encodings give opposite initial impulses. Their mean exchange first
changes at fifth order, by $1837t^5/80$ in the gauge-covariant exchange
reading. Each of the two inward bonds joining the shared guard to a birth
supplies half the coefficient. Parking both removes it. Releasing the
source thus changes a prediction of the isolated guard experiment.
[Recoil, measured hands and source-bond controls](MATERIAL.md)

The same ring distinguishes mechanisms for motion. Across ten matched probe
and medium preparations the launch data recover a flat common diagonal
potential. Switching the shared guard on every trial or the private guard
on 66/101 of trials gives the same mean source energy. The leading vacancy
response at the mouth changes from second to sixth order. A vacancy first
transferred to the ring also changes a later
tag arrival with the source disconnected. A local phase measurement of its
material contact cost predicts all 144 held station probabilities for those
material flights. Booking an additional primary repair lets the receivers
count the converted stock separately.
[Position measurements](POSITION.md) · [Equal-energy sources](RELOCATION.md) ·
[After contact](AFTER_CONTACT.md) · [Mid-flight repair](LIVE_REPAIR.md)

## Measurements and controls

- Start with the two calibrated neutral probes of the six-station ring. Let
  the twelve source bonds and six ring bonds act together. Count the tag at
  named stations and read the signed exchange on the mouth bond, including
  sectors in which material has crossed the source contact. Test the
  all-exposure cancellation obtained when the other source bonds are parked.
- Compare switches at the private and shared guards at matched mean energy.
  Keep the outside detector fixed and retain the distance and history of
  each active contact.
- To test for a record of an earlier interaction, prepare the shared guard
  and mouth together, then park their bond before the probe is installed.
  Use the ring in its published order, with the mouth at index 0. Deposit
  stock 5 or 6 at station 4 or 5 from its own enrolled reserve. These tags
  carry the same charge. Calibrate with the ring uniformly upper single.
  Use the two conjugate exchange phases from station 4 toward 5 and read
  the real exchange quadrature on that same bond after full vacancy transfer.
  Compare this calibration with withheld localized launches at both
  stations. Count every tag position at
  ring exposures 1/8 and 1/4. Keep every winding of the electric pointer.
  A missed held count, a preparation dependence with zero guard exposure,
  or a difference between the two homogeneous tag distributions rejects
  the corresponding identification.

Row 26 remains open. These observers measure exchanges, stocks and arrivals
on named bonds. To identify a gravitational response one still needs the
change in freely measured acceleration across independently surveyed proper
radii, its source-current dependence and an unfitted strength.
[OpenWave benchmark](https://github.com/openwave-labs/openwave/blob/a6d3d669a8ff9c266696e59ad584cae49b38a23a/MODELS.md#L130)

## Reproduce the measurements

From the OPH root, use the Collider checkout at commit
`1fe8ebffd533269d62452c7ec92f0a6fc13eb150` for the signed primary columns.
Each subsequent command compares a complete calculation with its deposit.

```sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.material_equivalence
python -B -O -W error -m "$pkg.kernel" --collider ../large-defect-collider
for reader in material_readings position_forces relocation after_contact live_repair; do
  python -B -O -W error -m "$pkg.$reader"
done
python -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_26/material_equivalence
```
