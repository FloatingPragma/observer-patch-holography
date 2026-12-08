# Row 16 · Deuteron (binding and quadrupole)

**Well-posed on observer records.** Official requirement ([OW-16](../../../../evaluation/openwave_criteria.json)):
"Demonstrate deuteron binding below the sum of the proton and neutron masses and measure its electric quadrupole."
[All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)). The local grade is Open.
No OPH paper or Lean module mentions a deuteron.

An independently oriented charged and neutral three-tag pair saves 931/144 exchange units on one joined contact. The matched all-red control saves 943/144 and the mixed contact cannot exceed both like contacts on this meter. The bound compound, separation threshold and aligned quadrupole remain open. [Measured comparisons and controls](../experiments/tagged_profiles/README.md)

## The observation

Slow neutrons captured on hydrogen emit a 2.22 MeV gamma line (n + p → d + γ), read on germanium or crystal
spectrometers; photodisintegration has the same threshold. The deuteron's electric quadrupole moment, about
0.286 e·fm², comes from hyperfine molecular-beam spectroscopy of D₂ and HD (Rabi's group, 1939). It requires spin one
and a tensor force. In an OPH universe: a weighing observer W reads three arms on matched replicas (joined, p alone,
n alone) against the same vacuum reference and open exterior; an alignment observer A holds a spin-orientation record;
charge receivers read signed charge on nested, surveyed apertures along A's axis and across it, on an ensemble symmetric
under exchanging the partners' placements. The quadrupole is the agreed difference of those readings.

## The chain

1. **open (first open link)** Identified p, n and d by records independent of supplied tags: [rows 13](row_13.md) and
   [14](row_14.md).
2. **proved** If the deuteron's colour and weak counts equal the sum of the nucleons', m_p + m_n − m_d is unchanged by
   a common energy per unit of load
   ([`work_difference_invariant`](../row_02/native_mass_identifiability/NativeMassIdentifiability.lean#L38);
   [exact test of the free-body premise](../premises/free_body/README.md), row 16).
3. **open** A preparation of the separated pair: on this law only a booked or declared transport supplies one (same
   record, PR-157).
4. **open** Clock and energy calibration M2 (PR-15) for MeV.
5. **open** Aligned spin one (PR-47) and a surveyed length unit (PR-160 Partial, row 20) for the quadrupole. On the
   complete small spheres the field of the
   [declared construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) is a free wave
   sector with two spatial directions on a closed sphere, and a field in three directions needs an additional
   localization map ([E16](https://ldc.floatingpragma.ai/evidence.html#E16)). For ranges and bearings the remaining
   link is the experiment that reads them with a stable angle estimator on the complete sphere. Beyond one cell that
   description holds no three-axis quadrupole tensor and no pair of spatial turns that fail to commute, so the aligned
   spin one that the quadrupole needs has no counterpart there.
   Three directions exist on one cell (flagship `thm:rank-three`, [row 06](row_06.md), link 1).
6. **standard** One-pion exchange gives a tensor force that mixes a D state into the ground state; the mixture gives the
   quadrupole and the measured ratio of quadrupole to binding.

## The premises

- In the [register](../../../../../docs/registers/OBSERVABLES.json): `pc-proton`, `pc-neutron` (Partial);
  `ow-16-deuteron` (Partial, on other laws' evidence only); PR-47, PR-15 (Open); PR-157 (Partial).
- Supporting only, supplied pieces: one three-tag composite at a time binds on the row 13 meter ([row 13](row_13.md),
  link 4).

## The experiment

After rows 13 and 14: on the row 13 three-cell chamber of `level202-r7904` (home 48006002, donor 48006004, facing owner
48006007), P places the identified p and n on adjacent owners, with every exterior mouth open to vacant cells in the
joined and both separated arms. W reads exact first and second moments and certifies weight below the floor of every
separation. Controls that can fail: pp, nn and all-red pairs on the same cells (pn binding equal to all three within the
interval marks a meter identity); a rotated orientation. Quadrupole arm: replicas conditioned on A's alignment record,
nested apertures on two axes; the tensor must rotate with the alignment, an unaligned mixture must read zero, and
placement exchange must leave no dipole about the charge centre. Seconds of exact work beside
[tagged_composites.py](../row_13/tagged_composites.py), with a
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider) replay of the chamber. Run before the
prerequisites, the same design only commissions the instruments: on the meter's form, any binding and orientation
dependence it shows are shared by pp, nn and all-red pairs.

## The challenge

A reading of the row takes "electric quadrupole" as a static shape: a charge cloud about a centre. In quantum mechanics
a quadrupole exists only for spin one or higher and is defined on the aligned state; a placement-defined second moment
measures the preparer's placement, and on another law recentring reversed its sign. OPH reads it as the agreed
difference of nested aperture readings on an aligned, placement-symmetric ensemble. The reading also takes three
directions of space as given. The declared field on the complete small spheres has two spatial directions, so the
three-axis tensor is a reading on the three directions of one cell or on a decoded third direction, which needs an
additional localization map.

## Answer to OpenWave

The row asks for deuteron binding below the separated nucleons and its electric quadrupole. In an OPH universe the
requirement reads: a weighing observer compares joined and separated arms on one reference, and charge receivers read
nested apertures on an ensemble aligned by a spin record. Proved: the binding difference is offset-free when the
inventories add. Not yet shown on Reciprocal Seam: identified nucleons and deuteron, a native separated reference, the
energy calibration, aligned spin one and a ruler on the records of the compound. The declared field construction is
a free wave sector with two spatial directions on the complete small spheres, so beyond one cell the native
description holds no three-axis quadrupole tensor; three directions exist on one cell.
