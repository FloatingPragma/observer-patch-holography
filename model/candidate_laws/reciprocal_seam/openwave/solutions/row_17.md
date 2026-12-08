# Row 17 · Nuclear structure (levels, halos)

**Well-posed on observer records.** Official requirement ([OW-17](../../../../evaluation/openwave_criteria.json)):
"Recover nuclear binding across species, excitation levels and lifetimes of halo nuclei." [All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)). The official criteria hold no Reciprocal Seam result for OW-17.
No OPH paper or Lean module treats nuclei.

## The observation

Mass spectrometers give binding energies across the chart of nuclides (the binding per nucleon rises to a maximum near
iron and falls slowly). Gamma spectroscopy gives level schemes. Interaction cross sections of radioactive beams
(Tanihata, 1985) reveal halo nuclei such as lithium-11 with matter radii far above their neighbours, and timed decays
give their half-lives (milliseconds for lithium-11). In an OPH universe: a species is identified by records (constituent
identities, total charge, breakup thresholds); a level is a transition record between identified preparations, read as
a frequency on one observer's calibrated clock; a halo is a set of range readings of an outer constituent from an
independent ruler; a lifetime is the survival distribution of one observer's records of the intact nuclide, ended by a
first-escape record at an absorbing exterior receiver, censored trials counted, on that observer's clock.

## The chain

1. **open (first open link)** An identified bound nuclide: [rows 13](row_13.md), [14](row_14.md) and [16](row_16.md)
   in sequence.
2. **proved** Binding energies and transition lines are within-sector differences when the inventories match, so they
   are offset-free
   ([`work_difference_invariant`](../row_02/native_mass_identifiability/NativeMassIdentifiability.lean#L38);
   [exact test of the free-body premise](../premises/free_body/README.md), row 17).
3. **measured** A clock: the port-zero beat at (5 − √5)/2 on Levels 10, 13 and 202
   ([flagship L3082-3088](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3082)); on Level 10
   the fitted 1.381997 [1.381823, 1.382175] contains the predicted 1.381966, as frequency per unit of booked exchange
   exposure ([clocks, L26-31](../../CLOCKS.md)). A duration per journal version is a required extension (same flagship
   lines).
4. **open** Calibration M2 (PR-15) for levels in MeV and lifetimes in seconds; an irreversible exterior for escape (a
   closed finite chamber recurs and gives no lifetime).
5. **open** A ruler for the halo radius (PR-160 Partial; row 20).
6. **standard** Given nucleons and their interaction, the shell model and few-body methods give levels; a halo's
   lifetime is its weak-decay rate, its size the tail of a loosely bound wave function.

## The premises

- Rows 13, 14, 16; in the [register](../../../../../docs/registers/OBSERVABLES.json) `ow-17-nuclear-structure`
  (Partial on other laws' evidence only); `cosmo-bbn` (Open, [PR-114, PR-170, PR-15]) waits on this sector; PR-15
  (Open); PR-160 (Partial).
- For links 3 and 5 the complete small spheres supply a declared clock of one tick per committed record and a
  declared schedule of one field step per comparison round. There the field of the
  [declared construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) travels at
  c·tick = h√(3/2)Δ to leading order in every direction of a regular patch, and 48 paired pulse tests read its
  predicted signed response ([E20](https://ldc.floatingpragma.ai/evidence.html#E20)). For ranges and bearings the
  remaining link is the experiment that reads them with a stable angle estimator on the complete sphere. A sealed
  catalogue supplies no further ticks, so a survival trace needs a continuing record program with a finite record
  horizon. A halo radius and a survival distribution on that clock need an identified nuclide, a ruler at the
  nuclide's own scale and an exterior from which nothing returns; a complete sphere is closed and its field returns.

## The experiment

After rows 13 and 16: freeze the law, meter, nucleon preparations and clock of the deuteron run, then predict before
running the breakup threshold and subthreshold weight of one three-nucleon assembly of identified constituents on the
same chamber; W reads on its clock, a breakup receiver at an open exterior reads fragments. Controls that can fail:
same-occupancy all-red, contrast-only and exchange-only laws, separated-fragment arms, censored counts. Falsifier: the
held reading outside its registered interval, or binding identical to the all-red control. Levels on this assembly need
sampled phase spectroscopy on the [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider); the
halo comes last, with a ruler and the clock premise.

## The challenge

A reading of the row takes "lifetimes" as a global time in which a nucleus waits and then decays. A lifetime is a
survival distribution of one observer's records on that observer's calibrated clock, and it needs an exterior from
which nothing returns. A reading of the row takes "halo" as a radius in a background space; OPH reads it from range
readings by an independent ruler.

## Answer to OpenWave

The row asks for nuclear binding across species, excitation levels and halo lifetimes. In an OPH universe these are
energy differences of identified compounds on one reference, transition frequencies on one observer's calibrated clock,
and survival distributions ended by escape records at an absorbing receiver. Proved: binding energies and lines are
offset-free when inventories match. Measured: a cell clock on three levels, rated per unit of booked exposure. Not yet
shown on Reciprocal Seam: an identified nuclide, the energy and time calibration, and a ruler.
