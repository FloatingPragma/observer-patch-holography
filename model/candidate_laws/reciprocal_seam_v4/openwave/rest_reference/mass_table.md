# A catalogue of 108 comparisons on nine guides

[Download CSV](mass_table.csv) · [Join](mass_table.py) · [Tests](test_mass_table.py)

**2a · Each row compares a predicted angular splitting with a reserved
time beat and a separate current test.** The 108 rows cover 12 active
settings repeated on nine guides in six source groups. They do not count
108 independent masses. `mass_eV` and `mass_kg` are empty throughout.
Preserve those blanks as unknown values, including on the crossing rows.
An arbitrary common price per lower cancels in these comparisons.
No physical clock conversion or rest-energy zero has been established.

| `reading_class` | Rows | Full beat, radians per sweep for f = −2, −1 | For f = −3, 0 | Selected currents |
|---|---:|---:|---:|---|
| split_two | 36 | .05001720 | .15004259 | both zero to numerical tolerance |
| crossing_four | 36 | unresolved | unresolved | opposite, absolute value .3518–.3534 |
| split_six | 36 | .01664773 | .04935398 | both zero to numerical tolerance |

**How to read zero.** At the selected pitch the [simplicity certificate](test_gap_simplicity.py)
separates all eigenphases for the 72 two- and six-seat settings. Together
with [pitch reversal](gap_current.md#why-the-distinction-holds) this gives
exactly zero group velocity for each selected line on the specified
repeating continuation. The CSV retains the finite current readings.

On the 36 four-seat rows, the largest held beat is below 3·10⁻¹⁶
radians per sweep, well inside the 5.66·10⁻⁷ port allowance. Treat it
as unresolved. The [crossing proof](gap_current.md#why-the-distinction-holds)
gives an exact double phase on that continuation. Its two branches
carry opposite currents. A zero mean can therefore arise from equal
mixing even while both branches move.

## Which records to join

Use `group,entry,f,pattern` together. The source is Level 202 r13952,
release `20261203-electric-seams-v1`, campaign `20261213-v4-r13952-01`,
seed 2026120202, shot 0. Each row carries the manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`
and Collider return packet SHA-256
`aa7c06474db62d280877a5aaf43ad75ffc2694228290f2b88f2907a71526094c`.
[Guide keys and temporal ports](spatial_inputs.json) give the original
`lower_at` label, final eight holders in seat order, and seven initial
link fields toward increasing seat number. The columns `field_0` through
`field_6` place the lower at seat 0. For a launch at seat i add three
thirds to the first i links, keeping the exterior fixed. In particular,
for the return test add three to `field_0` through `field_3`.
Use the corresponding fields in each component of a coherent launch.
The archive supplies wiring.
These are simulated follow-ups after the supplied handoff, with one lower
among vacancies and the parked exterior balanced. Each holder counts
two continuing local writes per sweep including waits.

[Which laboratory mass spacings could these readings reproduce?](lepton_spacing.md) · [Which paths do the seven observers share?](clock_coverage.md)

## Reading the columns

* [Contact cost against a wait](wait_meter.md) and [receipt](wait_meter.json).
  `activation_12_rad_per_write` compares the bottom of the active
  1–2 pair with waiting at 0. `activation_01_rad_per_write` uses
  the reversed triple with 2 waiting. Read `activation_error` as
  an absolute numerical allowance on either reading under the specified
  calibration. The sign gives the direction of the energy difference.
  The price paid in both conditions cancels. All 108 rows retain
  the three raw input probabilities and the held triple return.
* [Return to the launch site](sharp_return.md) and [receipt](sharp_return.json).
  `return_1` through `return_6` give the terminal probabilities on
  separate copies at `return_holder`, seat 4. Write 5 selects the
  predicted full splitting within a supplied menu of six classes.
  Write 6 checks it. Only the 36 uniform settings pass the separate
  two-rate inversion. There `return_half_gap` and `return_inverse_curvature`
  use writes 2 and 4 with the short branch checked independently.
  [Three directional kicks](directional_kick.md) probe entry 1235.
* [Blind forecast](blind_gap.md) and [receipt](blind_gap.json).
  `period_seats` is the shortest compatible size n among 2, 4 and 6
  at the selected pitch. Only one complete six-seat cell was tested.
  `forecast_rad_per_sweep` is the minimum circular spacing, counting
  multiplicity. `held_rad_per_sweep` is |atan2(c−d,a−b)| from the four
  `port_*` rates. Test the difference against the sum of
  `forecast_tolerance` and `port_tolerance`. The held half split and
  allowance divide the latter measurement and tolerance by two.
  These allowances assume calibrated coherent preparations and analysers.
* [Current test](gap_current.md) and [receipt](gap_current.json).
  Each mode has a prepared cut weight w. On fresh copies normalize
  its two entries at `cut_left,cut_right` (seats n,n+1). Record the
  probabilities strictly beyond n before and after a sweep. The signed
  current is w times their difference, with error at most 2wε for
  absolute rate errors ε and exact preparation. Its group velocity
  interpretation in periods per sweep requires the repeating continuation.
  `mode_basis=sweep` selects the two separate lines. At the four-seat
  crossing `mode_basis=current` selects the negative and positive current
  eigenvectors within the double space. The positive `control`
  uses the entire pair space, so it can
  mix different phases away from a crossing. Values around 10⁻¹⁵ in
  beats or currents reflect floating-point precision.
* [Spatial comparison](spatial_gap.md) and [receipt](spatial_gap.json).
  The two-seat spatial reader passed its held checks only on the uniform panels.
  The `spatial_*` lower and upper endpoints give κ per two-seat cell,
  attenuation length 1/κ in cells, half-gap δ in radians per sweep,
  dimensionless mass term 2 sin(δ/2), and inverse phase curvature in
  sweeps per squared cell. Empty intervals mean this reader failed.

Rebuild with Python 3.10 or later from this directory using
`python -B mass_table.py`. The join reads only the six local receipts,
sorts by the composite key and writes UTF-8 CSV with LF line endings.
