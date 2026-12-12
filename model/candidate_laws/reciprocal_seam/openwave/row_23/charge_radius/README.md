# The charge width predicts the work threshold on the birth bond

The two holders read where the charged lower sits. On separate copies
two other holders measure how strongly one affects the other's price.
**The charge radius and the short-time current predict the half point
of the induced work** on the intact, active birth contact. This works
on the original return without balancing the two prices or measuring
a charged beat. Replacing the radius by the pooled charge spread
gives the wrong side of half on two new probes.

[Testing mixtures](MOMENTS.md) shows why the single transition matters. Two preparations with the same mean squared radius and speed put the same held probe on opposite sides of half. A separate bound for a mixed guide uses one resolved line.

[Plan](DESIGN.md) · [Spatial counts](positions.json) · [Probe work](work.json) · [Comparison](comparison.json) · [Derivation and error budget](PROOF.md) · [Lean](Radius.lean)

## Which measurements enter the prediction?

Use the [rank-49 service](../../row_30/collective-wiring.json) at
1557806150 and 1557806151, release `20261203-electric-seams-v1`,
Level 202 radius 7,904. The manifest SHA-256 is
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The release authenticates the chart and service. The observations
here are simulated expectations on copies of the [strict birth](../../../SPEC.md#material-repair-and-booked-measurements),
retaining both locations and both private coins. The contact and
[exact probe prices](../birth_line/records.json) are the same as in
the [earlier line measurement](../birth_line/README.md). We knew its
line frequencies before designing these probes. The held checks test
the resulting spatial prediction against new work readings.

* The holders count how often the lower is on the left after one
  fixed distribution of waits for all preparations. A coarse odd
  exchange comparison selects one of two possible widths. This
  recovers the rms width R about each line's own charge centre.
  Both lines have the same width. An independent check reads the
  charge twice and measures its displacement. It agrees in all 282
  comparisons, the original three-colour return and all 140 allowed
  additions of one lower and three colours, at both rates.
* A neutral exchange measures elapsed action by its bright fraction.
  Two opposite launches on the charged bond measure the current
  speed v over 1/128 action. Let d be the separation of the enrolled
  endpoints. The rates below use neutral actions and the widths
  use d. Neither the absolute value of d nor the electric price
  enters the prediction s½ = v/R.
* Writer 1557806904 performs integer visits during a 120-action
  window. Reader 1557806171 pays the terminal electric work. The
  neutral clock measures the incident inverse rise time s. The
  [finite calculation](PROOF.md) gives the fraction of excess work
  retained relative to a separately measured near-static reference.
  No work data set the radius or speed.

## Held readings

The [two timing conventions](../../row_02/charged_recoil_grating/README.md#what-the-electric-field-remembers-during-release)
use electric action a E²/18 per neutral action for flux in thirds.
The fine grid has spacing 1/32. Each interval below includes finite
pulse, counter and extrapolation errors under the stated model.
The last two columns give the measured fraction of the induced work.

| Return | a | R/d | Predicted s½ | s = 1.015 | s = 1.029 |
| --- | ---: | --- | --- | ---: | ---: |
| Original | 1 | .4856261–.4856263 | 1.0295873–1.0296025 | .50716056 | .50031179 |
| Original | 1/2 | .4962871–.4962873 | 1.0074707–1.0074856 | .49630324 | .48945543 |
| Equal price | 1 | .4999999–.5000000 | .9999898–1.0000045 | .49257698 | .48573105 |
| Equal price | 1/2 | .4999999–.5000000 | .9999898–1.0000045 | .49257700 | .48573110 |
| Lowest flux | 1 | .4169660–.4169662 | 1.1991204–1.1991385 | .58261801 | .57594125 |
| Lowest flux | 1/2 | .4746895–.4746896 | 1.0533081–1.0533237 | .51864430 | .51170006 |

On the original return at a=1 the speed interval is
[.4999946,.5000020] d per action. The finite prediction at s=1.029
is [.5002068,.5004143]. A pooled radius .486452097 d predicts less
than half. At lowest flux and a=1 the same comparison at s=1.15
gives [.5208290,.5210366] and a reading .52093640. The pooled
radius .443902562 d again predicts less than half. The pooled size
also includes the separation of the two line centres.

All 60 fractions at five rise rates, three returns, two electric
rates and two grids lie inside the finite bounds and on the
predicted side of half. The largest deviations from the continuous
weak prediction, including uncertainty in the inferred onset, are
.000149645 and .000042695 at spacings 1/16 and 1/32 respectively.
The direct price stays fixed at 1/9 per unit visit. A permanent
address mark leaves equal populations under every later drive and
removes the excess. Stopping the exchange also fixes the address
probabilities. A flat gain, a wrong static reference and swapping
the two rate labels fail the [tests](test_radius.py).

## Domain of the implication

The [published test](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127)
asks where the coupling varies. The [maintainer's reply](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690)
allows the observer comparison to establish the reading. Here the
same A-to-B coupling varies with the calibrated incident rise time
at fixed geometry. The independently measured charge spread sets
the onset in units of the local current ruler v/s. The variation
comes from polarization of the intact charged target. The applied
drive changes its position statistics, which change B's actual work.

This result assumes a continuously booked single active exchange,
a parked exterior and face step, and the strict launch. The radius
is a charge variance on two resolved endpoints. The experiment
varies temporal exposure at fixed separation. It supplies no free
propagation identification for v, scattering at varied distance,
or universal vacuum scale. [Other mobile stocks](../charged_sectors/README.md)
can have more than one bright line. In that case one position
variance can sum contributions from several frequencies, and one
width and speed need not fix their relative work weights. Which
contact and timing describe the physical interaction after release
remains open.

## Reproduce from the repository root

Use Python with NumPy and SymPy and the repository's Lean project.
The measurement replay verifies exact prior prices, reproduces the
spatial counts, and compares pulse work within 12 last-place units
for numerical variation. The reader only needs the standard library.
The `--write` mode of the measurement tool is for first creation and
refuses to replace receipts.

```sh
p=model/candidate_laws/reciprocal_seam/openwave/row_23/charge_radius
m=model.candidate_laws.reciprocal_seam.openwave.row_23.charge_radius
python3 -B -m "$m.measure"
python3 -B -m "$m.read" | diff - "$p/comparison.json"
python3 -B -m unittest "$m.test_radius"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$p/Radius.lean")
openssl dgst -sha256 "$p/positions.json" "$p/work.json" "$p/comparison.json"
```

| File | SHA-256 |
| --- | --- |
| positions.json | `3393339952c8b5213fa76758099849d1fe54419a0c8e54b0b56dc5bcc166af85` |
| work.json | `7587ae8e9c40a706d40f6808553ad70fc3d4d9ce4dab47e9c6260a8ffbc5e8f0` |
| comparison.json | `cccbd999ec8a39b6e1bf02aa32f51d16e42b78739f925fe78a51515d02d864d4` |
