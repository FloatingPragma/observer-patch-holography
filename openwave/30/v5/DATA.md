# OW-30 · Offline replay

From the repository root use Python 3.10 or later with its standard library.

```sh
python3 -I -B openwave/30/v5/headline.py
python3 -I -B openwave/30/v5/test_headline.py
```

[The replay](headline.py) reads four JSON inputs totalling 61,783 bytes.
It has no download or recording mode. [The receipt](RECEIPT.json) records
the environment, two wall times, exit code, stdout digest and results.
[The tests](test_headline.py) also check a first-path probability product,
a second frequency inversion, a changed contact and nine altered evidence
files in temporary copies. Each alteration must fail at the named check
even with Python assertions disabled.

## Inputs

| Offline copy | Source | Use |
|---|---|---|
| [manifest](data/manifest.json) | [Level 202](../../../model/candidate_laws/reciprocal_seam_v5/cloud/receipts/level202-r13952/manifest.json) | Seed 2026120202, shot zero |
| [central](data/central.json) | [Contacts](../../../model/candidate_laws/reciprocal_seam_v5/cloud/receipts/level202-r13952/catalogue/central.json) | Enrolment and local order |
| [receivers](data/receivers.json) | [Seven receivers](../../../model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/central.json) | Initial counts and comparison coordinates |
| [wave](data/wave.json) | [Finite guide](../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_30/wave.json) | Supplied settings, calculated binary probabilities and reference results |

These are byte copies. The program checks manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`,
the central catalogue against the manifest and the recorded join identifier.
It checks the seven initial counts for each selected home in the
[receiver chart](../../../model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/glue.py).
Verifying the full joined stream requires the larger archive.

## Which comparisons can fail?

**2b · Ruler.** The twelve names, eleven link priorities and two parked
chords come from the panel. On separate fresh charged copies, observer 0
sends from seat 0. At the first possible outward hit the program keeps only
that mirror amplitude and evolves it without renormalizing or restarting the
schedule. The 22 joint probabilities exceed 2.3 × 10⁻⁷. Mirror j returns at
aligned write 3j+1, one additional home contact per link from the first.
The last three seats coincide under the quoted projection and have distinct
return dates. Two links define the cell. The continuing alignment, isolated
route and fixed exterior fluxes are supplied.

**2a · Matter.** The follow-up starts with all singles. Each primary tape
therefore reports the same loads across the coherent branches. The code checks
the exterior charge balance for every placement, exponentiates each active
two-position block and keeps the electric phase on each idle position. It
reconstructs all 324 moving rates, 72 control rates and six sharp calibration
rates before testing the saved inversion. The branch-dependent link values
must remain coherent. Recording them can reveal the position.

At receiver 1597150790, sharp counts 4 and 7 fix the gap. A separate
equal-charge colour reading sets the coefficient ½. Count 2 gives the signed
pitch relative to the zero setting. Only counts 4, 5, 7 and 8 enter the
frequency inversion. Counts 1 and 2 then check the same rotation. On field
−1 at pitch +0.1, omitting the 1–2 exchange at count 2 leaves the first five
dates unchanged and shifts the last Y probability from 0.159565 to 0.129230.
Copying the initial cell or keeping only electric phases removes the pitch
fringe. The [method](../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_30/README.md)
specifies the calibrated rays, supplied inverse first layer and short rotation branch.

## Errors and limits

Replay uses 10⁻¹² absolute tolerance, 10⁻¹¹ for stored derived scan values and
10⁻¹¹ relative for joint hits. Separately, the program propagates hypothetical
10⁻⁹ absolute errors on each terminal probability through the sharp inversion,
angle and frame bounds. Both sampled comparisons survive these errors.
The rates are computed probabilities. No finite shot budget is asserted.

For the ideal repeated interior only, put H(t) = ω² and t = k².
Differentiating the finite transfer formula gives
2H″ = H′[L(H)H′ − L(t)] with
L(u²) = ∫₀¹ x² sinc(ux) dx / sinc(u).
Bounding sinc(u) between 1−u²/6 and 1 gives −.044 < H″ < −.040 over
0 ≤ t ≤ .01. The replay checks the resulting quadratic lower and upper
bounds against the 0.026% tolerance. The exact slope at zero differs from
½, and the measured discrepancy at |k| = .4 exceeds 0.48% in both backgrounds.
The finite comparison measures a relative frequency and local phase gradient.
It leaves absolute rest energy, proper length and long-time propagation open.
