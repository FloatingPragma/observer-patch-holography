# OW-30 · Can one receiver time the wave it detects?

**HOLD · Reciprocal Seam v5 · Local Partial · Expected ⚠️.** This retrospective
comparison requests no credit, filing or change of pin.
[Independent scientific review][review] · [Proposed cell](CELL.md) ·
[Offline replay](DATA.md) · [Checklist](CHECKLIST.md) · [Illustrated comparison][atlas]

The [dynamic test][criterion] asks for “emergent ω² = k² + m² for matter
waves”. The [M10 entry][cell] records 🚧 for an earlier source with the
relation built in. Here the [v5 rule][law] specifies local exchanges and
electric phases. **One receiver measures how often it holds the negative
charge.** An early reading gives the signed phase change along the
guide. Later readings give the frequency.
A gap measurement and an independent speed calibration predict the
squared frequency within **0.026%** at six small nonzero pitches on
each of two electric backgrounds.
At the four wider settings the prediction overshoots by **more than 0.48%**.

## How the observers locate the experiment

The [seven receivers][world] match first reports by origin in their
[Level 202 records](data/manifest.json). Observer 0 is home 1597151118. Its first home entry
starts its own record. The origin 1597150790, our detector, appears at
counts (2, 3, 3, 1, 3728, 3727, 3729) in receiver order C, A₀, A₁, A₂,
B, B⁻, B⁺. The [extract](data/receivers.json) and
[contacts](data/central.json) identify all twelve homes on the path.
The archive supplies this registration. Everything below is a **simulated
follow-up** on fresh copies.

There is a reason to keep the names. The last three homes coincide in
one projection of those records. On separate copies observer 0 sends
a negative charge. Each chosen home asks for it at first arrival and
observer 0 asks whether it has come back. The earliest joint yes for
those three homes occurs at writes **28, 31 and 34**, respectively, on
the aligned sender record. For the detector at 1597150790 it occurs
at write 19. All 22 comparisons on the two backgrounds
give one additional sender visit per link. We use two links per cell
along this isolated route. The opening counts give no duration for
these trips.

## A prediction that can miss

On a fresh guide put one negative single among eleven neutral singles.
After preparation the contacts continue without further pulses. At each
chosen stop on a separate copy, 1597150790 records whether it holds the
negative charge. All departures count. The [method](METHOD_NOTE.md)
explains how three prepared directions turn these binary probabilities
into phase and frequency.

* With a sharp launch at the detector, writes 4 and 7 give the gap
  $\delta$. A separate equal-charge colour comparison sets $c^2=1/2$.
* With a moving launch, write 2 gives the local pitch $k$ relative to
  the zero-pitch preparation. Writes 4, 5, 7 and 8 alone give $\omega$,
  half the relative rotation per three writes on the short branch.
* Test $\omega^2/(\delta^2+c^2k^2)-1$. Here $ck$ expresses the cell
  phase gradient in frequency units and $\delta$ plays the gap role
  of $m$. No moving frequency sets either calibration.

| Electric setting | Gap, radians per period | Largest absolute error at ±0.025, ±0.05, ±0.1 | Signed error at ±0.4 |
|---|---:|---:|---:|
| −1 | 0.034829 | 0.02267% | −0.64685% |
| 0 | 0.104463 | 0.02513% | −0.48234% |

The contact prediction explains both ranges. Copying the launch cell
or allowing only electric phases removes the pitch signal. At setting
−1 and pitch +0.1, skipping a single distant exchange leaves the first
five sampled dates unchanged but shifts the last Y probability from
0.159565 to 0.129230. The late reading tests propagation beyond the
early preparation.

## What remains open

These [probabilities](data/wave.json) reproduce the [pinned calculation][wave]
and support a finite approximation.
The background changes the gap. The exact small-pitch slope also
differs from the independent speed squared. The [premises](PREMISES.md)
include a coherent source, held exterior, matched continuing records,
branch choice and calibrated readers. A fraction of a wavelength and
two interior returns leave absolute rest energy, proper length and
long-time propagation unresolved. Freeze these choices independently
and predict a later stop before the ends can affect it.

From the repository root run the offline comparison with Python 3.10
or later. The [recorded run](RECEIPT.json) took 0.137 s and exited 0.

~~~sh
python3 -I -B openwave/30/v5/headline.py
python3 -I -B openwave/30/v5/test_headline.py
~~~

In the [Atlas view][atlas], reverse the pitch, advance to 0.4 and
switch the background. The page calculates from stored probabilities.
[Evidence revision](PIN.md) · [Review and gates](REVIEW.md)

[criterion]: https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/MODELS.md#L136
[cell]: https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/MODELS.md#oph-m10
[law]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/SPEC.md#release-and-detection
[world]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/README.md#the-records
[wave]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_30/wave.json
[review]: https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_30/REVIEW.md
[atlas]: https://floatingpragma.ai/experiments/reciprocal-seam-v5-openwave-30.html
