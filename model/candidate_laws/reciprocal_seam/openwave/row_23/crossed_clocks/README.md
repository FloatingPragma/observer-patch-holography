# Can two charged probes measure every delay of their interaction?

**Yes, on this 32-record comparison.** Two pairs switch addresses on
independent schedules. At four periods the first pair changes the
other's phase by +0.677922 radians. The reverse comparison gives
−0.677922. At eight periods they read only ±0.003775. Their charge
and return records alone determine a response for every delay. All
192 coefficients agree with an independently propagated electric
pulse and a single phase calibration. A third pair can spoil the
prediction if given one additional contact.

[Design](DESIGN.md) · [Terminal records](records.json) · [Follow-up](CONTROL.md) · [Intervention records](contact.json) · [Comparison](comparison.json) · [Derivation](PROOF.md) · [Finite bounds in Lean](Interaction.lean)

## What the two observers compare

Use the [same apparatus](../released_kernel/README.md) with three strict
births at 1–3, 10–11 and 25–66 on the complete Level 1 sphere. These
are fresh calculated probabilities on release `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The archive identifies the contacts. The [specified construction](../../../SPEC.md#declared-construction)
supplies the chart, step, action, vacuum and c1 reader. Each participant
commits 32 records under a continuing programme. The schedule aligns
their counts. Both switches use booked full exchanges. The third pair
has no appointment in the main experiment. Its two possible locations
and the private coins are retained.

A and B each begin with both possible locations coherent. A sign change
orders a swap. Each pair restores its original labelling before readout.
On fresh copies it reads either the terminal location or the result
of an inverse at one of two phase settings. Each joint probability
counts blanks and both surviving words. Compare B's complex fringe
for each recorded location of A, and repeat with the roles reversed.
This yields both directions without a prior measurement of either charge.

Use 32 orthogonal sign patterns at A while B alternates every record.
Invert each direction independently. This determines all 32 lags of
a stationary linear phase response from each pair to the other. In a
second bank **both patterns change**. B follows A a quarter period late.
No phase from this bank sets a coefficient.

| Periods in 32 records | 1 → 10 phase in radians | 10 → 1 |
| ---: | ---: | ---: |
| 1 | −0.025228 | +0.025228 |
| 2 | +0.203637 | −0.203637 |
| 4 | +0.677922 | −0.677922 |
| 8 | +0.003775 | −0.003775 |

Across three unordered pairs the recovered coefficients predict all
24 held angles within 6.7 × 10⁻¹¹ radians. Independently, the observed
one-charge electric pulse, differenced once and multiplied by the
first-record phase conversion, predicts every coefficient within
1.6 × 10⁻¹². Moving that prediction one step or increasing it 5%
produces maximum errors 0.00575 and 0.000471. These two changes test
the reader against false responses. A phase difference between clock
programmes does not by itself measure a varying strength.

## A positive control on the same contacts

In a [follow-up](CONTROL.md) the third pair performs **one** c1 inverse
after record 16. Both probes remain on the same programmes. Their
owners receive no third-pair outcome. Reconstructing the 32 lags
afresh now misses a held phase by 0.00091636 radians. The two fringes
also differ in magnitude by up to 0.00001445. Mark the third location
privately before that contact and the held error falls below
1.0 × 10⁻¹⁰. The measurement distinguishes the intervention. Its time
and occurrence were supplied. One contact at a fixed time can break
stationarity, so a new constant set of 32 lags need not describe it.

A second check uses both probes alternating every record at 1 and 10.
Three signed coincidences give **1 + ZY − XX + YZ = −0.03020506**.
Every separated mixture of calibrated two-level responses gives a
nonnegative answer. Copying the first address before the programme
gives +0.981407. The short witness was chosen after seeing the
partial-transpose test. It establishes entanglement on the c1
interpretation. The strength question is separate.

## Scope and replay

[OW-23](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127)
allows [another mechanism](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690).
Here no additional electric phase response is resolved in the 32-lag
window. A changing strength with a physical onset on the same
calibrated interaction remains open. The uncontacted result applies
to a fixed chart with charge-preserving free histories between
prescribed full exchanges. It leaves open another effective
interaction, a responding sector selected by the process, and the
relation of the [active bond](../charge_radius/README.md) to that sector.

From the repository root with NumPy, SciPy, Node and the Collider
checkout adjacent, run the following. The first two commands check
the mounted manifest and all detector probabilities. Use
`--archive-only` for the sealed chart without the mount. The remaining
calculations use committed records.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.crossed_clocks
p=model/candidate_laws/reciprocal_seam/openwave/row_23/crossed_clocks
python3 -B -m "$m.acquire"
python3 -B -m "$m.contact"
python3 -B -m "$m.read" | diff - "$p/comparison.json"
python3 -B -m unittest "$m.test_crossed"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$p/Interaction.lean")
openssl dgst -sha256 "$p"/*.json
```

| File | SHA-256 |
| --- | --- |
| records.json | `19cee04b54302cebae649be35b826b37774bdf0aa6e01a4098ad8d0490939cf8` |
| contact.json | `3a70805280833aecdbd09892ac023bf5d5f6a7d7d0c45edd3c01dc538bdd41b5` |
| comparison.json | `08423276cd750f7d5a5275acbb82c835f418367fc1529091b73c298feaccfb9b` |
