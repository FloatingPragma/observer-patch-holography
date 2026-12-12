# Can an uncontacted pair screen a pulsed writer?

**The measured work changes sign as the pulses get faster. Independent
propagation predicts the entire change.** A third pair evolves freely
between launch and the simultaneous readings. Selecting its blank can
even reverse the sign of the apparent coupling. Keeping both of its
locations and its blank reveals how this happens.

[Design](DESIGN.md) · [Joint counts](records.json) · [Swap prices](work.json) · [Comparison](comparison.json) · [Derivation](PROOF.md)

## One receiver age, six incident rates

Use the complete Level 1 sphere, seed 2026120113, release
`20261203-electric-seams-v1`, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The archive identifies three strict births at 1–3, 10–11 and 25–66.
Use every assignment of writer A, target M and receiver B. Each
comparison ends after 64 records of each participating observer.
Use the same supplied [clocks and electric lift](../../../SPEC.md#declared-construction)
as the [unattended comparison](../released_onset/README.md).

Read A's location at birth. Both possible answers occur equally often.
Switch A by a dressed full exchange every half period. Make 1, 2, 4,
8, 16 or 32 complete periods. The two initial answers produce
complementary square waves. Also compare both constant addresses.
The incident rate is counted at A. M and B have no booked operation
during the wait. At the end use both [strict returns](../pair_response/README.md)
on one set of copies, including their private coins. On separate copies
read the charge and pay for a single terminal swap at B.

## Held comparisons

These are simulated probabilities and expected prices. For A=10,
M=1 and B=25, compare the two starting answers of A. The phase
prediction uses a single launched charge pulse and an isolated
first-record phase. The selected column keeps M's blank at setting +i.

| Periods | Predicted B phase | All M results | Selected B phase | Selected / predicted | Electric work | Conserved work |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | −.08302176 | −.08302176 | −.02466994 | .29715 | +.25710225 | +.23492854 |
| 16 | −.00304921 | −.00304921 | +.00281031 | −.92165 | −.04348232 | −.03515275 |

The blank probabilities in the two arms are .016629 and .021183 at
four periods and .018464 and .018937 at sixteen. Changing only the
M phase from +i to 1 gives ratios .99258 and .97901. Marking the
M address at launch eliminates the selection effect. Neither operation
changes the unconditional gain. Both rows use the original 64-record
window. No change in the wait distribution produces this reversal.

* The inclusive phase gain divided by its propagation prediction is
  within 1.3 × 10⁻⁹ of one across 42 directional comparisons. A 5%
  change in the two local phase gains changes a joint probability
  by up to .01401.
* Independent optical modes and the first charge phase predict all
  6,048 simultaneous probabilities plus the marked controls within
  1.2 × 10⁻¹⁰. Rotating just the quiet writer's two observed phase
  settings by their own propagated signals predicts all joint blanks
  within 3.5 × 10⁻¹². This tests correlations as well as single rates.
* On 336 terminal swaps both work differences agree with independent
  propagation to within 3.1 × 10⁻¹². This follow-up was added after
  seeing the phase result. It retains all four address words.

## What this tests

The [OpenWave reading](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127)
permits [other mechanisms](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690).
Here eliminating a released pair leaves the calibrated interaction
unchanged. The [finite implication](PROOF.md) covers any finite list
of sharp writer changes on this fixed chart with preserved receiver
addresses. It explains why keeping a selected target outcome can give
a varying answer even with one constant coupling. There is no onset
in the residual work or phase on this domain. The [active contact](../charge_radius/README.md)
can change its charge populations and lies outside this implication.
An independent reason to apply that responding sector to the physical
interaction remains open.

## Replay

Run from the repository root with NumPy, SciPy, Node and the adjacent
Collider checkout. Both acquisitions check the mounted manifest. Each
also accepts `--archive-only` to use the sealed local chart. The reader
and tests need only NumPy and the committed files. These are calculations
of expectations with counters at 10⁻¹², without a finite-shot or
experimental noise claim.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.released_kernel
d=model/candidate_laws/reciprocal_seam/openwave/row_23/released_kernel
python3 -B -m "$m.measure"
python3 -B -m "$m.work"
python3 -B -m "$m.read" | diff - "$d/comparison.json"
python3 -B -m unittest "$m.test_kernel"
openssl dgst -sha256 "$d/records.json" "$d/work.json" "$d/comparison.json"
```

| File | SHA-256 |
| --- | --- |
| records.json | `87f4ae29ad67798d9cbb63aefc171aeeafb5f4d36eb7ce6b191d5202126e5019` |
| work.json | `6694e1769d06625d3462fa9e6ae32bc1a61a830e990514933eadc95ce2f8f16c` |
| comparison.json | `0fbfb7de3abaa234037d54750812fe0c0b1c6a0da7dc330790a229c5a0880484` |
