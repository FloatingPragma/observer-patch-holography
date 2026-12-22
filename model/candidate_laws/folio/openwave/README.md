# Folio · First OpenWave comparisons

**A surplus moves freely and remains identifiable until it reaches a
deficit.** On first contact, three preparations leave zero, one and
two units at the same receiver. Before contact the three preparations
give the same path and clock words. The measurable memory of slowing
stays at the accounts the surplus visited.

[Release and clocks](RELEASE.md) · [Motion and selection](MOTION.md) ·
[Names and order](MEMORY.md) · [Conserved accounts](ACCOUNT.md) ·
[Mean prediction](BALANCES.md) · [Independent clocks](LOSS.md) ·
[Rule](../SPEC.md) · [Geometry tests](../SCORECARD.md) ·
[OpenWave tests](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#simplest-test-per-criterion)

## Local assessment

The single-surplus releases use 20 homes. The [balance](BALANCES.md)
and [wait](LOSS.md) comparisons also use three 80-home histories.
Each measurement specifies its own clock.
The marks below are local assessments of these readings only.
The other rows have yet to be examined on this comparison.

| Row | Standing | What the observer can establish and what remains |
|---|---|---|
| 01 · Charge | Open | Units are whole by the account rule. The experiment lacks an independent electric probe of the separated signs. |
| 02 · Rest mass | Open | A [conserved account](ACCOUNT.md) based on balance and prior payments gives a constant amount per transfer on this opening. The scale is arbitrary. A rest-energy anchor and a separate prediction at the same calibration remain open. |
| 03 · Matter clock | Open | First attempts distinguish a local visit count from a portable age. A recurring phase tied to rest energy remains unmeasured. |
| 04 · Stability | **Partial** | Both recipients reconstruct the same moving unit. It survives 12 transfers with probability .98779 on this opening. [A second detector](MEMORY.md) finds the names consistent with fresh draws. A moving activation of stationary memories still fits. |
| 08 · Annihilation | Open | Joint cancellation is resolved against merger and passage. Absorption by a stationary deficit explains all three. An independently identified conjugate and outgoing energy in radiation remain open. |
| 20 · Coulomb limit | Open | Changing the target sign gives no change in precontact motion on these paired launches. There is no independently calibrated electric separation or work. |
| 21 · Lorentz covariance | Open | Three clocks estimate the same mean number of transfers. Their relation to moving frames and an invariant speed remains open. |
| 26 · Newton limit | Open | [Sender balances predict a mean squared gradient](BALANCES.md), with no independently weighed source or calibrated inverse-square acceleration. Selecting by exit side can mimic a drift. |
| 27 · Local metric | Open | Matched transfers order the visits. The elapsed time of a probe between holders and its bent bearing have no independent calibration here. |
| 29 · Electromagnetic waves | Open | The single pair leaves no later funded signal. Record delivery still occurs. A transverse propagation test needs independent source and field readings. |
| 30 · Matter waves | Open | The tab signal has a real decay factor on the payment count. A massive phase relation on calibrated clocks and wavelengths remains open. |

This gives one local Partial among eleven comparisons. The amount in
each transfer is declared. No external award or submission follows.
Duet's [mobile-sign test](../../duet/openwave/row_04/MOBILE.md) has a
stronger persistence comparison, including a separately detectable
label. Its [later detector](../../duet/openwave/radar/DISPLACED.md)
also reads a choice after cancellation. In Folio, with final counts
and balances matched, changing the order of two excursions leaves
all later observations unchanged unless a detector reads the journal.
The next comparison needs a second detector of a collective excitation
whose motion changes later records, with the local visit counts as a
control.

## Reproduce

From the repository root, use the model environment.

```sh
python -m model.candidate_laws.folio.openwave.release
python -m model.candidate_laws.folio.openwave.control
python -m model.candidate_laws.folio.openwave.memory
python -m model.candidate_laws.folio.openwave.forecast
python -m model.candidate_laws.folio.openwave.balances
python -m model.candidate_laws.folio.openwave.mask_loss
python -m pytest -q model/candidate_laws/folio/openwave
```

The first command regenerates all opposite and like trials, checks both
deliveries, and compares all results to [the stored record](release.json).
The second adds the [empty-target comparisons](control.json) and
reconstructs the three full deliveries of the [example](contact.json.gz).
The first local detector counts a delayed first answer even in a
counterfactual record that the native replay validator would reject.
The tests include a deliberately delayed first visit and a change in
service priority.
