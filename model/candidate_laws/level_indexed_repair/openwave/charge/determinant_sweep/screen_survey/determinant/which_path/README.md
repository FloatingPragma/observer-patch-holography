# Can the pilot learn which path the grant took after it returns?

**Yes. On the 21 complete Level 1 tours with a successful odd exit, a neighbour identifies which path the single grant took and sends a positive answer back.** With the tour, the pilot receives the answer after three of its own paid issues. With the bypass, it receives the answer after six. Both use the same funding and pay the same nine jobs. Suppressing the launch tag preserves the distinction on every enrolled tour and each bypass. [Original connector experiment](../README.md) · [Observer records](books.json.gz)

## The question the pilot asks

Launch one unit from register 0 or 1. It follows the two odd connectors with an even tour between them, or the connectors alone. Use the original separately prepared doors and residents for each arm. Let free repair finish, including every payment after the grant's first return. Each of 21 tours is compared with the same bypass standard for its launch lane. There are **42 distinct tour programs and two bypass standards** for each setting.

For a launch at 0 the witness is register 6 and the pilot is register 3. For a launch at 1 they are 7 and 2. Once the flight clears, ask both stations to issue an unfunded job. Each refuses without writing a ticket. The pilot then receives seven external units, the witness four. Only those two stations may pay during the readout. Each full turn pays all three of its real neighbours in cyclic order.

1. The pilot pays one turn. This gives the witness a positive receipt even on the short bypass. In every full tour, the witness's **first incoming ticket** names the launcher's partner (1 or 0). In both bypasses it names the pilot (3 or 2).
2. The witness uses its own first payer to choose when to answer. A first payment from the partner authorizes a full turn after the pilot's first request. A first payment from the pilot authorizes it after its second request. Each request is an actual incoming ticket at the witness. The comparison does not need a common clock.
3. The pilot pays its second turn and reads the one returned ticket from the witness in its own funded window. On the full tour that ticket comes after **three** of its own issues. On the bypass it comes after **six**. The pilot also reads the paying neighbour and delivered tag on this ticket.

For contour 2 from launcher 0 the original grant takes 26 payments to return, or 14 on the bypass. On the tour, witness 6 first receives from 1 and reports to 3 after the first request. On the bypass it first receives from 3 and reports to 3 after the second request. Those 26 and 14 payments belong to the original flight. The later 3 and 6 are readings on the pilot's own issue clock.

| Setting | Positive answer after 3 pilot issues, tours | After 6, tours | After 6, bypasses |
| --- | ---: | ---: | ---: |
| Marked launch | 42 | 0 | 2 |
| Remove the launch mark | 42 | 0 | 2 |
| Stop at the original first receiver | 0 | 42 | 2 |
| Always answer the second request | 0 | 42 | 2 |

The marked reply also carries the original tag (1 or 2) on the tour and zero on the bypass. Removing the tag makes all reply payloads zero while preserving timing. Removing the initial resident at the first receiver stops the original grant after just one paid contact, leaving both arms able to answer late. The forced-late control retains every original ticket and the tag; it removes the timing distinction alone. The initial guide residents, the single science surplus and the eleven later grants are accounted for per program. Each late budget buys six pilot jobs and three witness jobs.

## What this settles for OW-01

These observers can identify the paths using retained records, even after the original grant has stopped and both programs have positively answered. The answer timing is an explicitly chosen communication code. It reports an independently readable first payer. This measures path information on **separate** preparations. Both phase-preserving and dephasing extensions of those preparations can reproduce these classical tickets. A claim about visibility or the parity of electric flux requires a common coherent preparation, a matched bypass and an independently calibrated interference detector. [Determinant comparison](../../phase_scan/)

Run `python3 -IBS read.py` to compare all 176 archived flights with the earlier bilateral tapes and reconstruct the positive reports, funding and controls. Run `python3 -IBS cards.py` to check the [three-frame replay](replay.json). With the candidate's NumPy environment, `python3 -IB acquire.py` repeats the original native service through clearance and the subsequent funded turns.

[Play the observer records in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=late-tour-report)
