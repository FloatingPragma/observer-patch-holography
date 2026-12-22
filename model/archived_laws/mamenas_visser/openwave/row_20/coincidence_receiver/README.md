# A two-ended receiver has a measurable comparison time

The two polarization records exactly recover a fresh source key when compared. The far reading alone agrees with the key on 49.65% to 50.20% of launches across the two simulation seeds and both key directions. The two-ended receiver can therefore be enrolled as a collective readout. Its result becomes available to an individual observer when the missing record arrives. [Frozen design](DESIGN.md) · [Joint and local counts](records.json)

## Measure the receiver and the time of its comparison

Keep the station pair from the 320-owner work experiment and the two held station pairs from the level-13 and level-202 surveys. At level 13 the replay reproduces the first-sweep signs and both readers' internal bits at each endpoint. Eight gateways used in the two routes have the same posted words at both ends. At level 202 the replay reproduces the internal banks and the two endpoint click words on the first sweep. Each of six used gateways has 48 matched eight-shot banks. The pilot center record also agrees with the first 48 sweeps of the 1,000-sweep center reader. The code uses the authenticated real lines as one direction at each endpoint. The second same-sector line, coherent pair, private-key phase plate and polarization readers are commissioned. On the intact charge board the archived work reader at port 27 gives 0.54049 chart units for source port 0. The prepared phase pair uses those addresses as well. [Held source and work measurement](../independent_rod/README.md) · [Range archive and gateway enrollment](../relay_cut/README.md)

The key selects a phase of ±90 degrees at the encoding station after commissioning. Before record delivery, the observers separately read the imaginary and real polarization projections. The parity of the two results matches the key on every one of the 65,536 launches in each of twelve nominal detector banks. Plates at ±30 degrees have a separately checked prediction of 3/4 and give 74.85% to 75.22%. Dephasing keeps both local populations and reduces parity agreement to 49.73% to 50.31%. Replacing the encoding station's record with an independent stale share likewise gives chance agreement. The supplied control that puts a tagged stock directly in the far pickup returns the key on every local read. A separate population reading and both directions of key choice are in the receipt.

The locally available key is read independently of the eventual comparison. Then send the actually measured share from one endpoint to the other along the fixed booking menu. The far station records the first offer when it can reconstruct the key, or an erasure. Across 1,572,864 such launches it obtains 1,568,009 correct keys, 4,855 erasures and zero wrong keys. Independently prepared keyed echoes and separate retained markers range the same endpoints in both directions. The offered schedule supplies one two-rail contact per clock increment. The material timer records the wait for each committed opposite-sector move, with a measured half-transfer effect per offer. [Acquisition](./__main__.py)

| Station pair | First compared key, open / diverted offers | Echo half return, open / diverted offers | Mean material half return, open / diverted offers |
| --- | ---: | ---: | ---: |
| 320-owner charge board, 0 and 27 | 5 / 19 | 5 / 19 | 10.00 / 38.01 |
| Level-13 survey endpoints | 9 / 23 | 9 / 23 | 18.00 / 46.00 |
| Level-202 cut endpoints | 6 / 14 | 6 / 14 | 12.00 / 27.99 |

The material times average the four independent direction and seed banks. Per-bin and conditional agreement tests use the shared simultaneous 99% counting allowance. These are calculated laws and seeded simulated counts for the prepared detector, with archived formation used for the endpoint references and bookings.

## The finite implication

For encoded bit $k$ and readout bits $a,b$, the calculated two-line conditional weight is $(1+c)/4$ when $a\mathbin{\mathrm{xor}}b=k$ and $(1-c)/4$ otherwise, with $c=\sin\theta$ for plate magnitude $\theta$. Summing over $a$ gives exactly $1/2$ on either value of $b$, for both keys. The two matching entries give $(1+c)/2$ when both records are available. Dephasing gives $c=0$ while leaving each port's population unchanged. Replaying the full six-line far marginal also gives the same operator for both keys, so a port-local work pointer on those stocks cannot recover the key from this preparation. The library no-signalling theorem extends the calculation to arbitrary Kraus-complete local encoding on the same split. [Finite decoder identities](CoincidenceReceipt.lean) · [General local-channel implication](../../../../../../Lean/ObserverPatchHolography/Locality/NoSignalling.lean)

The comparison identifies an operational collective receiver and its available reading time. Detouring the report changes that time while preserving the paired polarization law. Applying the original charged-source work calibration to a bulk trial requires a detached local detector whose fresh-key response survives without that report, plus an independent range to the same detector. The charged and phase preparations have separate source identifications.

From the repository root, replay with the same level-13 USB formation folder, certified pilot and 1,000-sweep center record as the relay comparison.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.coincidence_receiver \
  "$USB" "$PILOT/pilot.records.npz" "$PILOT/pilot.topology.npz" "$LONG/center.records.json"
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_20/coincidence_receiver/CoincidenceReceipt.lean)
```
