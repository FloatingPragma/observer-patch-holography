# Mass-blind recoil on held level-202 paths

Two simulated stations detect a signed phase challenge in the joint **comparison-sign and mark-address record**. Pooling the comparison signs removes the directional reading. Reading the mark’s calibrated local line along with its address also gives no resolved kick effect. This test identifies a phase-sensitive observer channel on native retained comparisons. The tested receiver supplies no shared physical momentum and free-energy increment for the recoil mass theorem. [Protocol](DESIGN.md) · [Complete detector records](records.json.gz) · [Recoil implication](../../../row_02/charged_recoil/ChargedRecoil.lean)

The frozen pilot has 100,234 reported level-202 owners and 289 singleton sources. The geometry and booking screen admits 13 gateway-to-internal paths. The excluded sources include 217 with no marked gateway, 30 without a clear reciprocal port inside the reported core, 28 without a gateway with an active turn, and one without a clear active internal receiver. The extraction checks all archived array digests, the two recorded copies of each enrolled gateway’s sign bank, the graph certificate, and 96 archived detector bits on each enrolled donor. Each source supplies three independently heralded orbital preparations. Two commissioned clear ground stocks accompany it. The operator test uses the archived turns and a prescribed AB, BC, AB, BC calendar. The first retained sign precedes the supplied relative phase pulse. Both stations calibrate the pulse with separate quadratures on an equal reference at A and B. Each receiver also calibrates its addressed phase lines per booked tick. Retained comparisons provide the only continuation after the pulse. [Source and access](../lepton_search/README.md) · [Acquisition, product-path check and count replay](measure.py)

| Compared record | Path and source-line pairs with a resolved contrast at both stations | Highest simultaneous lower bound per original start |
| --- | ---: | ---: |
| Active retained sign/address, opposite ±π/4 | 18 of 39 | 1.757 percentage points |
| Active retained sign/address, opposite held ±π/5 | 17 of 39 | 1.418 percentage points |
| Active retained sign/address, average of ±π/4 versus zero | 30 of 39 | 0.722 percentage points |
| Parked retained sign/address, average of ±π/4 versus zero | 30 of 39 | 0.724 percentage points |
| Parked or address-copied, opposite kicks at either magnitude | 0 of 39 in each arm | 0 |

A contrast requires both stations to resolve the same bin in the same direction. Each station draws $2^{23}$ simulated starts per setting and preparation, including every preparation refusal. Exact Born probabilities precede the seeded detector counts. The common 99% Hoeffding family covers 70,532 scalar coordinates and uses a budget of $2^{25}$. The largest calibrated phase radius is 0.003287 radians. Across both kick magnitudes and either contrast, the largest active pooled position and position-plus-line bounds are **0.291 percentage points** per original start. Copying the address reduces every retained sign/address bound below 0.259 points.

For a reported sector word $w$, denote its probability by $d(w)$, and let $Sw$ exchange the two booked addresses. The native signs put opposite coefficients on the cross term. The endpoint turns preserve each sector, so summing both signs sends $d(w)$ to $(d(w)+d(Sw))/2$. The control with parked rotations obeys the same rule. A phase plate diagonal in sector words preserves $d$ at the intervention. A fixed sequence therefore preserves equality of the complete pooled position distributions for every subsequent stop under the opposite kicks and zero. The calculation verifies this for all 13 replayed paths to 2.23 × 10⁻¹⁶. The argument also applies to joint occupation words of arbitrary mark count under the same fixed-calendar sum. Orbital and other reference-sensitive records retain their own hypotheses. [Finite sign identity and mass theorem](../../../row_02/charged_recoil/ChargedRecoil.lean) · [Ranged open-rail displacement control](../../../row_02/linear_recoil/README.md)

Phase sensitivity in a retained sign can come from the contact and analyzer. The parked contrast establishes this on the same material even at the largest tested kick. The opposite-kick signal when the turns are active suggests a readout for testing a different freely propagating preparation. That extension would need a joint charged-return and neutral-dressing witness against separately emitted controls, together with a common momentum and free-energy reference on the same release. More pooled address samples cannot supply these records. [Reciprocal chart impulse on another release](../../../row_02/gateway_reciprocal_impulse/README.md) · [Matched Gauss dressing test](../../../row_22/gauss_link/README.md)

## Replay and cost

The full timed run took 2.38 seconds from the command line on one local ARM64 CPU thread after the pilot download. The in-process time including archive validation, replay, counting and compressed output was 1.14 seconds. The input archives occupy about 176 MiB together. This stage needs no AWS worker. The separate compute decision for larger dressed trials depends on the cost of a verified joint reader, its support, and the number of independently selected preparations.

From the RER root, supply the local archived pilot paths. Omitting `--write` regenerates and checks the receipt in memory.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.recoil_search.measure \
  "$WORK/pilot.records.npz" "$WORK/pilot.topology.npz"
```
