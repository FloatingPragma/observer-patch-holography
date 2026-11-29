# Row 21 · A round trip timed by one home clock

**Both legs of a public gateway exchange decode correctly with probability 99.60976% while the home spin hand accumulates exactly zero radians on an antipodal seam.** The home observer sends a challenge, the receiver combines its reading with a private bit and sends back the result. The home observer can then recover the remote private bit. On the same bookings, an adjacent-label gateway makes the hand turn. **OW-21 now has a local Partial assessment from the moving-clock experiments.** This original gateway experiment rules out identifying the spin rotation alone with a strictly positive round-trip time for the registered public-booking protocol. [Complete gateway counts and example round trips](results.json) · [Design and controls](DESIGN.md)

| Registered board | Antipodal gateways / all gateways | Example gateway, absolute port addresses |
| --- | ---: | --- |
| 20 cells | 8 / 30 | 3 and 48 |
| 80 cells | 64 / 120 | 1 and 38 |
| 320 cells | 308 / 480 | 1 and 38 |

## A common moving clock and fixed-home reunion

Every one of ten observer pairs now agrees on its held Lorentz intervals when the same local clock takes the geometric mean of two incoming pulse counts. The fast travellers independently range their speed at 3/5 and see the five-seam home rod contract by 4/5. At fixed-home reunion every accepted owner pair recovered the same transported clock words, 1,523 of 1,536 starts. The two-leg own-history criterion PATCH-02 is demonstrated with a supplied whole-register exchange. The freely turning native phase and the pulse-triggered phase remain distinguishable on equal-proper-time histories. [Two emitter trains, moving observers, returning clocks and action test](pulse_clock/README.md)

## Which moving observers agree

Two oppositely moving observers timed the same private tags and measured a driven rod at 0.79757–0.80247 of its comoving length, at a relative speed of 0.59753–0.60243 of the measured relay front. Their native material clocks realize the reciprocal radar factors required by the finite interval theorem. The comparison between a resting observer and a fast traveller gives a squared-interval factor of 25/16 with the same material instrument. This resolves a genuine Lorentz overlap on the symmetric pair and identifies the open common-clock premise for the wider observer family. The field action and unrestricted signal bound remain open. [Moving clocks, two rods and finite proof](radar_frames/README.md)

## What crosses the seam

Both endpoints know the published contrast. The sender prepares eight fresh comparison pairs against a fixed reference, encoding zero with identical pure stocks and one with orthogonal pure stocks. All same-stock comparisons give plus. For zero all cross comparisons give plus as well. For one each cross sign is fair. A receiver decodes one exactly when the published contrast is positive. This reader only needs the published setting. The full sign counts are available for replay. [Registered three-stock operation](../../SPEC.md#a-booked-seam)

A tested zero is always decoded correctly. A one is misread with probability \(2^{-8}\). For balanced challenges the error per leg is \(e=2^{-9}\). The remote observer masks the received challenge with an independent fair private bit, so the reply is balanced conditional on the outward history. Both legs are correct with probability \((1-e)^2\). The home observer recovers the key when either both decodes succeed or both fail. Independent laboratory draws gave 99.6037% and 99.6063% correct on both legs, with a simultaneous 99% allowance of 0.425 percentage points. Randomizing the cross-SWAP sign gives exact key recovery of 50% and both legs correct on 25% of trials. [Public-word enumeration](test_gateway.py)

## What elapsed at home

With the formation experiment's shared port frames, antipodal labels satisfy \(D_q=-D_p\) in both triplets. The sum and commutator on the gateway vanish in either direction. Every booked turn on an enrolled triplet is the identity for every physical contrast. The program checks both terms on every antipodal gateway counted above. Separate home stocks measure each incremental turn with three positive-spin preparations and three matching spin analyzers. For a rotation \(R\), the sum of the signed means is \(\operatorname{tr}R=1+2\cos\gamma\). Summing the two incremental angles also handles rotations that would cancel at reunion. The complete home histories in the record additionally carry an actual terminal spin reading after both services. [Finite cancellation](../BookingRecords.lean) · [Formation alignment](../../../../experiments/mamenas_visser_formation/tables.py)

In both labs every antipodal spin returned plus. With \(2^{20}\) preparations per axis, the simultaneous 99% upper bound on the sum of both turns is 0.01766 radians, rounded up, covering both materials and every reachable setting on the sampled links. The exact zero follows from the cancellation for the measured labels. At the largest setting on the 20-cell adjacent-label control, the first material gives 0.870–0.891 radians on the outward leg. Adding a covariant term generated by \(D_p-D_q\) at the same antipodal gateway gives 0.834–0.856 radians. The message channel and its error rate stay fixed under the latter clock change. [Clock banks and bounds](results.json)

The sender and receiver exchange information through the shared comparison stocks and public announcement. A physical round-trip duration would also include the work and transmission time of preparing, comparing and announcing those stocks. Those operations have no independent timing or rod-length calibration here. If a positive separation is assigned and the spin angle is used as the entire elapsed time, no finite speed bound can cover the decoded round trip. A Lorentz-invariant dynamics, boosted length measurements and a common limiting signal speed require a spacetime clock and ranging experiment with those operations included. [Physical row](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L125)

From the repository root, reproduce the stored records with

~~~sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_21 --check
~~~
