# Both gateway payloads return and reproduce the exit readings

After reversing the supplied coherent exit, two simulated stations returned its marked orbital and its phase-challenged clear orbital through seven retained native bookings. Both payloads arrived at adjacent ports in the original owner. A supplied reassembly reproduced the position and late exchange-sign records of the original far exit. The terminal reader independently resolved the clear phase challenge on the same events. The records establish reversible transport and reassembly on the accepted route. [Design](DESIGN.md) · [All detector counts](records.json.gz) · [Finite selected transfer and path theorem](../../stock_transport/Transport.lean)

The sources are the two previously selected [optical releases](../gateway_optical/README.md), with no new selection by meter outcome. Home and peer ports are numbered 0–11 and 12–23 respectively in the receipt. The input tags come from the archived sector words and the earlier observed one-mark passage. The route uses three crossings of the existing gateway and four internal bookings. Other required opposite-sector registers are present in the archive. Both comparison signs qualify on an actual exchange. The observers stop and record the first booking that stays.

| Sphere level and home cell | Far input ports, mark then clear | Home output ports, mark then clear | Route in booking order |
| --- | --- | --- | --- |
| 12 · 4194413 | 13, 17 | 3, 2 | 2–13, 2–3, 12–13, 2–13, 13–19, 13–17, 2–13 |
| 13 · 16777454 | 12, 13 | 2, 3 | 3–12, 2–3, 12–17, 3–12, 12–19, 12–13, 3–12 |

Separate clock references at the two ends resolve the same ordered rung gap. The reassembly aligns the marked frames using the axes from the registered turns and the ordered rung calibrations. It compensates the observed sign-conditioned turns of both payloads and applies the home seam's marked turn inside the supplied exit. The booking and compensation use the archived route and observed booking signs. The private clear phase and the original launch phase are separate from those controls.

| Compared records | Result |
| --- | --- |
| Successful return | The observed arrival fractions span 0.007806–0.007821 per far arrival and agree with \(1/128\). Among successful returns the 128 sign words agree with equal weight. |
| First-sign-weighted site contrast | The reassembled launch contrast agrees with the separate far reference. The simultaneous 99% lower bounds at both stations and for both clear challenges exceed 7.15 percentage points at level 12 and 0.413 percentage points at level 13. |
| Late exchange fringe | The return agrees with the separate far reference. The simultaneous lower bound exceeds 0.9460 at level 12 and 0.94979 at level 13. |
| Private clear phase | The signed comparison with the private upper or lower clear standard exceeds 0.99708 in either direction. Resetting the clear orbital bounds its signed signal below 0.00362 and leaves the marked fringe intact. |
| Reset the mark | The launch-dependent position contrast becomes consistent with zero. |
| Ordinary fresh delivery | Every accepted far start stops at the first return booking with its material in place. |

Each archive bank contains \(2^{33}\) original simulated starts. It retains the earlier gateway stops and losses, both launch choices, both private clear phases, the return stay or complete sign word, and the terminal record. A supplied detector reads the clear orbital in the same internal basis on both placement alternatives. It can therefore read the clear phase without determining which address holds the clear register. On a successful event the detector records either position or the late exchange sign together with that clear-phase result. The two destructive marked comparisons draw separate cohorts by randomized setting. The sparse entries give flattened history and terminal indices with nonzero counts, in the order declared by the receipt.

For opposite tags, resolving the exchanged word after the sharp comparison retains exactly \(sS/2\), with \(s=\pm 1\) the comparison sign and \(S\) the full two-port exchange. Adding the native turns gives the observed carried frames of both registers. The finite [selected transfer theorem](../../stock_transport/Transport.lean) applies even with idle references. Its path identity gives \(2^{-7}\) for the seven bookings and a scalar on either payload for every fixed successful tape after frame compensation. The inverse exit restores a fixed occupation word before any routing observation. The independent home and far clock-frame comparison lets the supplied forward exit recover the measured position and fringe at the new pair of addresses. Together these checks close the payload handoff premise on the admitted sources. The supplied encoder and decoder and the heralded routing ledger remain part of the construction. The native free-band and joint momentum–energy premise remains open.

Read-only replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.gateway_dual_return.measure
~~~
