# Other observers register the two-seam entropy change

On the complete 80-observer Reciprocal Seam sphere, observer 13's joint-word entropy decreases by **0.130812 nats** when the two prepared seam orientations agree three-quarters of the time. Two other observers, six enrolled hops apart, independently record the same entropy change in their local material formations. Their joint formation frequency changes while the distributions of total material load, service count and clock exposure stay fixed. [Native records](boundary-survey-records.npz) · [Measurement receipt](boundary-survey.json)

## A material detector at each end

The four preparations on seams 0–16 and 1–25 are ordered 00, 01, 10, 11. Observer 13 reads both orientations from corroborating arrivals. Moving from weights (4, 4, 4, 4) to (6, 2, 2, 6) per 16 preparations preserves both one-seam frequencies. The counts refer to the same four native replays with controlled preparation weights. [Original four-preparation register](https://floatingpragma.ai/experiments/data/rs3-fixed-route-entropy.json)

Observers 12 and 66 each use one binary measurement. Did a two-ended strict service actually form a pair at this observer? The donor and recipient agree on the directed service, and each records its resulting stock and its partner. Observer 12 has the same initial load in each preparation, as does observer 66. Their endpoints and partners are disjoint. Every observation here is read from the native material seals and reciprocal seam receipts.

| Source word | Strict formation at 12, with 16 | Strict formation at 66, with 25 | Both record formation |
| --- | ---: | ---: | ---: |
| 00 | 0 | 1 | 0 |
| 01 | 0 | 0 | 0 |
| 10 | 1 | 1 | 1 |
| 11 | 1 | 0 | 0 |

Each observer records formation on 8 of 16 weighted preparations under either portfolio. Their coincidence drops from **4/16 to 2/16**. The pair of measured formation bits is a bijective relabeling of the two source orientations, so its measured distribution has the same joint Shannon entropy in each portfolio. Observers 3 and 66 supply the same comparison at a separation of three enrolled hops. An exhaustive search over pairs among the 75 observers outside the four sources and observer 13 found these two pairs whose **disjoint strict-service coincidence** changes. They share endpoint 66 and reuse one preparation, so they are related witnesses. [Word-by-word reciprocal partners and rates](boundary-survey.json)

Among those 75 observers, observer 3 alone can distinguish the two portfolios using its **own complete material record**. Reading its seams to observers 1 and 0 produces four distinct pairs of receipt words. Their total variation distance between portfolios is 0.25. Seven observers' complete records depend on at least one individual source bit. Exhausting the single-observer material outcomes accounts for every statistic of those measured bytes on the four registered preparations. The joint discriminator at 3 is absent from the individual distributions of settled stock, booking, staged clock and terminal detector copy. [Complete exterior record census](boundary-survey.json)

## Energy and geometry

| Independently read quantity | Fair portfolio | Three-quarters agreement |
| --- | ---: | ---: |
| Total settled sharp inventory | 79 | 79 |
| Mean number of two-ended strict services | 3.5 | 3.5 |
| Mean number of booked terminals | 14.5 | 14.5 |
| Mean aggregate booked outbound exposure | 1,392.5 | 1,392.5 |
| Mean aggregate booked return exposure | 2,574.5 | 2,574.5 |

The full distribution of each listed quantity agrees, including its variance. A comparison **between** two kinds of work performed by the protocol does change. The covariance between the number of strict services and the number of bookings falls from 0 to −1/8. The covariance of the strict count with total outbound exposure falls from 0 to −12.125, and with total return exposure from 0 to −22.625. These are joint statistics of operations and exposures in the units recorded by the protocol. A physical work measurement would need its own energy calibration. Across each of observer 13's eleven nontrivial arrival-defined boundaries, the seven individual distributions of mutual links, strict crossing services, net outgoing inventory, corroborated booked signals crossing the boundary, enclosed load, enclosed strict endpoints and enclosed bookings also agree. The fourteen always-booked hands retain identical settings, exposures and measured hand words. Of the 22 previously reconstructed optical tetrahedra, twelve have no vertex with a native hand booked in all four arms, eight have one, and two have two. Observer 13 has none. Their optical geometry does not supply a measured change in proper area at fixed proper volume. [Shell observations and matched hands](boundary-survey.json) · [Regional range and proper-area test](regional-ranges.json)

This experiment supplies a measured change in material correlation at fixed sharp inventory. An energy or mass identification needs an independently calibrated physical response to that correlation. There is a precise discriminating condition. If a calibrated work meter has mean readings \(W_{00},W_{01},W_{10},W_{11}\) in the four word classes, its predicted change between these two portfolios is

\[
\Delta\langle W\rangle=
\frac{W_{00}+W_{11}-W_{01}-W_{10}}{8}.
\]

Every sum of separate one-seam energy readings gives zero. A nonzero independently calibrated energy difference must therefore resolve a joint contribution on these preparations. Multiplying the observed coincidence by a fitted work or mass coefficient would install that contribution. The finite result supplies the measured material source for such a test, while the stress identification and proper geometric response required by the Einstein theorem remain open. [Registered energy readouts](../measured_energy.md) · [Einstein premises and inference](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

## Reproduce the comparison

From the root of reverse-engineering-reality, read the deposited four-arm transcript or rebuild it with the original native kernel. The native command can accept a previously generated checksum-verified table through `--tables`. It builds the table by default. [Reader and native regeneration](boundary_survey.py)

```sh
python3 -m model.candidate_laws.reciprocal_seam.openwave.row_26.boundary_survey --audit
python3 -m model.candidate_laws.reciprocal_seam.openwave.row_26.boundary_survey --verify
```
