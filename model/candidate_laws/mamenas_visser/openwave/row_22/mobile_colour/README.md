# Separation of two freely moving colour tags

Two stations prepare the trace or traceless qutrit pair used in the colour-clock experiment. Both qutrits occupy sector one. The ten other ports start with identical pure sector-zero blanks. The stations measure both sector addresses, offer a uniformly selected native seam, keep the actual cross-SWAP outputs and apply the two six-level services at the posted contrast. They read the two occupied addresses again. A second read compares the cross sign for the two colour preparations. The calendar is independent of those signs. This test includes stays, both signs and every public address. [Colour preparations and reference frames](../README.md) · [Measured retained-stock mechanism](../../stock_transport/README.md) · [Candidate law](../../../SPEC.md)

Use all 66 initial unordered pairs and all 30 cell seams. Compare the probability of a move with the probability of undoing it from the reversed preparation. Compare shell populations per available pair of addresses. A linear equilibrium potential predicts a nonzero log ratio per unit separation at fixed thermal calibration. The changed-law control uses the same endpoints and signs and halves the outward acceptance per added graph hop. The controller reads the published occupied addresses and the cell incidence. This makes a positive slope detectable with the same meters. The native test has no supplied length in fm or energy in GeV. [Official confinement criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#simplest-test-per-criterion) · [Gauss-link test](../gauss_link/README.md)

**OW-22 is locally Open.** Separating a trace-colour pair from one to two hops costs one comparison-meter unit above its contact value. Separating it from two to three costs exactly zero. For the traceless pair the corresponding increments are one half and zero. Released pairs also give unit forward/reverse odds for every individual allowed move, including moves away from either colour preparation. The candidate therefore gives a colour-sensitive contact reading. A positive string tension over the resolved separations fails both proposed readings. An energy-bearing colour flux and its physical calibration would give the broader criterion an independent test. [Exact fractions and sampled signs](results.json) · [Six-level channel and all reverse moves](test_mobile_colour.py)

## Minimum work recorded by a comparison meter

Let a calibrated counter debit one unit \(\epsilon\) for a negative cross sign and zero for a positive sign. Challenge each seam on a separate copy of the pinned preparation. The sum of those mean debits is the expected meter work per complete census. An isolated mark on this degree-five cell costs \(5\epsilon/2\). For each kind of pair the observers can subtract two isolated calibrations.

| Pinned colours | One hop | Two hops | Three hops |
| --- | ---: | ---: | ---: |
| Trace, excess work in units of \(\epsilon\) | −1 | 0 | 0 |
| Traceless, same units | −1/2 | 0 | 0 |

These are minima over the background in the blank sector. On a mark/blank edge, interchange carries the sharp sector word to an orthogonal word. Consequently the negative effect \((I-S)/2\) costs exactly half a unit for every internal preparation, including a correlated background. A blank/blank edge costs at least zero, attained simultaneously on all such edges by identical pure blanks. Adjacent marks share eight boundary edges and one direct colour contact. Separated marks have ten boundary edges. At direct contact the trace pair is symmetric, with zero negative probability. The cyclic traceless pair is orthogonal to its swap, giving negative probability one half. These effects prove the table, including the relaxation of all blank stocks allowed by the pinned word. This is a calibrated cost of observing colour comparisons. Equating it with the mechanical work of separating physical quarks requires a further physical premise. [Colour standards](../colour_clock.py) · [Minimum-cost and outcome census](./__main__.py) · [Finite endpoint-work theorem and its energy premise](../../../../../../Lean/Screen/EndpointGroundWork.lean)

## Free release without contact selection

For a diagonal effect \(D\) of the sector addresses, the native service at any posted contrast fixes \(D\) in the Heisenberg picture because it preserves both sectors. Summing the two retained comparison signs therefore gives

\[
 \sum_{\sigma=\pm1}P_\sigma D P_\sigma=\tfrac12(D+SDS).
\]

Each offered edge thus gives a fair stay or interchange of its sector labels. This holds for any internal colour, any untouched reference and any amount of preceding evolution under the stated calendar. It also holds when the two positions are actually read after every offer. Other readouts can distinguish the sign and the internal colour. The identity provides a source map from this six-level law to the binary conditional-resampling theorem. The complete connected configuration graph has a positive self-loop and symmetric transitions, so its unique stationary probability is uniform over the 66 pairs. [Independent position reduction on charged daughters](../../row_02/native_flight/README.md) · [Checked sign identity](../../row_17/PairRecords.lean) · [Binary repair theorem](../../../../../../paper/screen_microphysics_and_observer_synchronization.tex) · [Six-level verification](test_mobile_colour.py)

| Initial graph separation | End at 1 | End at 2 | End at 3 |
| --- | ---: | ---: | ---: |
| 1 | 14/15 | 1/15 | 0 |
| 2 | 1/15 | 9/10 | 1/30 |
| 3 | 0 | 1/6 | 5/6 |

There are 30, 30 and 6 pairs in the three shells. The raw stationary shell probabilities are \(5/11,5/11,1/11\). Dividing each probability by its number of pairs gives \(1/66\) throughout. The log reverse/forward odds for specified configurations are zero. If the reader interprets those odds through reversible thermal detailed balance, the inferred potential difference is zero in units of \(k_BT\) for each outward hop. This conclusion needs no estimate of the temperature provided it is finite and positive.

For the distance-sensitive control, a proposed exchange from \(x\) to \(y\) has probability \(p=\tfrac12\min(1,2^{d(x)-d(y)})\). Use sign operators \((\sqrt{1-p}\,I\pm\sqrt p\,S)/\sqrt2\) at the same addresses. They are complete. With distinct sector tags the following sector read separates a stay from a move. The control gives outward/reverse odds \(1/2\) at each added hop and stationary shell probabilities \(20/31,10/31,1/31\). Its slope is \(\log 2\) per hop in the dimensionless thermal interpretation. The native law and this control are distinguishable through the observers' terminal positions. Two banks of 1,048,576 seeded draws per setting accompany the exact fractions. A simultaneous 99% counting half-width over 256 primitive frequencies is below 0.00228. [All dispositions](results.json)

From the repository root, replay with

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_22.mobile_colour --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q --import-mode=importlib model/candidate_laws/mamenas_visser/openwave/row_22/mobile_colour
~~~
