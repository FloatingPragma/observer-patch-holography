# Two observers exchange the counts on one door

Observers **15 and 30 each received both regional funding counts** on all 48 bounded Level 202 source clearings. Each then paid its own parity answer back to the other. On openings 1500 and 1501 the pair of counts was exactly the information both could reconstruct from their complete registered payment books on this menu. On opening 1499 their books agreed on further distinctions that changed the entropy response. [Native payments](reports.json.gz) · [Independent reading](read_reports.py) · [Protocol](PLAN.md)

## What each observer hears

**2a · The detector. 2b · Agreement.** First clear the four ordinary grants at one of the sixteen original placements. Every original paid word, including its five label bits, is reproduced. Consider the five-home region containing 4 and 6, the eighteen-home region containing 0 and 2, and their common door 15–30. The [three previously measured fluxes](../README.md) give the two funding counts \(X,Y\) and their sum. Before the new report, no single home’s source-clearing paid words identify total parity at any of the three openings, even allowing a different decoder on each. Pooling all eighteen home books recovers parity on 1499 alone. Pooling the five home books never recovers it.

A mounted experimenter gives each of the 23 participants twelve units to mark the start of its readout. At a source leaf the prefix of that home’s own book gives its admitted grant as issues minus receipts minus three. The initial stock was four and the cleared stock is one. Each home receives a one-unit service grant in a fixed child-before-parent programme. One complete three-door turn sends one paid ticket to each neighbour. A child therefore sends one turn for an affirmative zero, two for one, three for two. Its parent counts those receipts in its locally bracketed window. Both roots send their regional totals this way on door 15–30. A further local grant at each root closes its count window. Each then issues one turn for even, two for odd. One final admission closes that reply window.

On opening 1500, placement 0, observer 30 receives three tickets from 15 at credits 1808, 1809 and 1810. Observer 15 receives three from 30 at credits 1861, 1862 and 1863. Thus both read \((2,2)\). The subsequent ticket (15, door 2, ordinal 623) leaves at credit 1863 and arrives at 30 on credit 1814. One ticket in the reply window says **even**. The reciprocal answer (30, door 0, ordinal 607) reaches 15 at 1864. Suppressing 15’s final turns leaves 30 with an empty reply window and an identifiable missing answer. [Dates, local books and blind controls](readings.json)

The laboratory supplies 303 units on every arm, the enrolled count code, the order of enabled local services and the funding marks which delimit their windows. Each controller reads its own ledger and its own admissions. The work it spends depends on its reading. Spare units remain on the receiving ledgers. The replay accounts for every grant, local turn and two-ended transfer. Equal funding does not establish equal remaining work at each home, equal proper volume or equal physical stress.

## Which entropy actually changes?

At fixed opening a public fact must be recoverable by both readers. For each one, group together the placements indistinguishable from its paid words and local funding marks. Merge any two placements joined by either reader’s indistinguishability, including transitive links. The remaining classes form the finest deterministic result both can independently decode under the registered preparation. The nine pairs \((X,Y)\) are already read directly from the shared door in every truthful run.

| Opening | Distinct payment histories at 15 | At 30 | Finest shared classes | Shared entropy slope at \(t=1/2\), nats per unit \(t\) |
|---|---:|---:|---:|---:|
| 1499 | 16 | 15 | 15 | \(-\ln(3)/2-\ln(2)/8\) |
| 1500 | 16 | 9 | 9 | \(-\ln(3)/2\) |
| 1501 | 12 | 9 | 9 | \(-\ln(3)/2\) |

Here \(t\) changes laboratory exposure weights. A placement has probability \([1+t(-1)^{X+Y}]/16\). At \(t=1/2\) the parity is even with probability \(3/4\). The entropy of the displayed pair decreases at rate \(\ln(3)/2\) on every opening. Each marginal count keeps its full distribution, so the mutual information of the two *regional counts* increases at that rate. Both reporters learning the pair is a separate observation about communication.

For any registered record \(W\) which identifies parity, the ordinary entropy chain rule gives
\[
 H(W)=h((1+t)/2)+\tfrac{1+t}{2}H(W\mid{\rm even})
                     +\tfrac{1-t}{2}H(W\mid{\rm odd}).
\]
Within either parity sector the exposure stays uniform. Thus \(H''(W)=-1/(1-t^2)\) for every parity-resolving refinement. Its **first** derivative also includes half the difference of the two conditional entropies. On 1499 only placements 5 and 10 remain inseparable in the finest shared register. Both are even, giving precisely the extra \(-\ln(2)/8\). On 1500, forcing source 4 always to report zero leaves 15 with sixteen distinct histories, while 30 and their finest shared register have six. The shared entropy slope and curvature both vanish. With all four source reports fixed to zero, the two readers share only one class there. These controls distinguish a local distinction, an agreed answer and an agreed answer that faithfully reports the chosen source.

**A test independent of how finely the observers keep their records.** The conditional-entropy offset cancels when comparing the two positive-probability reference preparations at \(t=-1/2\) and \(t=+1/2\). Every fixed parity-resolving register therefore has \(H'(-1/2)-H'(+1/2)=\ln 3\). For one fixed reset area reader with one reading per clearing, its mean is affine in the exposure weights. With a single normalization η, the two residuals \(H'+\eta A'\) differ by exactly \(\ln 3\), so at least one has magnitude at least \(\ln(3)/2\). This holds even with additional recorded distinctions whose distribution within each placement is stable. If the model requires equilibrium only at one reference, that reference still needs its independent proper-volume and area test.

If the measured common-register entropy is the physical regional entropy entering stationary fixed-proper-volume balance, the independent area meter must give \(\eta\,dA/dt=+\ln(3)/2\) at \(t=1/2\) on 1500 and 1501. The full registered quotient of 1499 would require an additional \(+\ln(2)/8\). Each opening needs its own calibration. This is Shannon entropy of specified observer records over the prepared exposures. Identifying its physical status, source normalization and matched proper geometry remains necessary for a gravity reading. [Finite gravity implication](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean)

Run the native acquisition with NumPy and a C compiler. The second command replays the stored readings with the Python standard library.

```sh
python3 -I -B acquire_reports.py
python3 -I -S -B read_reports.py
```
