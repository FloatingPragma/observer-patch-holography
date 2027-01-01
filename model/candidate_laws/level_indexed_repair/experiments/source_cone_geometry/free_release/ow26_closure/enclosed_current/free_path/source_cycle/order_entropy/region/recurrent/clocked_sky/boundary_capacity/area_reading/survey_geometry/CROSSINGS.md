# One bit per marked purchase measures a change in statistical area

**2a · A boundary reading.** On the Level 2 four-home aperture, observer 0 counts all payments in either direction between itself and the outside pair 33 and 65. Observer 7 is inside with 0. Each outside book confirms its own transfers. At the end of a single-grant purchase, keep just whether the count was odd. Take the mean of this bit over purchases marked by a terminal issue at a specified outlet of 33 or 65. Call this fraction $p$.

The comparison uses the registered purchase boundaries and the exterior observer's numbered marks. It does not require a donor label in the bit reader, a shared duration or a synchronization. These are retrospective readings on the [continuing book](../../../continuous/books.json.gz) and the [changed funding book](../../fixed-books.json.gz) of level-indexed repair v0.1.

**2b · Which calibration transfers?** From the balanced reference to the changed mixture, $p$ rises from $1/3$ to $3/8$ on all four marked clocks. The [signed paths](README.md) give the same distribution of statistical volumes and the mark frequency stays at one in six purchases. A count of all crossings predicts the wrong direction if each crossing is assigned a fixed positive area.

| Marking observer and outlet | Marks before and after | Change in mean crossings on 0–33 | Change on 0–65 | Change in odd fraction |
|---|---:|---:|---:|---:|
| 33, each of 0 and 1 | 144 and 576 | 0 | −1/72 | +1/24 |
| 65, each of 1 and 2 | 72 and 72 | −1/24 | 0 | +1/24 |

The second comparison uses [two disjoint subsamples](transfer.py) of the changed funding book. The two comparisons reuse data. At any of these marks, no fixed nonnegative weighting of the two unsigned crossing means can give a positive change. This exclusion concerns this partition with these four homes on their specified sides.

## From an odd count to two predictions

Every crossing switches sides, and the path ends at the outside home making the mark. Thus odd means the path began inside. It also means the net outward current is one instead of zero. Direction and parity give the same information here. An excursion out and back adds two crossings and leaves that bit unchanged.

For the donor mixtures of the [balance calculation](BALANCE.md), fixing the mean surveyed volume and the mark fraction fixes the shares of donor 0 and the marking observer. Only the share of 7 can grow at the expense of the other outside donor. On 33's clocks that donor is 65, and on 65's clocks it is 33. Hence $t=\Delta p$ measures exactly the share transferred to 7. For this family the signed survey and the [balanced reference frequencies](modular_cost/README.md) give

$$
\Delta\langle A\rangle=(1/\sqrt{12}-1/\sqrt{24})t,
\qquad
\Delta\langle\ln c\rangle=\tfrac23\ln(10/7)t.
$$

Here $A$ is the statistical midpoint area and $c$ is the multiplicity of a closing door pair at 0 and 7 in the 36 balanced marked transitions at that outlet. The two donors have the same squared volume $1/108$. Their squared areas are $1/12$ at 7 and $1/24$ at the other outside donor. In the inner pair distribution, probability $2t/3$ moves from outcomes of multiplicity seven to an outcome of multiplicity ten. No other multiplicity class changes. The reference modular price $-\ln(c/36)$ changes with the opposite sign to $\ln c$.

For $t=1/24$ the predictions are **+0.00352295789012** in surveyed area and **+0.00990763733163 nats** in the mean log count. The replay checks them against the closing paths and pair frequencies separately on each outlet. The bit predicts a change in a mean on this constrained family. It cannot price an individual outcome.

## Control and remaining comparison

The [other two drives](../README.md) both keep the odd fraction at 1/3 and the mark fraction at 1/6 on both clocks of 33. Their volume distributions and mean statistical areas differ from balance. This rules out using the bit alone without the volume restriction. The work ruler, a proper ruler and this statistical survey are distinct calibrations. A test of the proper area ordering still needs independent lengths and bearings or the [conditional radial and volume bound](BALANCE.md#when-would-the-area-ordering-also-hold-for-proper-distances). This calculation establishes no physical area unit or gravitational coupling.

Run `python3 -IBS crossings.py` here to [match the archived contacts and replay the comparison](crossings.py). The integer counts, shares, squared geometric readings and changes of multiplicity classes are exact. The decimal values evaluate the formulas above.
