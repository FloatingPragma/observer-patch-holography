# Can exterior observers predict the source clocks and a later return?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.** Six receipt counts on copies of the same preparation recover the 15 exterior work bills, all 705 interior receipt increments and the paths of 255 later probes. Two preparations give every station the same receipt and issue counts during the original pulse. Observer W still records different senders on the ninth probe. Its first reported credit from A already distinguishes the two cases.

[Six-count reader](read.py) · [New probes](sealed.json.gz) · [Reported credits](reports.json.gz) · [Preparation and work meter](../README.md) · [Blank calibration](../../retained_source/shell_balance/forecast.json.gz)

[A single reader](SOURCE.md) recovers the same bills in a longer experiment. [Six binding tests](BINDING.md) predict how a second occupied site would affect fall and light under a shared spherical description.

[A longer test](intervals/README.md) lets W recover the work bill with three reports from C and compares returns at fixed receipt numbers.

## Measuring from the rim

Use the [three-site experiment](../../retained_source/shell_balance/README.md) with donor 2 and neighbours A, B and C (7, 25 and the address ending 788037). Direct grants can fill any subset. In the other preparations the donor pays B first, then A, then C, stopping after one, two or three payments. Direct grants can fill any remaining vacancies. The pulse under test is always three new grants together at 2. The [joint purchase](../books.json.gz) prices three exterior jobs on another copy after that pulse.

A receipt advances a station's credit by one. On matched copies after the pulse, give 124 zero, one or fifteen more single grants with clearance between them. Count credits from immediately before the pulse to the first marked closing receipt, excluding the marker. All readers start these comparisons outside the 47 interior homes. A suffix identifies a unique rim address.

| Extra grants at 124 | First reader | Second reader | Profiles separated by all 21 rim counts through this prefix |
|---:|---:|---:|---:|
| 0 | …788032 | 124 | 10 |
| 1 | …788032 | 102 | 13 |
| 15 | …788146 | 48 | 14 |

These six counts recover the occupied subset and the donor's next door. There are 14 such profiles in 15 preparations. The direct triple and fully donor-paid triple have the same profile. The six counts were selected on the calibrated model before the new purchases. No five single counts selected in advance from these 21 readers at prefixes 0 through 15 suffice. The exact search considers each unresolved pair and branches over every remaining reading that can distinguish it. Even all counts through prefix 14 miss a pair. This minimum is for the stated caller, readout and candidate set.

On the passive pulse alone, even the signed journals outside 2, A, B and C give only ten classes. Two classes leave different interior clock readings possible. Replicas and the active survey matter. The lab supplies repeatable openings, grant choices and the positive closing marks. No observer reads a global time.

## Why this works

Two independent purchases on the blank reveal each potential payer's ordered contacts and whether it can pay immediately. Use only those measured lists, the candidate occupations and the shift of 2's list by its formation payments. Let $m_v$ count issues at home $v$, $s_v$ its opening units and $N_{uv}(m_u)$ the number of times its neighbour $u$ pays it in the first $m_u$ issues on that list. Start every count at zero and iterate

$$
m_v'=\max\left(0,s_v+3[ v=2 ]+\sum_u N_{uv}(m_u)-1\right).
$$

This determines counts without assuming an order for simultaneous offers. Each component is monotone. Any cleared run gives a fixed point because the payer keeps its last unit. No legal sequence can first exceed a fixed point at one station. Its incoming payments up to that moment are bounded by the same point, so it lacks a spare unit for the proposed excess issue. Iteration from zero gives the least fixed point and hence the actual counts. It predicts every directed payment multiplicity on all 15 pulses, **515 payments** in total.

After clearance a single new grant travels until a vacant station accepts it. Follow each next measured door in turn. On the calibrated menu this gives the six-count table and, on a separate copy directly after the pulse, every predicted path for **17 successive grants at W** (…788144). The observed six counts select the predictions without using the source bids, arm name, terminal doors or W's returns. The verification then checks the [adaptive bill](../README.md) of six less the number of filled sites, all 47 interior clock increments per pulse and both signed ends of all **2,615** later payments. The source bills and pulse journals were archived. W's probes, the six readings and the registrations below are follow-ups.

## Equal work, different records

All four full preparations save three grants. Each digit below is the number of receipts at W from one grant before the next admission, closed on a separate copy. W is registered with A to read A's mark on W's first receipt.

| Formation of ABC | A's first reported credit | W's 17 receipt counts |
|---|---:|---|
| Direct | 4 | `00001100300200300` |
| B paid by donor | 1 | `00001100300200111` |
| B and A paid by donor | 2 | `00001111100200111` |
| All three paid by donor | 5 | `00001100300200300` |

**What a count loses.** Compare the first two rows. The same sites are occupied, and every station issues and receives the same number of payments during the original pulse. Only 2 and C have different signed words. Among the purchased next offers only 2 changes its payee, from B to A. W's own signed words agree through eight probes. On probe nine it first hears from …788049 then …788151 in the direct run, in reverse order in the other. The third payer is …788105 in both. Its receipt counts agree through probe fourteen. Probe fifteen gives three receipts versus one. These are signed incoming contacts. A physical angle would require a bearing calibration.

**What a prior mark preserves.** In the first and fourth rows all subsequent pulse and probe payments agree. On every one of W's ten receipts it sees A at 4 or 5 respectively. A's earlier receipt during formation accounts for the difference. A constant change of origin removes it from interval comparisons. The [independent check](reports.py) reconstructs every delivered mark from the paid order by matching the directed tickets and taking the latest credit reaching each receipt. It matches 713 marks in both directions across the separate A, B and C registrations. The native reader stopped immediately at each of W's 450 arrivals across these registrations and copied the mark before allowing any further payment. Every copy agreed with the retained value. The forecasts for the new registrations used the earlier signed records.

### A delay comparison without choosing numerical link speeds

On probe nine, from W's launch to its third return, the direct path takes 8 payments. The B-paid path takes 42 and contains every directed contact of the short path with at least the same multiplicity. On probe twelve up to the second return, the containment reverses, 6 versus 4. **Any common strictly positive duration per directed contact predicts opposite delay orderings on the two probes.** Direction-dependent prices and a fixed service cost charged to each outgoing contact are allowed. No fitted distance enters.

This conclusion is conditional on the time rule. Assign one unit per contact and an extra 35 whenever …788049 immediately returns a payment to W that it just received from W. On probe nine that turn occurs only on the short path. The proposed durations become 43 and 42. A wait depending on both the incoming and outgoing contact defeats the inference. Equal stored work alone therefore determines neither the sender sequence nor a gravitational delay. Proper time, the contribution of the guide to the source, and a free probe's gravitational response remain open.

## Reproduce

Run `python3 -IBS read.py` and `python3 -IBS reports.py` here. With the model dependencies, run `python -IB acquire.py` and `python -IB marks.py` for the two collars of widths 10 and 14. Each marker is added on a disposable branch after clearance. The new reader registrations must preserve every unmarked signed journal.
