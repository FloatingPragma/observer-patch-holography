# What can an observer infer from one reading?

A nonzero primary electric change identifies **which end was the double** on this cut. Squaring gives the same evidence for the strict decision and destroys that orientation. A zero leaves **2,006,862 strict and 119,530,277 quiet** comparisons possible. Both conclusions follow from matching the electric readings to the paired load records at the same contacts.

[Question and controls](DESIGN.md) · [Counts from the native records](counts.json) · [All conditional tables](readings.json) · [Measurement census](../README.md)

## How to read the evidence

Choose a record uniformly from the named finite population. Hide its address. Show only one measured symbol Y. Ask what a second record X at that same contact or owner could have said. In `comparisons`, entry `counts[i][j]` counts `x_labels[i]` together with `y_labels[j]`. Dividing a column by its sum recovers the conditional frequencies of the alternatives given the displayed reading. An empty column admits no inference.

For a symbol with counts nᵢ in N records, compute Shannon entropy H = Σ (nᵢ/N) log₂(N/nᵢ) over positive counts. All figures are in **bits per record** in the stated population. H(X|Y) averages the entropy remaining in each column. I(X;Y) = H(X) − H(X|Y) is the mean gain. For a particular reading y the receipt gives both the remaining entropy and the change from the prior, D(p(X|y) ∥ p(X)) = Σ p(x|y) log₂[p(x|y)/p(x)]. Averaging this divergence recovers I. A rare reading can be much more informative than an average reading. The ceiling for K possible symbols is log₂ K.

These are exact finite frequencies. The calculations use 48 decimal digits and round the reported logarithmic quantities to twelve places. Every measurement population is held fixed when comparing detectors. No independence of adjacent contacts is needed. Summing marginal entropies across a network would require a separate account of dependence. Neither thermodynamic entropy, algorithmic complexity nor a total amount of information in the universe is measured by these frequencies.

## A strict decision, its sign and its two witnesses

Every internal pair contributes once, oriented from the smaller native offset. Separate 17,025,009 abstentions and 35,571 one-reporting-end slots before comparing both signed readings. At the 123,539,727 enrolled internal contacts the earlier loads are the inputs **at that service**. A strict contact has opposite extremes. A quiet one has zero electric change. For the double end a strict contact can give 0 or +3 in e/3. Its peer has exactly the opposite reading. The [declared electric calibration](../../../SPEC.md#electric-seams) and shot-zero receipts establish these distinctions in the selected instrument.

| Reading of U = d²/18 | Quiet | Strict | Remaining decision entropy | Gain about decision |
|---|---:|---:|---:|---:|
| 0 | 119,530,277 | 2,006,862 | 0.121383 | 0.007091 |
| 1/2 | 0 | 2,002,588 | 0 | 4.945427 |

The decision has 0.206557 bits of entropy before reading U. The average gain is 0.087142 bits. Giving the sign as well cannot improve that decision. Only a strict contact can give either sign. But a signed −3 fixes the input loads to (0,2), and +3 fixes them to (2,0). The contrast U uses a zero field reference and supplies no rest mass. Keeping the peer's sign validates the comparison. Once the first sign is known, the second adds zero bits of symbol uncertainty. Re-pairing the two marginal histograms by their full Cartesian product destroys this redundancy.

On the 2,002,588 nonzero comparisons, 1,001,475 were negative and 1,001,113 positive in the fixed orientation. Showing U alone leaves 0.999999976429 bits about that sign on this subset. Across **all enrolled** contacts, the loss about the ordered input loads is 0.016210072674 bits per record. The sign is determined by the ordered loads whenever U is nonzero. Thus this loss is exactly H(d|U), independently checked from both tables.

## What the charge and load can establish about the substrate

The substrate question is conditional on a particular **measurement**. Take the seven [local basis outcomes](../../../SPEC.md#electric-seams) distinguished in the declared sharp calibration. Their possible load labels have multiplicities 1, 5, 1. The electric comparison further distinguishes two weak readings within the singles. Three colour outcomes still have the same charge. On the 93,721,681 reporting owners the first sharp readings give this table.

| Prepared load | Charge −3 | Charge 0 | Charge +1 |
|---|---:|---:|---:|
| Vacancy | 0 | 13,381,231 | 0 |
| Single | 13,388,705 | 13,388,371 | 40,172,245 |
| Double | 13,391,129 | 0 | 0 |

A charge of +1 pins the load to single while leaving three compatible basis outcomes. Charge 0 leaves vacancy and a weak single possible. Charge −3 leaves double and the other weak single possible. Over these owners the prepared load has entropy 1.148704 bits. Charge supplies 0.577338 bits about that load and leaves 0.571367 bits unresolved.

For the unreported basis outcome, any distribution supported on k possibilities has entropy at most log₂ k. Given the load alone the average upper bound is therefore (66,949,321 / 93,721,681) log₂ 5 = **1.658650 bits**. Given both load and charge the bound is (40,172,245 / 93,721,681) log₂ 3 = **0.679368 bits**. The uniform seven-letter calibration has an alphabet ceiling log₂ 7 = 2.807355 bits and implies a load entropy of 1.148835 bits. These are bounds and a calibration comparison. The records do not recover an arbitrary quantum preparation or establish a distribution within indistinguishable letters.

A settled single alone can come from 4,009,931 prepared vacancies, 66,949,321 original singles or 4,010,010 doubles. The remaining entropy of the initial load in this column is 0.597704 bits. Across all settled readings it is 0.478112 bits. Referring to the retained input record resolves that ambiguity. A difference in the entropy of two histograms does not establish physical erasure.

## Separate observers and preparations

Observer 0 at offset 1597151118 received 91,149,110 first-arrival loads through its own version 7,904. Their entropy is 1.148712 bits. Inlet and load have 0.000000046639 bits of empirical mutual information, including the unique home record. This small number establishes no independence theorem. The comparison with all reporting owners uses the external audit join. It accounts for 2,572,571 owners missing from this prefix. Observer 0 has no first-arrival readings for them here. Its journal is uncertified beyond the prefix. The version and the home record supply no universal time.

On the separate booked idle comparisons, 16,913,758 issuers can compare the transfer with their own outward readings and their peers' opposite readings. The issuer's transfer is outward minus primary in e/3. The ordered settled charges determine it exactly. Seeing the transfer alone still leaves uncertainty about the charge pair and the route.

| Shot | Strict, from double end H(d) | Booked H(transfer) | I(route, transfer) | H(charge pair given transfer) |
|---:|---:|---:|---:|---:|
| 0 | 0.999999 | 2.545170 | 0.472869 | 0.431428 |
| 1 | 1.000000 | 2.545259 | 0.472817 | 0.431377 |
| 2 | 1.000000 | 2.545237 | 0.472777 | 0.431129 |

The last two near-one readings round up. Shot zero uses the original sharp data and the two [repeat draws](../repeats.json) hold the contacts and bookings fixed. The [route classes](../README.md#when-can-repetition-stop) distinguish prepared and formed issuers, receiver load and the original-partner case. These are separate preparations. The table gives no entropy rate along a trajectory.

As an erasure control, retaining only the outward reading hides 314,077 transfers behind an outward zero. The remaining uncertainty about transfer averages 0.125738 bits. Retaining only returned minus primary gives constant zero, losing the entire 2.545170 bits. The latter result concerns the **difference** after the inverse. A returned absolute reading can retain the primary signal.

## Reproduce and check

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Run in this directory with Python 3.11+ and NumPy. The last two commands need only repository files.

```sh
python3 -B collect.py --verify
python3 -B report.py --verify
python3 -B test_information.py
```

[Collection](collect.py) checks hashes against the [mounted release](../../../RUNS.md#local-data-and-collider), both endpoint copies, service inputs, electric contrasts, returned readings and initial loads of all journal origins. Use `--archive DIR` for another observations root and `--material DIR` for an identical local material cache. The journal still comes from the observations root. [Reporting](report.py) checks the parent census and journal, the three calibrated shot tables, the conditional chain rule and information bounds. Omit `--verify` to regenerate the corresponding receipt. [Independent checks](test_information.py) recompute the scores with a separate logarithm, verify exact marginals, test the two sign orientations and check that the signed information loss equals the unresolved sign. No analysis depends on the private identity of a sender after constructing the paired counts.

In `counts.json`, every load axis uses 0, 1, 2. The charge axes cover all integers −3 through +1, including unoccupied values. The enrolled tensor axes are the ordered service input loads followed by both electric changes in order −3, 0, +3. Booked axes are transfer, outward and returned minus primary, each indexed from −4 through +4. The journal axes are inlet (0, 1, 2, home) and initial load. In `readings.json`, `bits` is the row entropy and `max_bits` is the maximum over its declared alphabet. For each paired table the entries of `given_y` align with `y_labels`. They give the column size, remaining entropy and divergence from the marginal. The synthetic unpaired control uses the product of the two empirical marginal weights.
