# Six dates behind two alternating payers

**2a and 2b · OW-03 · whole Level 0 opening 5007.** On a free release W hears 28 and 22 alternately, one at a time. Give W three units on a copy and ask just one question. **Does the second new receipt arrive with another payment?** Moving the intervention one receipt at a time gives a response of least period **six** on every one of twelve preparations.

The free payers repeat every two receipts. The six-date response can distinguish phases missed by those payers. It is a clock in local receipt counts. Below we test the cost of interpreting it as a material frequency.

[New records](books.json.gz) · [Acquisition](acquire.py) · [Equal remaining counts](matched.json.gz) · [Second acquisition](matched.py) · [Replay and proof checks](read.py) · [Earlier free reports](../CONTROL.md) · [Earlier grants](../whole/README.md)

[The past through 87](PAST.md) · [A choice after the probe](../late/README.md) · [Interventions after W issues](ISSUES.md) · [Six bits from W's payers](PAYERS.md) · [Change W's next payment](../detector/README.md) · [Three visits at W](../../../../../openRSI/phase_marks/SPLIT.md)

## One question at W

Use the [twelve bids](../CONTROL.md#the-smallest-report-for-both-experiments) with matching free books at worker 35, called W. After the occupied opening clears, pay 25 and then the bidder once each, clearing after each payment. Release n units each at 0 and 1 together, n equal to 96 or 102. The twelve free words at W agree at a fixed size and priority, including its issues. Throughout, an intake is a run of receipts with no intervening issue. An immediate issue at W's next opportunity after a receipt closes the group.

On separate copies let W receive t units freely, for t from 25 through 42. Give three at W at the end of the intake containing receipt t. Each such receipt is alone before intervention. Count only new receipts from this point. A bit is one if the selected receipt shares its intake, zero if alone.

| Bid | Second bit, t from 25 to 30 | t from 31 to 36 | t from 37 to 42 |
|---|---|---|---|
| 10 | 011000 | 011000 | 011000 |
| 3, 6 | 001000 | 001000 | 001000 |
| 23 | 001010 | 001010 | 001010 |
| 16, 19, 29, 30, 34, 7, 20, 14 | 111001 | 111001 | 111001 |

Both priorities, both sizes and both worker traversals give this table. A single copy receives at most one intervention. W reads no issue destination in this test. A local door returning after three issues and an alternating payer returning after two receipts remain a possible explanation of the six. The common passive word alone cannot predict which of these responses will occur.

**Extension by induction.** In the free 96 trial compare proof cuts after 82 and 96 half-services. Every next door, next lane and non-donor holding agrees. Each donor has spent six net units. Each could make all three payments at every opportunity through the later cut. W advances from 30 receipts to 36. Admitting six more units at each donor preserves that prefix with the surplus still there. It allows another identical block of payments before the original suffix, bringing the working data back to the original later cut. The replay checks the insertion on all 38 books against size 102. This uses the [same service argument](../README.md#why-the-repeats-extend-to-larger-initial-amounts).

Thus adding $6q$ initially at each donor and shifting each of the last six intervention dates by $6q$ gives the same local responses for all representable integers $q\ge0$. In that argument the pre-intervention W word gains twelve signed contacts per block. The service cuts are proof devices only. Increasing the initial amount extends the run. Each finite release still ends.

## How early can W recover the two-copy comparison?

Use the earlier [six joint answers](../CONTROL.md#the-smallest-report-for-both-experiments) labelled xyz. These specify who paid alongside W at 22 and 28 on a free copy and the grouping answers after the original later grant on another copy. Here W has a fresh copy for diagnosis. Write $t=6k+j$ with $k=4,5,6$ and $1\le j\le6$. Let f be zero for ordinary priority and one for reversed priority.

| j | First signed contact by which W alone can always settle xyz | Bids still tied through the preceding contact |
|---|---|---|
| 1 or 2 | $12k+24+f$ | 3 and 23 |
| 3 or 4 | No such contact | 10 and 3 agree through clearance |
| 5 | No such contact | 16 and 14 agree through clearance |
| 6 | $2n-16+f$ | 7 and 14 |

Contacts count both receipts and issues at W from the release. For n equal to 96 in ordinary priority, moving the same three units from receipt 30 to 25 moves the worst decision from contact 176 to **72**. The replay checks all pairs by their actual prefixes.

For the first two dates one can also decode using three intakes at W. At receipt $6k+3$, x is the company bit. At $6k+6$, y is the company bit when x is zero and the presence of **28** when x is one. If x is one, z is the company bit there. For x zero and y one use the company bit at $6k+11$ for z. Otherwise z is zero. This rule waits for the relevant groups to close. The table prices the earliest sufficient prefix, which can decide sooner.

The cutoff for the first two dates and the proposed intake reader were predicted from independent calculations before the new native continuations. The cutoff passed. **The original reader specified 22 instead of 28** for y with x one. This failed on bids 16, 19, 29, 30, 34, 7 and 20. The corrected reader, other dates beyond the two previously acquired controls and memory comparisons below are retrospective unless stated otherwise.

## How much memory must a predictor retain?

Fix priority and n. Start **after a free receipt**, at any of dates 25 through 30 for the twelve bids. Reset the tester's counter there. On a fresh continuation wait d more free receipts, $0\le d\le5$, then give the same three at the end of the intake. No intake straddles the selected cut. Return just the company bits of the first **five** new receipts. Neither a payer name nor a contact count from before the intervention enters this answer. Dates and bids index the experimenter's table. They are hidden from the responding instrument.

One comparison consists of a single d and its five bits. Two starting positions are equivalent for this test if all six comparisons agree. There are exactly **36 classes**, indexed by the six rows xyz and the six starting residues. The responses repeat at the next six starting dates. The same classes work under either priority. For each unordered pair the replay finds the first delay giving different answers on the two copies.

| First separating d | 0 | 1 | 2 | 3 | 4 | 5 | Total |
|---|---:|---:|---:|---:|---:|---:|---:|
| Class pairs | 534 | 71 | 17 | 4 | 3 | 1 | 630 |

Omit any one of the six delays and the five-bit test loses a distinction. Four bits with all delays fail too. Using delays 0, 2, 4 with the first six receipts gives 36 classes if the singleton payer is retained but just **30** with company bits alone.

**Two checks for a leaked clock.** Giving the predictor the residue for free leaves six classes within each residue. The remaining number of free receipts can also reveal the date at fixed n. To test that alternative, choose bids 10, 3, 23, 16, 7 and 14 and the [pairs of initial donor amounts](matched.py) selected by free receipt totals. They range from 96 to 103. For every one of the 36 positions, hold the number of further free receipts at W at **71**. Check on a separate free continuation, then repeat all six delays on matched preparations. Both priorities give exactly the same five-bit answers as before. This prediction was fixed before the additional native trials. The remaining count alone fails. The new preparation labels can contain information, so the responding device still has to exclude outside access to them.

**Exact cost of answering the menu.** An autonomous predictor must include anything which can pass information from before the cut to the tester, including any accessible historical record or external counter. Future commands specify only d and the proposed operation. A common continuation test with two different certain reports rules out the same predictive memory for those two positions even if the dynamics can forget information. In a quantum description the effect for the first answer acts as identity on one support and zero on the other. Thus the supports are orthogonal. Different pairs can use different effects. All 630 pairs separate, so the accessible dimension is at least 36. A classical predictor needs at least 36 distinct records.

Conversely six independent cycles of length six suffice for **this menu**. Store the row and residue at the cut. Each free receipt advances just the residue. At the intervention return the five-bit word for the current pair. These 36 words are read directly from the continuation table, with duplicate outputs permitted. Thus 36 is exact. This construction does not address how the preparation learned its row or the cost of generating all the other books. It makes no assignment of the 36 to W alone.

Even with a uniform error bound $\epsilon<1/2$ on each complete five-bit answer, a device of dimension D requires
$$
 D\ge\frac{36}{1+140\epsilon(1-\epsilon)}.
$$
For any two preparations use a separating effect M and its complement. Insert their sum between the two square roots of the density matrices in the Hilbert–Schmidt norm. The triangle inequality and the bound by the product of Hilbert–Schmidt norms after factoring each effect through its square root give $\sqrt{\operatorname{tr}(\rho_i\rho_j)}\le\sqrt{pq}+\sqrt{(1-p)(1-q)}$, with $p\ge1-\epsilon$ and $q\le\epsilon$. This is at most $2\sqrt{\epsilon(1-\epsilon)}$. Apply trace Cauchy–Schwarz to the sum of the 36 density matrices and use purity at most one on the diagonal. The experimental counts here are deterministic replays. They give no error estimate for a physical apparatus.

## A test of rest energy

Within a **single bid**, take free positions 25 through 36. Any two up to five receipts apart can be distinguished by the same choice of d and just the **second** new company bit on the two copies. This follows by cyclic shift of the first table, whose four words all have least period six. Each comparison has an actual continuation in the archive. The cut is before the extra three. Only the free motion up to the selected positions is priced.

Let T be the local physical time from receipt 25 to receipt 31 at W. Require a closed description of the free evolution with a time-independent Hamiltonian, mean excitation energy E above an independently justified floor, and a common physical test for each selected d. Include clocks, controls and any relevant environment in this accounting. The [six-gap proof](../../../../../openRSI/phase_marks/SIX_GAPS.md) gives
$$
 ET\ge5\pi\hbar
$$
even if the six gaps differ. Equality requires equal spacing. For the free predictor alone a Fourier shift on each six-cycle attains the bound at equal spacing with energies $2\pi j\hbar/T$ for $0\le j<6$ and equal spectral weights. The register at the cut is a position in one cycle. Queries are allowed to consume the register. Generating a permanent outside transcript of every transition would be an additional requirement.

Consequently **one or two de Broglie turns per six receipts are excluded if E is identified with the entire rest energy of this closed device**. They would require $ET/\hbar$ equal to $2\pi$ or $4\pi$. A material component carrying a fraction of the energy, another harmonic or an externally timed detector can give other answers. An independent measurement of the excitation's rest energy and a calibration of its frequency relative to a second observer are still needed. No physical duration of a receipt or particle identity was supplied by the counter.

## Does W actually return to the first position?

**The longer report says no.** On the equal-donor releases, keep the same copies and add three immediately at the selected cut. Count only new receipts. Compare W at 25 with W at 31. With 96 per donor, ask whether the **58th** new receipt has company. This distinguishes the two dates on ten bids. On bids 7 and 20 use receipt **62** instead. With 102 per donor the corresponding questions are 64 and 68. Both candidate copies have a closing issue for the selected intake. Even the longer question requires no silence or clearance flag.

More generally, for any j from 25 to 30 compare j and j+6. The separating question is company at new receipt $n-j-13$, or $n-j-9$ on 7 and 20. A single fixed output covering these possibilities is the ten bits from $n-43$ through $n-34$. At fixed n and priority add this output from the immediate intervention to the short menu. Across the twelve bids at positions 25 through 36 there are **82** different combined reports. Each determines the xyz row and the position, all 72 combinations occur, and some positions split further by bid. Thus 82 is a dimension lower bound for this enlarged set of tests. The later bits can sense proximity to exhaustion. The control with 71 free receipts remaining tests only the short menu.

There is a direct physical consequence. If the closed predictor must answer both tests, **all seven positions 25 through 31** must be mutually distinguishable. The early company question handles separations one through five. The longer one supplies separation six. Equal spacing now gives $ET/\hbar\ge36\pi/7$ by the [seven-position bound](../../../../../openRSI/phase_marks/PERIOD.md#a-finite-word-fixes-three-minima). Unequal spacing costs more than $5\pi+0.028$ by the six-gap proof. Thus the lower limit $5\pi$ of the early comparison cannot be attained by a device answering both. This conclusion uses an extra measurement on the same histories without introducing a physical clock rate.

## Evidence

Run **python3 -IBS read.py** here. The independent service replay checks 768 new programs, the 96 earlier three-unit programs at receipts 30 and 36, and 504 matched programs including their free controls. With the reference environment, **python3 -IB acquire.py** and **python3 -IB matched.py** repeat both worker traversal orders for every new program and compare the archived records. Each archive stores equal traversals once. The smaller set of words and the two priority checks are repeated deterministic comparisons.
