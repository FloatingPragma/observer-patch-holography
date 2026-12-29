# Which source funded this particular collector payment? [OW-08]

**Two observers can tell when even the complete books leave the individual source undecided.** If mixer 1676 or station 1285 receives twice before its first payment, two source surpluses have met. Either can fund either of the later collector tickets. On all 60 enrolled two-rail releases this two-observer test agreed with an independent accounting of every payment. The working entrances 1301 and 1311 observe the disposal and loss of work. [Work measurement at the same entrances](../README.md) · [Observer replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=rail-assignments)

| Release of A = 1679 and B = 1689 | Both source assignments possible | Each ticket's source fixed | What the observers compare |
|---|---:|---:|---|
| Fund both before release | 20 | 0 | 1676’s first two entries are receipts. |
| Fund A when B first pays 1676, before 1676 pays | 5 | 15 | On opening 2, 1285’s first two entries are receipts. Its second is at credit 2. |
| Allow B to clear before funding A | 0 | 20 | A single-B calibration already accounts for the first collection. |

Each row covers four primary opening settings, each with four choices of source marks, and four runs on a second analyzer. These deterministic repeats test the roles of the apparatus and its payloads. On the same apparatus all **24 single-source controls** have exactly one source-to-ticket assignment. [Original primary releases at their frozen revision](https://github.com/FloatingPragma/observer-patch-holography/blob/e01175955bc835e6f9ed474408fa34494e6d854b/model/candidate_laws/level_indexed_repair/experiments/particle_identification/photon/exchange/books.json.gz) · [Four held settings](https://github.com/FloatingPragma/observer-patch-holography/blob/e01175955bc835e6f9ed474408fa34494e6d854b/model/candidate_laws/level_indexed_repair/experiments/particle_identification/photon/exchange/held-books.json.gz)

### 2a · What the two receivers can tell

On primary opening 42 the left entrance records its two absorber debits on its own credits **1 and 4**. When both sources are funded before release, A followed by B and B followed by A each explain every payment. After either delay, the books force B at credit 1 and A at credit 4. In the distinctly marked, fully delayed run, the second ticket carries **both** source bits although only A can fund it. The reporter retained B’s earlier contribution to its record.

With source marks suppressed, **the entire pair of output books agrees across all three timings at every primary opening**. If those timings are enrolled equally and the opening is known, even the best classifier reading only those two books gets the “unique assignment?” question right at most **8 times in 12**. The first two entries at each of 1676 and 1285 decide that question throughout the tested roster. Negative reports from those two alone need the verified roster: a different relay could host the meeting on another instrument. The exact source assignments in the unique cases use the full participating books and source-funding calibration.

### 1 and 2b · Checking that both assignments can actually pay

Each working station starts with one resident that it must retain. The scientific runs admit exactly one surplus per active source. Every scientific payment spends one surplus at its sender and delivers one to its receiver or to physical collector 653. The source locations, their funding and timing choices are supplied parts of the preparation. The reader uses the actual first mixer receipt in the partially delayed arm. For a fully delayed run it checks each station's prefix against the separately acquired B-only history and the recorded later source cut. None of these comparisons assigns a common elapsed time.

Make one node per local entry or grant. Join a debit to the matching receipt by its two addresses and directed ordinal, checking that the payload agrees. Consecutive entries at a working observer can carry forward its **remaining surplus**, computed from its own credits, debits and admitted grants. If that surplus is zero, its next entry is still later on its clock, but funding cannot cross the gap. All other working stations are parked and the check follows both grants through complete clearance.

A positive-capacity path from A’s grant to a proposed disposal is necessary for that assignment. It is sufficient here. Subtract one unit along the whole path. Every remaining capacity is nonnegative, the balances of all intermediate events are intact, and the only remaining source and sink are B’s grant and the other disposal. The graph is causally ordered, so the residual unit follows a path to that disposal. The reader constructs both paths and checks that together they account for **every** paid and retained unit. These are alternative accounts of fungible work; they do not add hidden particle identities to the law.

A second algorithm follows two explicit unit labels, allowing a choice only at a debit where both are actually available. It produces the same answers in two separately ordered traversals respecting local records, matched transfers and the enrolled release cuts. A one-ended payload change fails the bilateral check. Conversely, allowing a previously emptied station to carry funding forward on memory alone invents a source link in **all 35** uniquely assignable paired runs. [Two independent verifiers](read.py)

### A same-emission energy test that remains possible

The fully delayed releases allow a frequency measurement made independently at A or B to be compared with the work of its own collector payment. The current releases have **no such measured carrier frequencies**. On the ambiguous openings, proposed unequal source frequencies would leave a particular output’s frequency undecided even with exact payment histories. Any single value inferred from those histories alone has worst-case error at least half the frequency difference.

If fresh source-side instruments identify one radiation quantum per launch with frequencies $0<f_A<f_B$ and a common calorimeter reads the same energy $E>0$ on both individually assignable outputs, the least possible maximum discrepancy from $E=hf$ for a common conversion is
$$
\min_{h>0}\max(|E-hf_A|,|E-hf_B|)=E\frac{f_B-f_A}{f_B+f_A}.
$$
Equalizing the opposite errors gives $h=2E/(f_A+f_B)$. Frequencies, calorimeter transfer and acceptance would have to be calibrated on those emissions with their uncertainties. The existing [one-grant work and timing comparison](../README.md) gives neither that calibration nor a phase frequency. OW-08 remains Conditional.

Run `python3 -IBS read.py` for all individual assignments and recorded first meetings. The standard-library reader verifies both original archive hashes. Run `python3 -IBS cards.py` to compare the compact replay with the verified readings.
