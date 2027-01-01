# Two observers measure a relative phase without agreeing on the first sample

**2a and 2b · Level-indexed repair v0.1 · Level 2 and bounded Level 202.** H counts returns separately on two branches. P can read only their sum from H's payments. On two equally funded preparations, **P's whole record agrees through settlement** if nobody intervenes. Give the same single unit to the same station in both cases. H's next payment to P carries **114 or 115**. The joint count separates the preparations while each branch still gives four ones in eight readings.

Two counts suffice to predict what H will see after a payment at a different station. All **32 of 32** predictions agree. The two observers may start counting at different contacts. They do need to know which operation and which block they are comparing.

[Observer records](one_unit.json.gz) · [Native acquisition](single.py) · [Independent replay](check_single.py) · [Which quantum descriptions work?](SIZE.md)

## What they can read

Use the [same ten-register tree](README.md) with blank masks and no extra initial offsets on A or B. P is 0. H is 33 on Level 2 and 3 on the bounded patch. Use both door orientations with the default priority. Each buyer starts with 1,024 extra units. Add $|d|$ units at the near station of C for $d\ge 0$, or D otherwise, for $d=-3,\ldots,4$. The [branch balance](COUNTS.md#what-a-pulse-can-change) predicts that C leads D by $d$ positions modulo eight. The phase reader does not receive $d$.

Each buyer counts direct partner receipts. After every 64 exchanges in the repeated experiment, give **one unit to the near station of C**. Repeat eight times on the same release. In a separate experiment use the same first payment, then give the second unit to the **outer station of D**, then settle. Also run the six opposed openings with no further payments.

* H counts the returns from C and D in four exchanges starting at $j$. A count of one gives sign 0 and two gives sign 1. H records whether the signs agree.
* P reads H's credit $r_j$ on direct receipt $j$. Over four exchanges H receives four payments from P plus the two branch counts. Hence $r_{j+4}-r_j$ is **6 for 00, 7 for a disagreement and 8 for 11**. P needs no access to H's private branch labels. The replay checks each matched window separately.
* In each block choose the first start from 16 through 23, then advance by five seven times. The eight windows do not overlap within that choice. P and H can make their choices independently. Each visits every residue modulo eight once. The replay checks all starts at both buyers in **every** block. These are exact frequencies in a periodic stream. The starts are not independent random trials.

The four-exchange signs of either orientation give the same agreement counts. Compute them by comparing the [two verified return words](COUNTS.md) with their rotations. For each step $d$ write $M(d)$ for the number of equal signs in eight windows. Each individual sign gives four ones throughout. One unit near C changes $d$ by $+1$. One outside D changes $d$ by $-3$.

| Initial lead of C | Before $M(d)$ | After one near C | Then one outer D | Instead a second near C |
|---:|---:|---:|---:|---:|
| 0 | 8 | 2 | 4 | 4 |
| 1 | 2 | 4 | 2 | 6 |
| 2 | 4 | 6 | 8 | 0 |
| 3 | 6 | 0 | 2 | 6 |
| 4 | 0 | 6 | 4 | 4 |
| −3 | 6 | 4 | 6 | 2 |
| −2 | 4 | 2 | 0 | 8 |
| −1 | 2 | 8 | 6 | 2 |

## A prediction across perspectives

P looks up the first two counts. The eight ordered pairs are different. P can therefore predict H's response $M(d-2)$ after the outer payment using the same conversion, without an opening label or synchronized sample. The branch weights and repeated sequence were specified before acquisition. The outer forecast uses the existing weight three and the first two readings alone. The second near payment costs the same and predicts the opposite count $8-M(d-2)$. The two alternatives give different readings in **24 of 32** comparisons. At 0 and 4 this detector cannot distinguish the destinations.

For example, on the two-unit openings P first sees four agreements in either case. Both its ordinary word and its carried credits match through contact 64. With no intervention they match through settlement, as they do on the one- and three-unit swaps. Give one near unit to C. At receipt 65 P reads 114 when C started ahead and 115 when D started ahead. P now counts six or two agreements. After one outside payment on D, **H sees eight or zero**. H could already distinguish the swapped branches in its own records. The new information is relative to P.

## Predict D's individual replies from P and C

The frequency comparison allows different sample starts. A particular reply needs a matched event. P, C and D can number their receipts from H. Each full triple at H pays each of them once. Use the three payments of the same triple to match ordinals. On each branch, count returns to H between two consecutive receipts from H. Keep the enrollment and this matching rule fixed.

The [follow-up](predict_d.py) uses only P's two counts and C's earlier return pattern, together with the destination of the second grant. P has finished by H contact 119 and C by H contact 88. Combine these reports retrospectively. The experiment does not transmit a prediction to D.

* P's counts identify the initial lead $d$. C's eight indicators in groups 80–87 now lead D by $d+1$.
* Starting at group 144, predict D by repeating those eight indicators shifted ahead by $2-d$ positions if the second grant goes outside D, or $-1-d$ if it goes near C. The first case advances D by three. The second leaves D unchanged. The 64 intervening purchases span eight periods.
* Only then compare with D's issues and H's receipts in groups 144–189. All **2,944 indicators** match in both books, over 64 previously recorded runs with 46 checks each. They include absences. Each issue and its receipt witness the same transfer. This is a new calculation on the existing archive.

Two controls distinguish the information sources. At initial leads 0, −1, −2 and −3, C's entire local payment word through its 128th receipt from H is identical, but the four predicted D words differ. And if the reader matches D one contact late, each sign still occurs four times in eight while **six individual signs disagree** for every tested start. A common sampling origin can be dropped for the counts. The event correspondence still matters for a shared trial.

## Limits and replay

This is a paid phase measurement with an independently checked second reader. The laboratory supplies the branches, preparation, access to the stations, timing of the interventions and counting rule. No conversion to proper time or particle energy is assumed. The data still admit a classical explanation. The [dimension test](SIZE.md) concerns only the specified frequency reports.

Run with assertions enabled in this directory. The first two commands use only Python. The last needs NumPy and a C compiler.

~~~sh
python3 -IBS check_single.py
python3 -IBS predict_d.py
python3 -IBu single.py
~~~

The archive contains all ten payment words and both buyers' delivered dates in 88 runs. The independent reader regenerates them through settlement and checks the digest of the decompressed JSON. Native reproduction checks both service traversals.
