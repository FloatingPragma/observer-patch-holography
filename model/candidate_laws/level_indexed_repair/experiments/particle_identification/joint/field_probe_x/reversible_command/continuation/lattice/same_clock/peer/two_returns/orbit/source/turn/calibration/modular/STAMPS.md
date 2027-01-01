# Both clocks on the same messages

**2a and 2b · Level-indexed repair v0.1.** H can read its own modular interval and P’s from the same two received payments. In three preparations H’s own clock advances 78 credits. P’s clock advances **74, 75 or 78** between the sends. Reading the two delivered P stamps gives the right answer in all six releases on [two placements](../../../../../PLAN.md).

[Prediction for changing the registration](DIRECT.md) · [Original X and H books](../../blind/books.json.gz) · [New P and H books](direct.json.gz) · [Reader](direct.py) · [Acquisition](acquire.py)

## Fix the two events

H 662999 receives payments from P 662994. Repeat with H 1728345 and P 1728332. Mark the 41st and 81st payments from P to H. P dates **sending** them. H dates **receiving** them. Nobody sets their origins equal. On the [installed dial](README.md#what-turns-the-dial) multiply each count difference by $2\pi/(3\ln3)$ to get that register’s modular interval.

Keep the same [opening and mounted command](../../blind/README.md). In A30 grant three to X after P’s 22nd ordinary intake and one to F after each of 23 and 37. In U30 keep the three to X and use the [continuing grants](../../../disturbed/protocol.py) to Y and F. At ordinary intake 48 P pays the specified number of extra issues before ordinary service resumes. All three commands send eight extra payments to H. In A30 the 25th goes to F.

| Preparation | P credits at the two sends, first placement | Second placement | P interval | H credits at both placements |
|---|---|---|---|---|
| A30, 24 issues | 86 to 160 | 85 to 159 | 74 | 82 to 160 |
| A30, 25 issues | 86 to 161 | 85 to 160 | 75 | 82 to 160 |
| U30, 24 issues | 87 to 165 | 86 to 164 | 78 | 82 to 160 |

Within either placement H’s earlier payment word and every delivered X mark through receipt 81 agree across the three preparations. The [ordinary count](README.md) is 32 in all six. Those readings leave three possible full P intervals. Any one estimate from them misses by at least two P credits in the worst case, attained by 76. Reading only P’s **relative sector** gives two, zero and zero modulo three. The full count resolves the last two. If placement and initial orientation are known, the two absolute sector labels also suffice on these three preparations.

## Change one registration

Register P and H on fresh copies in place of X and H. This costs the X report. Both frontier orders preserve every payment word, the doors used and the loss at settlement. At each direct receipt H keeps its own current credit and its latest P mark. Only after subtracting those pairs does the [replay](direct.py) compare against P’s book. At the first placement the A30 command with 25 issues gives 74 instead of 75 if the two intake closes following the sends are used. That endpoint error occurs once among the six.

**Why the comparison is exact.** A direct payment carries the sender’s current credit. Updating the receiver’s mark takes a maximum. No earlier path can have delivered a later count from the same sender before this receipt under the specified service. The direct mark therefore equals the sender’s count at issue, even when several issues carry the same number. At the two chosen receipts the two differences recover both modular intervals by [the installed calibration](README.md#what-turns-the-dial). Independent settlement on the matching original runs checks **116,822** delivered payments. The new receipts agree with the issuing books on **2,221** direct P to H payments and **2,270** direct H to P payments through settlement, including the burst.

**A limit on one conversion factor.** If a single factor $r$ predicted H’s reception interval from P’s emission interval with unchanged propagation delay at the two ends, it would have to map both 74 and 78 to 78. Even the best common factor has worst error $39/19$ H credits, attained at $r=39/38$ by balancing the two extreme errors. This excludes that exact conversion across these preparations. The exchange of marks supplies no reason for the two propagation delays to be equal. A change in delay or in relative clock rates is still possible. Neither seconds nor a common proper time follows from exchanging local stamps.

## Replay

Run `python3 -IBS direct.py`. With the [native dependencies](../../../../../README.md#replay), `python3 -IBu acquire.py --direct` regenerates the six releases and compares the decompressed records, SHA-256 `dd240378796ef9d95d1dffbb82b2a3038c91b4ced0f2ce534b65ee0791c40884`.
