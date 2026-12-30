# Two signs at one receiver

**A common observer can distinguish three ways to fund an incoming signal by comparing it with a reference. Delaying one grant changes the answer at fixed sign.** In a separate test, changing the starting direction lets all three signed increments produce the same continuing traffic. The initial calibration matters even if observers retain every subsequent payment.

These are unmarked preparations of **level-indexed repair v0.1** on the physical Level 202 chart. The final law remains open. The sign is the [inventory modulo three](../CLASSIFICATION.md). Neither electric charge nor a particle species is assumed. The [plan](JUNCTION_PLAN.md) records which predictions followed inspection of the first books.

[Two groups reading a shift](PAIRED_STOCK.md) compares the original books of 36 observers with those of 49 others. On a busy background a shortage appears before the extra unit becomes distinguishable.

## 2a · What travels to the junction

Join two [two-grant guides](PAIR.md) at a single register P. Each arm has two launch stations W and C. W starts with one resident, C with none. A and B are W's other neighbours. T is the arm's last station before P. P starts ready to pay the T on arm X, then the T on arm Y. For example, P = **33360903** receives from 33360896 on X and 33360898 on Y. Their stock coefficients have opposite signs. The two W stations are 33358336 and 32674332 respectively.

Write \(s=q_T=-q_W\) separately on each arm. Give each active arm two grants. The six placements in the [selector](junctions.py) include three of each orientation of the sign on X. Both receiving priorities give twelve settings. Keep the arrangement fixed between launches.

| Funding | Where the grants go | Added sign | Reading against WC on the other arm |
|---|---|---:|---|
| WW | Both to W | \(s\) | First |
| WC | One to each | \(-s\) | Together |
| CC | Both to C | 0 | Last |

With one WW launch, T holds the entire signed increment and the only payable task at its first receipt. When P gets the task, **the sign stays at T**. This works from either side. P then pays X in both cases. Every claim about a holding and door at T or P has two checks, the paired payment books and the prices of three tasks on disposable copies at each paid cut.

With WW on both sides, P receives two payments before making another. The signed changes are still at the two T stations. P can now pay twice. It pays both T stations and each gets a second increment of its own sign. Since \(2s=-s\), the measured signs reverse. P has zero change after the two issues. On both sides A receives from T and pays K, which pays the initially vacant L. Neither L has a nonzero stock coefficient.

This looks like an exchange of signs. However, WC against WC and CC against CC give exactly the same compact journals everywhere outside the four W and C stations as WW against WW. On a given arm even the solo WW, WC and CC trials agree there. The alternatives leave different changes at the launch sites. A local reversal cannot establish that two charged particles scattered.

## 2b · Using the other arm as a reference

Use only P's first two entries. Two receipts mean a tie. A receipt and an issue mean the first payer's arm arrived first. For these joint launches this compares the settings in the order WW, WC, CC. The result holds on all 108 joint trials. It ignores which receipt wins priority in a tie. With WC fixed on the other arm, the comparison identifies each unknown setting. This rule was read from the initial data.

Three further tests vary the apparatus or the admission procedure.

* Turn the unknown W from A to C. WW now gives a tie against WC in all 24 comparisons. In fact every book outside that W and C matches the original WC against WC. WC now arrives late. CC sends work to V and fails to reach its L. A return from P through the unfunded arm can look like a second launch at P, so check both L receipts.
* Restore the original directions. Give the second W grant only on W's first receipt from A. All 24 delayed WW launches give the same outside books as WC against WC. The amount, the grant sites and the added sign are unchanged from WW. The test uses W's local credit, with no delay specified in scheduler units.
* Keep the reference at WC. Leave B as well as C vacant on the unknown side. Compare the three openings below. All 72 launches give the same outside books as the original WC comparison, now excluding W, B and C on the test arm. The subsequent S then B inquiries also match, even in the new compact entries at the launch sites.

### Why the last ambiguity survives further payments

W's cyclic order is A, B, C. Let W start with one resident. Its three neighbours have zero stock weight. On held copies W measures the cost of reaching A before release. With one resident this is one grant plus the number of earlier doors it must pay.

| First door at W | Cold cost to A | Three grants | First issues of W | Added sign on this arm |
|---|---:|---|---|---:|
| A | 1 | W, B, C | A | \(q_W\) |
| C | 2 | W, W, B | C, A | \(2q_W\) |
| B | 3 | W, W, W | B, C, A | 0 |

After the first paid visit W holds one unit facing B. B and C each hold one unit and A has received once. All holdings, ready doors and service permissions agree. Every site other than W, B and C has the same compact book. In particular the cold price is necessary information if these three alternatives are admitted without access to the private histories. The same information could come from W reporting its original first issue.

For any common sequence of ordinary grants, the [service rule](../../../../service.c#L80) selects the same payers, doors and incoming slots from these equal data. Induction gives identical new compact entries, also for an adaptive protocol using just the shared outside books. This holds while both runs are representable, for the unmarked payment rule with the same priorities. It does not cover a message reporting an old private credit, or a protocol that acts on a private journal. The cold door offset changes by exactly the amount needed to cancel the difference in funding. **Different changes from different baselines lead to the same final inventory.** This is a calibration ambiguity, consistent with conservation.

## 2b · The minimum inquiry with the original directions

Now restore the original preparation, including B's resident and the simultaneous release. Hide both W and C stations on both sides. A grant is a unit of supplied work. The results here count the cost of an inquiry after clearance. The laboratory provides the preparation, access to completed books and a clearance check.

**One active arm.** A first receipt at L identifies which arm fired. Give S on that arm one grant. After clearance give B one grant. Both have zero stock weight. Among B's new receipts read the first payer. Also check the positive receipt at H or Z during the second inquiry.

| First payer at B | Second inquiry ends with | Launch |
|---|---|---|
| W | I paying H | WW |
| O | I paying H | WC |
| O | S paying Z | CC |

This works on all 72 solo trials. Reversing the grants or combining them leaves only two distinct exterior responses for each arm. All three inquiry orders leave the same final holdings and doors for a given release. The distinguishing evidence is in the recorded history. Among single grants only A and B separate CC from the other two, and only F and S separate WW from the other two. None separates all three.

**Both arms active.** With both settings unknown, P's comparison selects a single batch of two grants. If Y comes first give B on X and S on Y one each. Otherwise give S on X and B on Y one each. On the S arm, a new receipt at B from W indicates WW. On the B arm, a new receipt at V from C indicates CC. Include certified empty reports. Combine these two answers with the original order at P. Among the nine settings exactly one agrees. The prospective test worked on all 108 joint launches. No side reads W's or C's book, but the inquiry sends payments back through the source.

Even an adaptive choice of one outside grant cannot always do this. WW/WC, WW/CC and WC/CC give the same initial exterior books, with X named first. At every outside grant site at least two of these three possibilities still agree in all new outside books. The [reader](junction_read.py) checks 27 sites for each of the 180 nonempty releases, covering every occupied outside site. A grant anywhere else outside fills a vacancy silently. Two is therefore the exact worst-case cost for identifying the joint settings in this protocol. The bound concerns additional grants, with the original books available. It says nothing about a clock period or an energy in physical units.

## 1 and 2a · What the opening must retain

**One three-valued opening record is necessary in the worst case and sufficient for this meter**, provided the closing assay is available. The lower bound allows any response to additional grants decided from outside compact books. The reader lacks the old private books inside the release region. A station that remembers and reports its own earlier direction can of course supply that information. The upper bound counts the size of the aggregate retained from calibration. It makes no claim that collecting the reports costs one payment.

### A bound for any connected set of possible launch sites

Take a connected set of working registers, each starting with one resident. Outside it allow a common empty or singly occupied background. Assume ordinary unmarked service, a lane-zero start and fixed priorities. Allow the initial directions inside to vary without telling the outside reader. Fix the total number of grants in one batch to one, two or three. Suppose a reader must determine a function of their locations for **every** permitted choice of initial directions from the outside compact histories and any common subsequent payment inquiries.

That function must be constant. To see why, move a single grant across any inside contact. Name its even end U and its odd end V. Keep the remaining grants the same. Suppose \(m\) others are at U. In the case with the extra grant at U, point U at V. In the case with it at V, point U at the door just after V. Keep the other hands fixed. The first even visit has room for \(m+1\le3\) issues. U in the first case pays V and then the very same \(m\) doors as in the second. V gets the extra unit either way before its first issue. All resulting hands and holdings agree. The two old books that can differ are inside. Even if one first visit was silent, V is now funded, so the first odd visit pays and resets the clearance counter in both runs. The induction above applies.

Move grants one contact at a time to relate any two distributions of that total. The initial directions used for one comparison may differ from those in the next. The conclusion follows by equality of the required **answer** across each edge. It does not assert one common history for every distribution. The proof uses the three-issue limit and makes no assumption that the reader or the desired function is additive. A fixed calibrated apparatus, marked reports and access to the private launch notebooks change the question.

The same conclusion holds for any finite total if each even register receives at most three grants at admission. Consider two allowed distributions. Take a simple path from a location with excess grants relative to the second distribution to one with a deficit. Choose the last occupied vertex before the deficit, move one of its grants through the intervening empty vertices to the deficit, and repeat towards the start to fill the vacancy just created. This leaves the intermediate amounts unchanged and never exceeds an even register's capacity. Each edge comparison still has \(m\le2\). These moves compare alternative openings. They say nothing about moving the grants after release.

### Sharp cost on the measured region

Use the 36 nonzero stock coefficients and their 49 working neighbours. They form one connected region with 105 internal contacts. At 33 of the even stations the three neighbours all work. Use the three-grant table there but now start **each** of B and C with one resident too. Each gets one more unit either directly or in the first visit. The common continuation still follows. The closing observations agree for all three possible increments, so fewer than three possible calibration messages cannot distinguish them.

For the converse, at a cleared comparison every one of the 85 residents is still present. No station can pay its last unit. On a disposable copy grant one unit to each. Even if a station receives before its first issue, the door on that issue is the one it had at the comparison. Using the [calibrated door offsets](../CLASSIFICATION.md), retain only

\[
D=\sum_{u} b_u(\text{first paid door at }u)\pmod 3 .
\]

Subtract the opening \(D\) from the closing \(D\). The weighted stocks agree at both ends, every payment cancels between its two accounts and exterior weights vanish. The difference therefore equals the added sign for **any** intervening grants that reach clearance under this calibration. The two assays run on separate copies. An individual observer needs access to the pooled reports to form this aggregate.

At both receiving priorities, all 210 paired single-grant comparisons agreed outside the two endpoints and on the subsequent challenge. All 66 groups of three gave identical closing challenge books within each group. The two assay readings recovered all 198 added signs. These tests use all 85 residents, separately from the two-arm experiments with vacant stations.

## 2b · Reading a single release without a challenge

**Exactly 36 reporters suffice when they retain their original journals.** Choose the panel before the release. Anyone in the region can receive a grant, including a reporter. Each reporter supplies its own compact payment history for the complete interval from admission to clearance, including a certified empty answer if idle. The observer pooling the reports gets no list of grants. This is a different information budget from retaining a calibration and discarding the private histories.

Use the 36 stations with nonzero \(q_u\). Each starts and ends with one resident. Its number of issues minus its number of receipts therefore counts grants directly to that station. Multiply by \(q_u\), sum and reduce modulo three. No counterparty names or initial directions enter. This reads the **deposit**. It does not track it through the network.

To see why fewer reporters cannot guarantee the answer, allow the unknown directions above. Every internal contact needs a reporter at one end. Otherwise the two single-grant openings on that contact give identical reports but different signs. The [single-run reader](launch_panel.py) constructs 36 disjoint contacts, so at least 36 stations must report. Moreover, for each of the 49 zero-weight relays it constructs such a set avoiding that relay. Including that relay would require a 37th slot. Hence the 36 nonzero stations are the unique smallest fixed panel.

There is a second way to read the same deposit. Ask all 85 stations for their first and last **paid** doors. For each active station subtract the offset at its first door from the offset one step beyond its last. Sum modulo three. This is the change in \(D\), since an idle station never turned. Keeping just the last doors and the identities of the active issuers fails in all 66 three-way comparisons.

Both readings match the grant lists on all 618 releases here. On reusing 1,444 stages of the five earlier [charge archives](../README.md), they agree with the lists on 1,244 zero and 100 of each nonzero sign. These include blanks and related controls. They are retrospective checks.

## Reproduction and limits

Run `python3 -IBS launch_panel.py` for the two single-run readings and the disjoint contacts.

Run `python3 -IBS junction_read.py` here for the independent payment replay, price checks, single-grant exclusions, both decoders and the connected-region check. Run `python3 -IB junction_acquire.py` with NumPy and a C compiler for the [native acquisition](junction_acquire.py). Empty exteriors with four and seven extra layers give identical data. SHA-256 values refer to uncompressed archives.

| Records | SHA-256 |
|---|---|
| [Original comparisons](junction.json.gz) | `835f540bbb49bedf336885a40d15ff1f8fc2c31ec6ac7743185be25356818db7` |
| [Two-grant decision and rotated sources](junction_return.json.gz) | `06b07a521142ab4653c7087fe10626b36c13427dab813a213689690726a8d48a` |
| [Calibration and credit-triggered controls](junction_price.json.gz) | `29fdbc755d20046aa46c272ceb2b6fb68bf53c076ee1f446228e64a0e7da29e6` |
| [All 85 calibration stations](junction_region.json.gz) | `91b5447118b6e831e2334611b08a09702fc473a7c1d166e0488b070f5e98912d` |

The counts are exact comparisons of related preparations. They give no error rate for a new population. The reference establishes relative arrival order on a supplied apparatus. A physical clock still needs independent duration calibration. The two probes identify how a source was funded. A species measurement would have to survive changes of that apparatus and predict the behaviour of the excitation away from the source.
