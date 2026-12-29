# Two signs at one receiver

**A common observer can distinguish three ways to fund an incoming signal by comparing it with a reference. Delaying one grant changes the answer at fixed sign.** In a separate test, changing the starting direction lets all three signed increments produce the same continuing traffic. The initial calibration matters even if observers retain every subsequent payment.

These are unmarked preparations of **level-indexed repair v0.1** on the physical Level 202 chart. The final law remains open. The sign is the [inventory modulo three](../CLASSIFICATION.md). Neither electric charge nor a particle species is assumed. The [plan](JUNCTION_PLAN.md) records which predictions followed inspection of the first books.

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

## Reproduction and limits

Run `python3 -IBS junction_read.py` here for the independent payment replay, price checks, single-grant exclusions and both decoders. Run `python3 -IB junction_acquire.py` with NumPy and a C compiler for the [native acquisition](junction_acquire.py). Empty exteriors with four and seven extra layers give identical data. SHA-256 values refer to uncompressed archives.

| Records | SHA-256 |
|---|---|
| [Original comparisons](junction.json.gz) | `835f540bbb49bedf336885a40d15ff1f8fc2c31ec6ac7743185be25356818db7` |
| [Two-grant decision and rotated sources](junction_return.json.gz) | `06b07a521142ab4653c7087fe10626b36c13427dab813a213689690726a8d48a` |
| [Calibration and credit-triggered controls](junction_price.json.gz) | `29fdbc755d20046aa46c272ceb2b6fb68bf53c076ee1f446228e64a0e7da29e6` |

The counts are exact comparisons of related preparations. They give no error rate for a new population. The reference establishes relative arrival order on a supplied apparatus. A physical clock still needs independent duration calibration. The two probes identify how a source was funded. A species measurement would have to survive changes of that apparatus and predict the behaviour of the excitation away from the source.
