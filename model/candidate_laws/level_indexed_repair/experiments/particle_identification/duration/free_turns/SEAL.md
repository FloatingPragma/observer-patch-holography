# Read a late echo without seeing the other clock

**At credit 18, observer 67 can tell whether observer 0 heard its ninth mark in time.** It checks whether the page for two particular labels exists. A page means the echo is late. The two observers keep hearing from all three neighbours. Their ordinary counts tick on while the news takes an extra turn.

The experiment uses level-indexed repair v0.1. The final law remains open. The rule already copies [pages for pairs](PAGES.md). We chose the instruments, including the funding, the two reporting addresses, the opening hands and the source locations. We made no change to the update. The result concerns a return count. We have no conversion to physical proper time.

## 2a · What the observer does

Use Level 2 with the [prepared paths](SEAL_PLAN.md). Place the first three labels at 44, 166 and 256. Put the remaining two far away, at 360 and 362. The reader at W = 67 looks at **one entry** at credit 18. An empty page for the first two labels means three returns. A filled page means four. Its text, writer and date play no part in this call.

Compare with 0 afterwards. At 0, intake four consists of credits 10 to 12. It always includes payments from 7, 33 and 65. The following table gives just the labels in those payments. Read the columns in any order. X, Y and Q denote the first, second and third labels.

| Where a reply failed on the way from W | From 7 | From 33 | From 65 | Latest mark of W at 0 |
| --- | --- | --- | --- | ---: |
| Neither route | Y and Q | None | X and Q | 9 |
| Via 7 | Y | None | X and Q | 9 |
| Via 65 | Y and Q | None | X | 9 |
| Both routes | Y | None | X | 6 |

Whenever a route works, one of the two labels reaches 0 with Q already attached. The reader cannot reach exactly the pair X and Y in any order. When both routes fail, X and Y reach 0 alone. Station 0 writes the page. W receives a page for that pair by credit 18. To make this a detector we must also exclude an unrelated writer upstream. The [calculation below](#how-to-find-the-placements) checks every possible writer in the past of the decision.

## 2b · Check the same exchange at both ends

Start at 0's credit 3. W first covers that news on its third intake. Use the end of that intake, W's credit 9, for the other start. The next table gives end marks on a delayed release. Read each line on its own clock.

| Newest mark heard | Intake 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| At 0, from W | 0 | 3 | 6 | **6** | 12 | 15 | |
| At W, from 0 | 0 | 0 | 3 | 6 | 9 | 12 | 15 |

On a prompt release only the bold end mark changes, to 9. On that release 0 hears the reply on intake four and W's sixth intake covers that receipt. Each observer counts three returns. On a delayed release 0 hears mark 12 on intake five and W's seventh intake covers it. The two spans each increase by one. The page lets W decide at its sixth intake, before that last confirmation. W's ordinary sequence of latest end marks alone agrees throughout.

Two separate loops give the references. On each release 0 hears from V = t+1 and W hears from 2t+24, where t is twice four to the level. V exchanges payments with 3t. The [period argument](RADAR.md#when-do-the-references-have-equal-periods) applies on intakes two and three before the disturbance interrupts the middle steps. The clocks give equal periods if those full local passages repeat their delays. The count and the page test need no such assumption. Waiting to forward news can change a range inferred from the echo even when both references keep counting and all endpoints stay put.

## 1 · What changes the answer

Use the [two routes](SEAL_PLAN.md) between W and 0. Keep all opening balances fixed. At 29 and 2t+5 separately change which way each shortage goes. An inward shortage suppresses the payment from 4 to 7 or from 2t+6 to D = 2t+1. The last steps still pay, unlike the [earlier echo test](RADAR.md). Every sampled setting ran to settlement in both enumerations. The second enumeration is a check, not an additional sample.

### What the controls ruled out

* **Demand a page by 0.** The [first call](SEAL_PLAN.md) worked in 15 of 24 three-label settings. Station 7 could write its own page before copying 0's. A page by 7 at credit 13 appeared with both durations. With the third label out of reach, W retained its own page. Its local contact words, latest marks and retained pages at intake ends through credit 18 agreed across the four hand settings at fixed level and priority.
* **Move X and accept any writer.** The [revised call](SHIFT_SEAL_PLAN.md) got all 48 three-label cases right on the two global priority orders. A page meant a prompt return. Moving the third label away left the contact histories and clock marks intact. Changing just D's order to 0, 4t, 2t+6 made all three delayed cases look prompt. D could then receive Y followed by X before seeing the third label.
* **Prevent the spurious page.** With [bit 8 at 14](GUARD_PLAN.md), the message from 4t to D could block that pair. The call worked in all 24 cases with the extra nearby bit. Erasing labels and restoring the order at D recovered the same contact histories. The signed past proves the decision for all local orders on these preparations.
* **Use the opposite decision.** A detector can also signal a delay. This permits a three-label design at all three levels. The original, revised and opposite calls are separate experiments. The results below keep their tested domains separate.

## How to find the placements

Fix the two paths, four openings, collector set, reporting stations and decision at W's credit 18. An instrument reads only whether one chosen pair page exists. Each distinct bit starts at one working even register. Count the bits with sites in the causal past of this decision. The other bits must be beyond its reach. The receiver order may differ independently at each station. The same instrument must work for all those orders.

1. Match each receipt to the issue on the same directed contact with the same ordinal. Trace the past from W through those issues and the preceding local entries. Group consecutive receipts in each book. Each occupied station replies after a nonempty intake. No issue splits an intake. Permuting the receipts in one intake leaves the balance, hand, outgoing payments and final union of source labels unchanged. It can change the pages written along the way.
2. At every such intake compute the set of sites whose initial bit could have reached the station. Start with its own eligible site. Take unions along the matched payments. For a partial intake allow **any subset** of its incoming payments in addition to the earlier union. Each subset can come first. The complete intake uses all the payments.
3. Pick two sites X and Y. A page is **possible** precisely when some partial or complete set contains both and no other chosen site. Reaching that pair writes the page, possibly earlier at the same station. A page, once present, survives every later merge for that pair. The matching chain therefore brings a page to W. Conversely a retained page requires a first writer.
4. A page is **forced** precisely when some complete set contains both and no other chosen site. For the converse, suppose no such set exists. At each station only the first intake whose complete union covers both can matter. If an extra bit is already present, the pair is blocked. Otherwise put an incoming payment bearing an extra bit first. This order can be fixed for that station for the entire release, since the union retains the extra bit thereafter. All stations can do this independently. No one need write the page.
5. For a third site to suppress the page on an opening it must belong to every partial set containing the pair on that opening. To force the page it must be absent from at least one complete set containing the pair. Intersect these constraints for the four openings. Test both meanings of a page.

The same sites reach W on all four openings at a given level. With only two relevant labels, a page would always arrive. One label cannot form the pair. The following counts are exact for this instrument class, with X and Y interchangeable.

| Whole level | Eligible sites reaching W | Three-site placements where a page means prompt | Three-site placements where a page means late |
| --- | ---: | ---: | ---: |
| 2 | 152 | 0 | 99 |
| 3 | 135 | 11 | 99 |
| 4 | 136 | 0 | 99 |

**Three nearby labels suffice and are necessary** when either decision is allowed. At Levels 2 and 4 the prompt decision requires four. A reader of a writer's address, a different deadline or another instrument could have a different minimum.

### Fresh predictions

The [eleven prompt placements](PAGE_COUNT_PLAN.md) on Level 3 gave 66 prompt and 22 delayed readings. All 88 calls agreed with both books. The [late placements](LATE_PAGE_PLAN.md) have eleven choices for X, three for Y and three for Q. We ran eleven triples at each level, covering every site and all nine combinations of Y and Q. In the 132 releases with individually shuffled priorities, W saw an empty page on 99 prompt returns and a filled page on 33 delayed ones. The table of payments at 0 held in each case with V and D in place of 33 and 65. Settings share paths and count as designed comparisons.

### Scope on Level 202

The [address comparison](dose_extent.py) checks 733 registers within fourteen contacts of the 25 watched Level 4 sites. Match each source and contact by preserving its coarse face and local index. Set the same balances, programmed sides, ordinary priorities or specified permutations and working status there. A receipt can relay a new bit only on a later payment. W's eighteenth receipt lies within eleven successive transfer steps and the seventh intake used to confirm the price within thirteen. The matched neighbourhood covers the entire causal past of those readings. Unprogrammed full bursts pay every side. The three nearby labels keep their relative arrivals. The distant labels stay outside the decision. A page stores its writer by the corresponding address. Only presence enters the final decision.

This proves the early comparison on the corresponding complete Level 202 opening by finite dependence. It does not extrapolate physical seconds from smaller spheres. The ability to distinguish a delayed report leaves the separation of relay time from free propagation open.

## Replay

The [manifest](../../../../openwave/MANIFEST.sha256) identifies the preparations' archives. Run the following commands in this directory.

| Read the records | Repeat the complete releases in the law environment |
| --- | --- |
| `python seal_read.py` | `python seal.py` and `python seal.py --shift` |
| `python guard_read.py` | `python guard.py` |
| `python page_count_read.py` | `python page_count.py` and `python page_count.py --late` |

The first setup of the altered order inadvertently kept D's original priority. Both copies matched the ordinary controls exactly. The archived test checks the change before running. The placement calculation uses signed histories on the ordinary priority. Its predictions for new priorities were fixed before those additional runs.
