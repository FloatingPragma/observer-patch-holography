# All 38 departures on one settled sphere

**2a · OW-04 · Reproduction.** Can someone predict who can do an extra job next, without choosing a route? At observer 0's credit 73, worker 5 paid it. With two units in hand, 0 issued once to 11, ticket 26 on door 1. Its next entry was a receipt at credit 74. Records like these during ordinary settlement cover **every door**. They predict every handoff of the later solitary releases. The shortest journey cost 13 payments, the longest 81.

[Offline check](headline.py) · [Results](RECEIPT.json) · [Proof](Single.lean) · [Original books](../charge/coverage/signed_exits/arrival/books.json.gz) · [Jobs on copies](../charge/coverage/signed_exits/receipts.json.gz) · [Earlier preparations](../charge/coverage/exchanged_sources/mixed/batch/books.json.gz)

## What the observers can check

Use all working registers on a whole Level 0 sphere. Worker number $2h+b$ names home $h$, lane $b$. Six doors lead to collector home 19, which keeps no book. Each worker counts only its own receipts as ticks. A working payment has matching entries with the same sender, door and running ordinal. A terminal issue has only the sender's entry. No elapsed time is assigned to service order.

1. Rebuild the initial doors, masks, hands and four units per working register independently from [placement 1 and seed 5007](opening.py). Check the 3,132 matched working payments and 114 terminal issues in the ordinary opening. All 38 balances end at one, all masks at 31. No guide or door is edited.
2. Start with the opening balance plus receipts less issues. Find consecutive entries *receipt, issue, receipt* with balance two immediately before the issue. The sender cannot receive during its issue batch. Thus it issued exactly once on that visit. Exclude final entries. The resulting 598 examples include 558 working payments covering all 108 directed working doors and 40 terminal issues covering all six exits.
3. Keep the measured recipient at each door. Advance each initial hand by that worker's number of issues modulo three. From **each** possible release site on a fresh copy, trace the itinerary using this table, rotating a hand only on payment. [Forecast](headline.py#L194) uses no subsequent receipt. The historical outcomes were known before designing this comparison.
4. Give one unit once and let ordinary service run to collection. Compare each itinerary against [the native books](../charge/coverage/signed_exits/arrival/acquire.py), including every returning visit. All 38 match. There are **1,841** bilateral handoffs and **38** terminal issues. The first release starts with 0 issuing ticket 35 on door 0 at its credit 101. Worker 3 receives it at its own credit 98.
5. For the two launches with [separate job probes](../charge/coverage/signed_exits/acquire.py#L30), try each worker on its own copy, then add one grant and try again. Only the predicted worker issues twice in the combined record. Every other worker issues once. All 38 issue once after absorption. The original acquisition checks refusals. The archive retains dates and combined words. Across the 41- and 60-payment flights this checks **3,914** local books at 101 live and two terminal cuts. These interventions never enter a continuing flight.

## Why one localized response survives

Write $c$ for the vector of quiet holdings. [Single.lean](Single.lean) proves the following statements. The [native rule](../../service.c#L79) has $c_i=1$. A sender cannot spend below its reserve. Starting at or above every reserve, settlement therefore ends exactly at $c$ (`saturated`). On a finite graph with a path to collection from every site, infinite issue would propagate down a path to a collector and exhaust a finite budget. See [the stopping proof](../../DETAILS.md#L221) and [the existing one-unit theorem](../../../../../Lean/ObserverPatchHolography/PayRule/Extra.lean#L205).

If the profile is $c+e_p$, only $p$ can pay. The debit restores $c$. Exactly one ticket is in transit until a working receipt produces $c+e_q$ or collection ends the track. Repeat after each receipt. For committed visits this is `one_issue`, `one_surplus` and `no_branching`. For cuts inside a visit the unique pending ticket follows from the bilateral pairing and the one debit. Opposite lanes prevent a receiver paying within that visit. Idle visits add no observation. The proof covers arbitrary hands, receiver priorities and capacities in this family. It sets no minimum lifetime.

There is a second way to check the key step. With a quiet balance of one, [measured_step](Single.lean#L160) needs only the issue counts at two, even if counts at higher balances are unknown. The opening gives the count for every site and hand at mask 31. No other mask occurs in the continuations. Transferring that count requires the same local response on each visit. The kernel computes the count from balance alone, independently of pages, clocks, funding history or whether the current reading is a launch. A different law that remembers an external deposit could agree on settlement and branch later. The release records test that alternative. The separate `forced_at_two` lemma assumes equality of local outputs under batching. It is optional and contributes no measured premise here.

## What could break it

| Comparison | Recorded or calculated outcome |
| --- | --- |
| No deposit, two deposits at one site, or deletion of the first working receipt | The cleared background stays quiet. The single-track test rejects all 38 double releases and all 38 damaged books. These are replay controls. |
| Pay both units at balance two, keeping the **same** settled preparation and every other projected service operation | All 38 tracks fail. In 34 cases two different workers receive a payment before either can pay again. In four cases one issue goes to collection. The sender now has a vacancy. This exact counterfactual conserves total units. See `two_issue_branches`. |
| Clear three earlier grants at one interior site, then release at 37 | [Native comparison](../charge/coverage/exchanged_sources/mixed/batch/compare.py#L49). Seven of 20 earlier placements give immediate collection, including earlier placement at 0. Without those grants 37 makes a 42-payment journey. The check keeps all 40 recorded challenges from 0 and 37 on this opening. |
| Insert an actual vacancy on a different, guided Level 4 preparation | The [later detector](../recoil_comparison/port_tracks/README.md) goes dark after interruption at payment 920. One new grant permits the remaining 919 payments. This tests loss on another preparation. |

**Scope**: One freely transported, localized capacity for work up to its first absorption. A relay of identical local responses is sufficient. No tag, travelling material constituent, mass, charge, survival in a collision or universal duration follows. The [benchmark](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L106) asks for free persistence. The original law already keeps one resident and the shot deliberately adds one unit. The [original queue comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/1e1aeb2340d8086e3e62f33cabb8d0579bbfa88e/model/candidate_laws/level_indexed_repair/DETAILS.md#L221) gives a reason for using atomic payments independently of this test. That history alone cannot establish why the law was chosen. The coverage and the proof remove any dependence on finding a stable route. The earlier award concerned a [different law](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/openwave/xperiments/m10_oph/research/findings/m10_4_maintainer_review.md#L231).

## Reproduce

From this directory run `python3 -IBS headline.py --check`. With CPython 3.13.7 the standard-library replay takes about one second locally. Without the flag it prints the receipt. It checks archived inputs by SHA-256, regenerates the stock, hand, mask and ordered contacts and checks the named journal fields. Unread pages and clock messages cannot change these fields under [the rule](../../SPEC.md#opening-and-service). It does not simulate those pages. Integers are exact. The 10,000-visit and itinerary guards abort on overflow. The finite enumeration gives no statistical estimate across seeds.

From the repository root run the following commands to verify the proof and, optionally, repeat the native acquisitions with the law's Python dependencies and C compiler.

```sh
(cd Lean && lean ../model/candidate_laws/level_indexed_repair/openwave/free_persistence/Single.lean)
cd model/candidate_laws/level_indexed_repair/openwave/charge/coverage/signed_exits
python3 -B arrival/acquire.py
python3 -B acquire.py
python3 -B ../exchanged_sources/mixed/batch/compare.py
```
