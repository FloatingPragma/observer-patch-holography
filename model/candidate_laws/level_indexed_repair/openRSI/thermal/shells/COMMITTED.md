# Ten readings at 23 without stopping inside a payment group

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** After each completed local update, ask 23 for its last two signed entries. Ten successive answers differ in the original purchase. A one-unit grant at 40 can make two answers repeat. **One further bit at 23 distinguishes all ten stops in every trial.** Keep the parity of the number of payments received from 40.

[Original books](warning.json.gz) · [Extra grants](external.json.gz) · [Timing intervention](EXTERNAL.md) · [Exact reader](committed.py)

## Which stops are local?

Use command one at first clearance, zero shift and route, thresholds 113 and 118. Give 21 and 38 equal amounts together, 40 each or 60 each. **O** denotes this original purchase. In the other trials give 40 one extra unit between its postings 12 and 13, at one of the [five laboratory cuts](EXTERNAL.md#what-the-laboratory-varied). **E** denotes Early (25 or 26), **M** Middle (27 or 28) and **L** Late (29). Keep both receipt priorities. Start each count at one after clearance. A positive number names the payer, a negative number the payee.

At 23 group each maximal run of entries of the same sign. Count the **ends** of these groups. Each end is exactly the completion of one [half-service](../../../SPEC.md#opening-and-service) that changes 23's book. Indeed, 23 starts with its reserved unit and gets no direct grant. Each of its three neighbours can pay it at most once per intake. The next sending visit pays out the entire surplus of one to three units. This restores the initial holding before any further intake. Thus nonempty intakes and payouts alternate even if intervening visits leave no entry.

These ends can be read retrospectively. A live stop requires access to completed local updates. A stream of individual entries might reveal the end only when the next sign arrives. The count omits empty visits and assigns no physical interval. Payouts leave the receipt count unchanged.

## The ten answers and their continuation

For pairs of consecutive signed entries use the letters below. **G and I denote different readings under the two priorities.** M also changes which of them occurs at end 29.

| Letter | Ordinary | Reversed |
|---|---|---|
| A | −38, 38 | same |
| B | 38, −40 | same |
| C | −40, 38 | same |
| D | 38, −10 | same |
| E | −10, 38 | same |
| F | 38, −38 | same |
| G | 10, 38 | 38, 10 |
| H | −40, −10 | same |
| I | 38, 40 | 40, 38 |
| J | −38, −40 | same |
| K | −10, −38 | same |

| Trial | Signed positions at ends 23–32 | Answers 23–32 | Answers 33–39 |
|---|---|---|---|
| O | 31 32 33 34 35 36 38 40 42 44 | `ABCDEFGHIJ` | `CDEFGHE` |
| E | 31 32 33 34 36 38 40 42 43 44 | `ABCDIJGKAB` | `CDEFGHI` |
| M ordinary | 31 32 33 34 35 36 39 42 43 44 | `ABCDEFIKAB` | `CDEFGHI` |
| M reversed | 31 32 33 34 35 36 39 42 43 44 | `ABCDEFGKAB` | `CDEFGHI` |
| L | 31 32 33 34 35 36 38 40 42 44 | `ABCDEFGHIJ` | `CDEFGHI` |

Ends 33–38 occur at postings 45, 46, 47, 48, 50 and 52. End 39 is posting 53 in O and 54 otherwise. In the first ten answers only A and B repeat, both in E and M. A repeats at end 31 and B at 32.

A simple repetition fails on the continuation. Repeating the first ten in O or L first fails at end 33, which gives C instead of A. Repeating the first eight in E first fails at 35, which gives E instead of I. In ordinary M that repetition first fails at 37, which gives G instead of I. In reversed M it first fails at 38, which gives H instead of K. These are comparisons on the archived answers.

## Which records separate the trials?

At fixed priority compare the [signed past](INGRESS.md) of an end. Include all earlier entries on each book reached by following the matched payments backwards. This comparison covers eight books. It excludes the laboratory's funding log.

| Trials | Last common end before the difference | Last posting at 40 in that past | First different end position at 23 | First different pair at 23 |
|---|---:|---:|---:|---|
| E and M | 26 | 8 | 27 | 27 |
| M and L | 28 | 8 | 29 | 29 ordinary, 30 reversed |
| O and L | 38 | 14 | 39 | 39 |

In reversed M and L, end 29 gives the same pair G at postings 39 and 38 respectively. In O and L the past agrees through posting 52 at 23 despite the extra grant in L. At the next end 23 reads E in O and I in L.

The two endpoint observers have less information in their signed books and raw carried marks. At fixed size neither endpoint distinguishes receipt priority. Even together they cannot distinguish E from M through clearance.

* At 19 the signed books agree. The raw marks on receipts 8, 9 and 10 are 129, 129, 129 in O, 128, 128, 131 in E and M, and 129, 129, 131 in L.
* At 40 signed posting 13 first separates E and M from O and L. Posting 15 first separates O from L. The raw marks agree among all three extra grants. They first differ from O at receipt 10, giving 126 against 129.

**What 23 needs to report.** With pairs alone, ends 27, 29 and 30 distinguish the six different words through end 32. Ends 27, 31 and 39 distinguish all eight longer words. No two fixed ends suffice for either comparison within its window. Reporting the signed position alongside the pair at end 29 separates the six. Adding the pair at end 39 separates all eight.

**One-bit control.** Add to each pair the parity of 23's count of receipts from 40 since clearance. In all trials that count is two at end 23. It rises to three at end 27 in E, 29 in M and 31 in O and L, staying there through 32. Thus the repeated A and B receive opposite bits on their two appearances. Each word now has ten distinct answers. The six sets of answers are distinct. Ends 27 and 29 suffice to identify the set, and no single end works. The extra bit changes the question asked of the detector.

## Replay and extent

Run `python3 -IBS committed.py` here. The [reader](committed.py) checks 24 native trials against the [integer recurrence](warning.py), including every signed entry and both raw mark streams. It compares every group end to the active local updates and tests all the fixed pairs of stops above. Across the 17-answer words the only nonempty proper suffix matching a prefix is the nine-answer ending of E or M matching the beginning of O or L at the same priority.

The local window and its signed past extend to independent grants of at least 30 at 21 and 33 at 38. At those amounts every donor visit through half-service 39 pays three. These amounts equal the peak net expenditures. Increasing either grant preserves each payment by induction, adding only unspent surplus at that donor. All first 39 half-services change 23's book on this domain. This establishes the window without imposing a clock conversion. The comparisons through clearance at the endpoints use the archived purchases. The timing choice at 40 remains external.
