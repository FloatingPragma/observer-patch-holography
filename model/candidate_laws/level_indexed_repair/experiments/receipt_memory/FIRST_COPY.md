# Does confirming a page make it Bea’s first account?

**No.** At bounded Level 202, Bea records her own original for sources 0 and 4 on the very credit that delivers Ada’s offer. She then confirms Ada’s original while retaining her own first entry. The shared fact is receipt of an identified account. Asking who first wrote about this pair in each local book gives two answers.

[Matched contacts](first_copy.json) · [Independent reader](first_copy.py) · [Seal, copy and confirmation rules](../../service.c#L33)

## 2b · Reconstruct the two histories

Use ordinary placement 1, seed 1477, stock four, default priority, through settlement. Ada is at 0/0, Bea at 3/1. Each column uses the named reader’s credit count. A shared contact links entries in two books. Reading across the row gives a causal account with no common time coordinate.

| Preparation | Ada writes | Bea writes | Ada offers | Bea receives | Bea returns | Ada learns of receipt |
|---|---:|---:|---:|---:|---:|---:|
| Whole Level 1 | 7 | 9 | 9 | 10 | 12 | 10 |
| Bounded Level 202 | 61 | 64 | 63 | 64 | 66 | 65 |

At 202 Bea holds label mask 1. Ada’s 22nd side-1 debit carries mask 17. On **one** arrival Bea adds source 4 to source 0. She seals the pair locally before copying missing originals. Her first entry is therefore Bea 64. The direct offer identifies Ada 61. Bea’s 22nd side-2 payment returns that offer. Ada’s credit 65 confirms Ada 61. Both local first entries survive settlement. On Level 1 Bea had already written her own original before the offer reached her.

This distinguishes three questions. Did both observe the source pair? Yes. Did Bea receive the original Ada offered? Yes. Does a lookup by source pair alone identify the same first original on both sides? No. A protocol using the pair as a unique event ID would fail A2 on these preparations. Matching by pair, writer and writer credit resolves which original is meant. A later observer still needs access to that particular record.

## Checks and limits

Run `python3 -B first_copy.py --verify` here with NumPy and a C compiler. This is an exploratory counterexample found by inspecting the first-page indices, then checked independently from local records. The reader rebuilds both label unions from the openings and paid contacts, matches the first direct offer after Ada’s seal and follows Bea’s next direct return. Only then does it compare the predicted addresses and confirmation with the recorded originals, offers and acknowledgement. The seal-before-copy rule and the direct return contract are supplied. This is a pooled analysis of two journals. Neither reader automatically receives the other’s first-entry index.

Muting source 4 removes both originals and the confirmation. The readers’ contact identifiers and clock sequences remain exactly unchanged on both geometries, with 77,492 and 6,643,230 payments respectively. The Level 202 patch has an absorbing boundary. The two preparations establish no whole-sphere frequency of competing accounts and no conversion from credits to elapsed seconds.
