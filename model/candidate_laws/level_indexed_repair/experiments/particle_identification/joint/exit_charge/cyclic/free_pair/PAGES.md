# Can a late probe distinguish two captures with identical new payment books?

**Yes. On Level 202 the late readers each see the same two bytes in both runs. Their retained copies give different dates for when the same catcher first learned a pair of labels.** The date is receipt 1 or 2 at that catcher. Both readers can obtain the same date on separate payments. The result identifies a record that can be copied. It gives no conserved particle count.

This is level-indexed repair v0.1. The final law remains open. [Predictions](PAGE_PLAN.md) · [Layout](page_chart.py) · [Native experiment](page_acquire.py) · [Archive](pages.json.gz) · [Independent check](page_read.py)

## 2a · What the two questions reveal

Use the [unmarked entrance](INLET.md). No source worker carries a label. At the first two receivers past the inlet put label 1 on the long arm and label 2 on the short arm. No other station starts with either label. The first detector sees both receipts before issuing if the two signals arrive together. Otherwise it can pay out only the first label on its first issue. Every later ring on this guide preserves the separation. On capture the first catcher T knows one or both labels. The second catcher W knows both.

After both captures settle, ask one of two questions on the same saved preparation. Each question costs one new grant. No station reads the preparation to choose the question.

* **Buy at W.** W pays F, which pays D, which pays T. This path brings both labels to T. If T acquired them together on capture, it keeps its original page dated 1. Otherwise T seals its own page dated 2 on learning the pair, before considering the page sent by D. T pays V with both labels in either case.
* **Buy at F.** F has no label yet. T receives a blank and issues with exactly the mask it got on capture. A packet carrying just 1 differs from one carrying just 2 even when both arrival orders gave the same binary result.

V pays U, which pays the empty register Z. Put a third label, 4, at V. When V receives both labels, their union with 4 has three members. V keeps the pair page received from T. In a separate control move 4 to U. Now V seals its own page dated 1 on receiving the pair. This replaces both readings from T with V1.

## 2b · A prediction from one copy to another

Once the question clears, fund Z once. It pays along Z–R–S–Y. After clearance fund Z once more. It pays along Z–P–Q–X. Both chains are fresh. Neither overlaps the science guide. R and P each use their own first receipt and retained page. They can compare the author and date directly. T's own records confirm when it first acquired both labels.

| Long and short arms | W question with 4 at V, A and B | W question with 4 at U, A and B | F question, mask in A and B |
| --- | --- | --- | --- |
| 30, 11 | T1, T2 | V1, V1 | 7, 5 |
| 32, 9 | T2, T1 | V1, V1 | 6, 7 |
| 30, 9 | T2, T2 | V1, V1 | 6, 5 |

At Level 202, on the 30 and 11 guide with ascending priority, R reads **3d 38** on the W question in both A and B. These bytes report a receipt and an issue with mask 7. Only the accompanying pair page at R supplies the author's date. In fact **every compact book added after capture** in the W test is identical across A and B at fixed mounting and priority. The page comparison requires the law's delivered pages. A reader restricted to those new bytes cannot make it.

| Level | T | W | V | Z | R | P |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 251 | 472 | 254 | 226 | 231 | 197 |
| 3 | 2281 | 2544 | 2286 | 2296 | 2303 | 2275 |
| 4 | 1009 | 616 | 1014 | 1018 | 1023 | 1003 |
| 5 | 19747 | 19772 | 19908 | 19934 | 19929 | 19931 |
| 202 | 4178739 | 4178746 | 4080844 | 4080862 | 4080859 | 4080861 |

## 1 · What was checked

The 120 captures include both receipt priorities on complete Levels 2 to 5 and two matching collars counted once at Level 202. Both continuations of every capture match the predictions. These are deterministic controls. Both readers share Z and give no independent sampling error. The probe buys six payments from W or five from F, then three on each reading arm. Z still holds a unit after both grants. Repeated grants pay for copies of a stored report. A local receipt date on that report gives no elapsed proper time or mass.

Run `python -IBS page_read.py` here. It checks every capture against the earlier unmarked service after removing just the label bits. It reconstructs the pages separately by matching issues and receipts on each directed contact in order, waiting for the matching issue before accepting a receipt. It needs no scheduler times and uses the saved pages only for comparison. Each observer's recorded credit advances only on a receipt. Run `python -IB page_acquire.py` with NumPy and a C11 compiler to repeat the native releases. The archive SHA-256 is `9f623e66ba0741bbe9767b77dc0764b93687d25de35d9a0cdd0c6f28839ef794`.
