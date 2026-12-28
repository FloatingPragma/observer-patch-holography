# Copying a fact changes who can read it

**2a and 2b · Bounded Level 202, opening 1501.** Who can tell placements 10 and 11 apart between pulses 8 and 9 of 45 and 66? The [original books](../README.md) contain exactly the same 596 payments. Only 434 has different selected entries. At entry 4133 it receives from 371 on 10 and issues a payment on 11. This is enough for the complete regional books to settle the question. Two groups with no observer in common cannot both do so from their separate records yet.

Switch on [434’s report](../../volume_matching/paid_cut/README.md). Every subsequent carrier copies a positive code, 8 or 16. Other reporters’ bits are masked out. With only the selected entries, the trigger and the copying rule, the replay reconstructs all 1,192 endpoint labels on each placement. Erasing the labels restores the earlier operations. Muting 434 removes every such mark. Among 115 homes receiving positive marks in both trials, 111 have a receipt among the 214 matched payments with both endpoint dates fixed and the enrolled source and illumination homes excluded.

| Reader | Incoming ticket | Entry | Credit | Transfers from 434 on 10 | Transfers on 11 |
|---|---|---:|---:|---:|---:|
| 11 | (22,1,655) | 3924 | 1961 | 43 | 29 |
| 18 | (35,2,644) | 3874 | 1936 | 38 | 24 |

Each can now report the same source distinction. Their last payments have four distinct endpoints. The [paid paths](records.json) lie inside the region and may share earlier carriers.

## Which entropy counts the information?

Supply probability p for placement 11. Write h(p) for binary Shannon entropy in nats. The original and tagged regional records determine each other on these trials. Their probability lists are both (1−p,p), with entropy h(p). The questions independently answerable by two disjoint groups start with a single class of weight 1 and end with (1−p,p). Their entropy rises from zero to h(p).

Consequently, a regional selection that uses recorded facts, gains no new distinctions from a reversible internal copy, and includes any question both final readers can answer **must already retain the binary distinction**. The two final readers recover the whole regional class, so the later selection must recover it. Invariance carries that fact back to the earlier selection. [Lean proof](RegionalCopy.lean) · [Protocol](PLAN.md)

This result concerns the binary preparation only. A measure of who has already received a report may legitimately increase. Applying the invariant entropy to gravity needs a physical justification. For instance at p = ¾ the derivative of h is −ln 3. If this is the varying entropy, if transfer at fixed proper spatial volume is admissible and the total is stationary with area coefficient η > 0, an affine mean area must give η(A₁₁−A₁₀) = ln 3. The [six-emission count](../../volume_matching/paid_cut/matched_emission/bundle/README.md) changes in the opposite direction.

Run `python3 -I -S -B read.py` here. [Reader](read.py)
