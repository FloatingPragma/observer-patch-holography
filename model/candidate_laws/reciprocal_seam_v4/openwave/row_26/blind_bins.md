# The exterior can record its letter before learning the class

**Seven fixed bits suffice and are necessary on this panel.** The two exterior pairs can pool their own records to write one letter E. On comparing later with the four-class report C, the reference has four, two, one and one equally likely extensions respectively. The class never enters the exterior decoder.

[Decoder](blind_bins.py) · [Exact frequencies](blind_bins.json) · [Forward replay](test_blind_bins.py)

## 2a · One copy, no selection

Use the [modified four classes and uniform blank](exterior_bins.md) at entry 1235, Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. This is a simulated follow-up with supplied repeated preparations and sharp analysers. Read 23,45 before B, then 12,34,56 before A one continuing write later. Preserve coherence within each sign outcome. Immediately afterwards read terminal occupations at slots 1,5,6, still before A. All trials count.

The exterior retains both crossing signs from 2 and 5 and both end signs. The central 34 measurement is performed, but its outcome is unavailable to the exterior. With odd = 1 put i = 16 s₂₃ + 8 s₄₅ + 4 s₁₂ + s₅₆. Let b be occupation at 1 and y the two bits at 56, with a 4 counted as occupied. Apply the first matching rule.

1. Return 2+b if i is 1 or 4, if i is 12 and the two y bits agree, or if i is 0 or 28 and both y bits equal b.
2. Return 1 if i is 5, or if b is zero and either i belongs to {0,12,16,20} or i is 28 with y = 11.
3. Return 0 otherwise.

On matching by trial, the exact joint probabilities in units of 1/8 are

| C ∖ E | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 1 |
| 1 | 1 | 1 | 0 | 0 |
| 2 | 1 | 0 | 0 | 0 |
| 3 | 1 | 0 | 0 | 0 |

## 1 · Why six fixed bits cannot suffice

Allow all eight raw bits, the four signs above and occupations 1256. In this order 1100 0011 occurs in both classes 2 and 3, and 0101 0101 in both 1 and 2. Forgetting bits preserves overlaps. Classes 2 and 3 therefore require the same constant output and class 1 must use that output. Their combined alphabet has size two. At least two of the four equally likely class-0 letters must be confined to records exclusive to class 0.

The [integer table](blind_bins.json) tests all 28 six-bit subsets by pooling the 136 possible exterior records. At best **608 of 1280** class-0 units are exclusive, below the required 640. Every smaller subset loses at least as much. At seven bits only dropping occupation 1 or 2 passes this necessary test. The displayed decoder drops 2. Even allowing unequal weights with the same support sizes, the six-bit conditional law in class 0 must differ from the four-way uniform law by at least 1/40 in total variation. This concerns fixed subsets of recorded bits with the same sign measurements performed. Changing those measurements or asking a new joint question changes the experiment.

## 2b · Which comparison carries the entropy response?

Zero entries remain zero on every input in the three-upper sector because the uniform blank has full rank there. Thus H(C,E) ≤ ln 8 for every such input and equality holds at the blank. On the [matched stationary changes](crossing_bit.md) the verified class score gives

    δH(E | C) = −δH(C) = −(9 ln 2 / 32) δQ.

**Conditioning still matters.** E alone has the same blank frequencies as C, but its entropy slope on [V₀](regional_null.md) is −105 ln 2 / 4 per unit, at δQ = 0. This is a coefficient for small admissible changes. A single E does not identify C. Access to both earlier crossing signs distinguishes this construction from a [terminal-only test](outside_centre.md). It establishes a balance of compared record entropies. Assigning physical area or a fixed volume would require an independent calibration.

### Can another exterior rule remove the conditioning?

Keep C and the joint blank table above. Give the decoder all eight exterior bits. Among **all fixed deterministic rules** with marginal slope δH(E) = γ ln 2 δQ on the full matched space, the only possible γ are

    −17/64, −29/128, −7/32, −27/128, −11/64.

Neither sign of 9/32 occurs. The closest misses by 1/64. Each [witness](blind_bins.json) is a 256-digit output table indexed from zero by the eight bits in the order above, most significant first. The tests replay all five with the B turns included.

The blank marginal is (1/2,1/4,1/8,1/8), so the score in bits is (0,1,2,2) up to a constant. An exterior history possible in C=2 or 3 must give 0. For the others group identical joint blank masses and identical responses on the [four matched directions](live_bit.md). In units of 1/2560 the constraints reduce to two lists.

* Eight groups touching C=1 can receive 0 or 1. Assign 320 units of C=1 to label 1.
* Five groups exclusive to C=0 also permit score 2. Assign 640 units to score 2 and check by subset sums that it splits into two labels of 320 each.

Record the C=0 mass assigned to label 1 and the four total score responses for each choice of multiplicities. This gives 3,556 and 1,386 distinct partial sums. Require 320 units of C=0 on label 1 in total and cancel the three responses independent of Q. Six matches give the five gains above. This restriction concerns only the indicated class and table. A new detector or lottery changes the question.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.blind_bins` from RER.
