# Can two panels read the entire lifted frame at the end?

**Both panels read 120 distinct triples on a complete Level 2 sphere.** Each panel uses only the individual books of six receivers who get their first payments after the programme ends. The 120 answers support all 240 next turns of the [binary cover](COVER.md). Reversing the order of the two feedback drives leaves 113 distinct answers on the same test and breaks the predicted identification.

This is a feedback experiment on level-indexed repair v0.1. The final law remains open. The laboratory supplies three separate rings, pilot payments, stopping rules, the coupling between the rings and the opening. The rings exchange no payments with one another. A controller reads three local reports at the first ring and buys the indicated questions at the other two.

[Predictions and test words](THREE_PLAN.md) · [Native acquisition](three.py) · [All books](three.json.gz) · [Independent replay](three_read.py)

## 2a · What do the receivers know?

Start the [first ring](README.md) at 4 and the [other rings](RELEASE.md) at 0 and 1. Each A drives only the first ring. Before each B survey that ring in order 012345. Let $p_i$ count pilot receipts at catcher $i$ before its worker payment in this survey. Execute B on the first ring and buy the following sequence on each of the others, using residues 0, 1 and 2.

$$U^{(2-p_2)\bmod 3}\ V^{(2-p_0-p_1)\bmod 3}.$$

At the end, give one resident to each reporting catcher and pay for a survey of each ring. Each receiver sees seven pilot payments and one forwarded payment. The number of pilot marks before that payment is the local reading. Use the earlier survey calibrations without changes. The station numbers below are working registers.

| Ring | Workers in order | Panel one | Panel two |
| --- | --- | --- | --- |
| First | 0, 65, 70, 67, 4, 7 | 96, 135 | 130, 25 |
| Second | 9, 14, 11, 164, 167, 160 | 55, 50 | 21, 185 |
| Third | 104, 111, 106, 333, 334, 329 | 150, 147 | 116, 346 |

The first reading takes five values. The first two together take forty. All three distinguish 120. For example, five A commands give **401**, the opening reading. Five B commands give **447**. The first ring alone misses the contrast. The order ABBABAAB gives **414** and BAABABBA gives **470**. All 486 trials have exact agreement between the two panels.

## 2b · Why three counts suffice for the coupling

Here is the design calculation. Use [the matrix convention](HARMONICS.md) with A lifted to $a$ and B to $-b$. For each ordinary answer $i$ let $s_i$ be the unique power of $a$ which takes 4 to $i$. Factor a frame as $g=h s_i$, where $h$ fixes 4 in projection. Multiplying by $a$ leaves $h$ unchanged. For B one must multiply $h$ on the right by $s_i(-b)s_{B(i)}^{-1}$. On the eight answers the actions U and V represent $-ab$ and $-ba$. Direct multiplication gives the last column.

| $i$ | $p_0$ | $p_1$ | $p_2$ | Required action |
| ---: | ---: | ---: | ---: | --- |
| 0 | 1 | 2 | 3 | UUVV |
| 1 | 6 | 3 | 2 | VV |
| 2 | 6 | 2 | 3 | UU |
| 3 | 3 | 2 | 1 | U |
| 4 | 1 | 3 | 2 | V |

The two residues reproduce these five actions. The images of 0 and 1 together distinguish all 24 possibilities for $h$. Consequently the two eight-answer chambers and the first ring together distinguish the full frame. This explains why we chose this control. The group was a design target.

The replay checks every grant through both ends of each payment. It compares all 120 representatives and both extensions of each with the registered predictions. At every observed triple, the issue counts modulo three agree at all eighteen workers across its preparations. The final surveys restore those residues. With the resident and withdrawal rules fixed, these determine the next paid exits on the rings. No equivalence of the entire retained histories follows.

For the control, use V before U with precisely the same rule for their exponents. AABAB and BAAA give **067** in the registered order. They now give **016** and **067**. The 113 distinct triples refer to the 241 registered comparison words including the empty word. The two additional order challenges still give 414 and 470. Those two tests alone would have missed the failure.

## Relation to the five-level code

The [frequency calculation](HARMONICS.md) can now use a set of independently read final answers instead of reconstructing the frame from the full command sequence. The replay repeats its exact checks on these labels. Keeping the slowest nonconstant modes separately in both sign sectors and taking the first harmonic of a reference turn gives the triplet and pair. This operation is still a choice of reader. The experiment establishes neither a transported gauge current nor a freely propagating spinor. An independent matter detector would have to select that response without the controller telling the other rings which questions to buy.

Run `python -IBS three_read.py` for the receipt check and `python -IB three.py` for the native comparison.
