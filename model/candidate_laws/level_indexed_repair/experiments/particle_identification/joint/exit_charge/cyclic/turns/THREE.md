# Can two panels read the entire lifted frame at the end?

**Both panels read 120 distinct triples on a complete Level 2 sphere.** Each panel uses only the individual books of six receivers who get their first payments after the programme ends. The 120 answers support all 240 next turns of the [binary cover](COVER.md). Reversing the order of the two feedback drives leaves 113 distinct answers on the same test and breaks the predicted identification.

This is a feedback experiment on level-indexed repair v0.1. The final law remains open. The laboratory supplies three separate rings, pilot payments, stopping rules, the coupling between the rings and the opening. The rings exchange no payments with one another. A controller reads three local reports at the first ring and buys the indicated questions at the other two.

[Predictions and test words](THREE_PLAN.md) · [Native acquisition](three.py) · [All books](three.json.gz) · [Independent replay](three_read.py) · [Two counters and a test at every opening](OPPOSITE.md)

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

## Which local readings can see the doublet component?

**Every function of either panel's final readings on any two rings misses it.** A coincidence of three clock readings can see it. This is a calculation on the [recorded trials](three.json.gz) after the experiment. It concerns a component of a response across preparations. A single coincidence is just one yes or no answer.

The [independent calculation](coincidence.py) works separately on each panel's six clocks. Label a vertex by the six positions themselves. Match each preparation to the trials with one more command. This gives two observed permutations A and B on 120 vertices without using matrix labels. Conjugate A by both permutations until the set closes. Summing these twelve changes gives the symmetric neighbour sum $T$. Five B commands give the central permutation $Z$. Both panels give the same graph under their shared preparation labels.

For a real reading $f$ on these vertices use the unnormalised filter

$$Wf=(T+6\varphi I)(T+3I)(T-2I)(I-Z)f.$$

The measured graph fixes the operator once this spectral question has been chosen. For all 120 input indicators the checker verifies $ZWf=-Wf$ and $TWf=6(\varphi-1)Wf$ with integer pairs in the basis $1,\varphi$. On that joint eigenspace the multiplier is $1080\varphi-1440$. The trace is four times this value. Hence this is precisely the four-dimensional odd space in the [frequency calculation](HARMONICS.md) before choosing a reference harmonic.

Drop the first, second or third ring. The remaining four clocks distinguish 24, 40 or 40 classes respectively. The checker applies W to the indicator of each class. All give zero. This also excludes sums of readings of different pairs, even nonlinear readings within each pair.

Now choose one of the two clocks on each ring, in the order of the station table. Record whether all three report the same position. There are eight choices of this test. For each choice apply W to its 120 yes or no values. Count how many vertices can be distinguished by the resulting values, trying all subsets of a given size.

| Coincidence tests | Best count on panel one | Best count on panel two |
| --- | ---: | ---: |
| One | 21 | 37 |
| Two | 112 | 116 |
| Three | 120 | 120 |

The same three choices work on both panels. Take the first clock everywhere, then the second clock on ring one only, then the second on rings one and three. Their three raw bits distinguish just **four** classes on each panel. The 120 distinct signatures require the measured graph and the responses across preparations. The filter uses information beyond a single triple of bits. Nothing here determines that a travelling excitation selects this component.

Run `python -IBS three_read.py` for the receipt check, `python -IBS coincidence.py` for the clock comparison and `python -IB three.py` for the native comparison.
