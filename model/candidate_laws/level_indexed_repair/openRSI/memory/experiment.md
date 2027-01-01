# Which histories license the squared return?

[PC-001823](README.md) · [General criterion](criterion.md) · [Executable check](check.py)

## What P reads

Use the [two-return opening](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/PLAN.md) and [repeated grants](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/pause/README.md) on the width-five Level 202 boundary patch. The two placements are distinct checks.

| Placement j | P | H | D | S and its leaf | F and its leaf |
|---:|---:|---:|---:|---|---|
| 0 | 662994 | 662999 | 663006 | 662829, 662830 | 663005, 662980 |
| 1 | 1728332 | 1728345 | 1727676 | 1728335, 1728330 | 1727667, 1727670 |

P, H and D start with 321 units each. The four branch stations start with one each. Other stocks and all hands start at zero. After P's completed intakes numbered 2, 5, 8 and so on, put two units at F, stopping after the prescribed number of grants. No further drive is applied. The collector pays nothing back.

P counts receipts from H. At each complete intake between consecutive triples of P's own issues, P hears H once. Let Sᵢ and Fᵢ indicate a receipt from the corresponding source in intake i. The visible label n is an odd total from these two sources. It needs no payer name once H has been registered. The controls use identified doors. A launch at count h means selecting an opening and starting observation at that count. The process continues freely. The tested lag is three subsequent H receipts on P's clock.

For a launch at h use these records.

| Record | Reading |
|---|---|
| A | S at h−2 |
| B | F at h+2 |
| X | Odd total at h+3 |
| Y | Odd total at h+6, reserved for scoring |

Both precursors precede the first return. A is part of the preparation history. The [proof below](#why-other-traffic-cannot-spoil-the-two-precursors) gives Y = A exclusive or B throughout the tested domain. The experiment uses separate averages for A and B. The test would be uninteresting if it assumed knowledge of their pairing.

## Five launch choices

Let g = 33+i+j. Each recipe specifies i and a base number k of grants.

| Recipe | i | k | A | B | X |
|---|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 | 0 | 1 |
| 2 | 2 | 2 | 1 | 1 | 1 |
| 3 | 1 | 1 | 0 | 1 | 1 |
| 4 | 7 | 2 | 1 | 0 | 1 |
| 5 | 2 | 0 | 1 | 1 | 0 |

The last three columns let a reader reproduce the arithmetic. They are not joint inputs to the bound. In particular recipes 2 and 5 have identical precursors but differ at the midpoint. Every launch has exactly the same pair (S,F) = (0,1), a stronger check than agreement on the binary label alone. The laboratory assigns the block and recipe before A. The archive preserves A passively, so the replay checks eligibility at every designated launch without discarding any opening.

The replay uses the base number k of grants as a comparison and k+4 grants as the scored family. It reads controls separately on **both** families. The scored bound does not rely on transferring a conclusion from k to k+4. Within each family use launches h = g, g+8 and g+16 for the A, B and X controls respectively. The three control dates are therefore g−2, g+10 and g+19. For the scored family reserve the launch at g+24 with returns at g+27 and g+30. The proof of repetition below licenses the different starts. In particular the detector hypotheses needed for the inequality are checked using only records preceding the scored launch. Both endpoints of the scored return can then be checked in the original untouched journal.

A fresh restart of this same experiment repeats the selection of recipe, phase and preparation weights. In this model it has the same first-return law, irrespective of when an external experimenter starts it. Repeating the launch eight local contacts later also gives the same law without resetting any stock. The score needs only p and J. A different apparatus with possible drift would need its own delayed fresh-launch control.

## Two preparation mixtures

The laboratory chooses one of three blocks with probabilities 1/4, 1/4 and 1/2. The recipe weights in each block are supplied. Take 0 ≤ θ ≤ 1/4.

| Preparation and block | Recipe 1 | Recipe 2 | Recipe 3 | Recipe 4 | Recipe 5 |
|---|---:|---:|---:|---:|---:|
| Matched 1 | 1/2−θ | θ | 1/2 | 0 | 0 |
| Matched 2 | θ | 1/2−θ | 0 | 1/2 | 0 |
| Crossed 1 | 1−θ | θ | 0 | 0 | 0 |
| Crossed 2 | θ | 1−θ | 0 | 0 | 0 |
| Either 3 | 0 | 0 | 0 | 0 | 1 |

Give the [interval calculation](criterion.md) just the three means (x,a,b) in each block. In block 1 they are (1,θ,β), in block 2 they are (1,1−θ,1−β) and in block 3 they are (0,1,1). Here β is 1/2+θ for matched and θ for crossed. The pooled means in both cases are (1/2,3/4,3/4). Even pooled separately within the first two blocks taken together they are identical. Thus ordinary one-lag checks and unstratified comparisons leave both possibilities open.

In the matched preparation the first two blocks each have a precursor difference of 1/2. Each gives an interval [1/2,1/2+2θ] on the mass of both returns within the block. In the crossed preparation each interval is [0,2θ]. Block 3 contributes zero to J. Consequently

    matched     1/4 ≤ J ≤ 1/4+θ,
    crossed       0 ≤ J ≤ θ.

The matched precursor controls independently force r ≥ (1/4 + 1/4) × 1/2 = 1/4, without using X or a Markov assumption. In crossed the marginal floor is zero. A matched result below 1/4 would therefore also call the precursor calibration or the sampling of launch blocks into question. It could not isolate a failure of the Markov approximation.

For θ = 1/32 the largest possible error in the matched conditional arrival probability from its standardized fresh value 1/2 is 1/16. This holds separately in each block with natural arrivals. In crossed the deficit is at least 7/16 in each such block. The recorded J and r equal 1/4 in matched and zero in crossed. At θ = 0 each interval collapses to a point.

Block labels refer to the preparation protocol. They need not be visible on the two-state detector. Conditioning on a finer history can change the response. Neither mixture has been assumed Markov on individual recipes. The claim concerns the exact correction needed in the return test.

## Why other traffic cannot spoil the two precursors

The implication uses the [level-indexed repair rule](../../SPEC.md) on these bounded placements. It can be verified without the late receipts.

1. P, H and D can each issue three times on their first 106 visits even with no income, since 321−3×106 ≥ 1. Thus each uses every door once. The registered chart and the alternating service order give one guaranteed input to S from P and two to F from P and D per intake. The only other possible input to each is a payment from its own leaf. Each leaf's only paying neighbour is the middle station. No unobserved exterior schedule or carried label changes these counts under the specified law. Traffic beyond this saturated range is outside the proof.
2. During each group the leaf acts before its middle station. A leaf has at most one excess unit, since its source can pay it at most once on a visit. With no middle backlog the middle can pay every new excess unit that group, at most three. A two-unit grant to F can create a backlog. Until it clears, F pays three each time, including one to its leaf. In any three successive groups the leaf can pay back at most once, since its door turns one step per issue. The six direct inputs plus at most one return leave room to spend both granted units in three groups. Once clear, the backlog stays zero until the next grant. Induction applies because the grants are spaced three groups apart. Even a grant after group 20 clears by 23.
3. At the opening of group 24 the two hands of a branch have three possibilities each and the leaf has zero or one excess unit. This gives 18 possibilities with no middle backlog. For each, advance the leaf hand by its excess. Count whether that issue reaches the middle. Advance the middle hand by the constant direct input count plus that return. Record whether its used doors include P and its leaf. The latter bit gives the next leaf excess. This completely specifies the next group as long as the donors stay saturated. The [replay](check.py) evaluates this rule on **every** possibility with the actual doors, independently of the observed P sequence.
4. Two updates give an invariant set of eight possibilities in each branch. Every member returns after eight updates. The F presence bits in the second four positions equal those in the first four. Hence from group 26 onward S repeats after eight and F after four within the saturated range. Every date used in the comparison lies between 32 and 71. Thus S at h+6 equals S at h−2 and F at h+6 equals F at h+2. The same calculation proves invariance under each eight-contact shift used for the controls.

This isolates the future response from unmeasured details on the stated law. Replacing this proof by a period guessed from a short trace would reopen the hidden-memory question. The original experiments and the choice of periods predate the present analysis. The recipe comparison is retrospective, with scoring records excluded from the bound by the replay. The mixtures are exact weights on archived releases, with no claim of independent statistical samples or prospective preregistration.

## Evidence

The replay checks the uncompressed digests of [the base records](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/books.json.gz) and [the repeated-grant records](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/pause/pulses.json.gz). The [original reconstruction](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/pause/read.py) checks both books of each payment through settlement. The early-control replay also exhausts four equally weighted rows for every combination of the three marginal counts and forecast-error budget. These 625 checks exercise the interval arithmetic. The proof covers arbitrary distributions.
