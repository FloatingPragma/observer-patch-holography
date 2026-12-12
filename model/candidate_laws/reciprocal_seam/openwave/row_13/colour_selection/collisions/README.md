# Can two contacts at a time verify the joint colour signal?

**Yes.** Ask two contacts which colour each is missing. Count how often their answers agree. Repeat on fresh copies with a different choice of contacts or colour chart. Four specific questions suffice at exact precision. Three never suffice among these twelve questions. This tests a conditional preparation on OW-13 and both [OW-14 layouts](../../../row_14/ordinary_mass/README.md). It gives no inference of binding or isolated mass.

[Receipt](result.json) · [Calculation](study.py) · [Native sources](NATIVE.md) · [Calibration](CALIBRATION.md) · [Six-colour replay](test_gaps.py) · [Independent counts](test_study.py)

## What to measure

Use the [three odd reports](../README.md) on contacts A = 33–35, B = 14–15 and C = 29–31. Treat a failed preparation separately. Every test below conditions on three genuine odd reports. This is a simulated follow-up on observer 0’s complete Level 1 chart in `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. At the chosen count on each continuing local clock, use two of the three contacts. Only four colour readouts enter a trial.

Each contact’s two holders compare the colours they recorded. Name the missing one. There must be two different colours. Flag failure of the assumed support if this check fails. Use a common chart for all four holders. One question asks whether two contacts name the same missing colour in one chart. Call a match a collision. Use one fixed preparation across questions and independent settings hidden from the source until selection.

The four charts are the ordinary one Z and the three bases with columns ω^(kx² + jx)/√3 at colour x and column j, for k = 0,1,2 and ω a primitive cube root of unity. Call the k = 0 chart X. Each chart uses the same port programme for the four readers. The [six-pulse calibration](CALIBRATION.md) separates ideal chart synthesis from the assumption that each reader can run the sequence. Measuring all six holders at once is optional.

* **Fewest questions.** Compare AB in Z and X, then AC in Z and X. If all four collision probabilities vanish, the joint colour signal is exact. A single question has rank nine on the 27 odd coordinates. The [integer calculation](study.py) checks the common zero space for all 220 triples of questions. The dimensions are three for 204 triples, six for four and nine for twelve. All contain the target. The four specified questions leave dimension one. This minimum is for zero collision rates in these charts, with the odd reports already in hand.
* **More tolerance.** Compare AB, AC and BC in each of the first two or all four charts. Sum the separate collision **probabilities** to get C₂ or C₄. No trial needs to compare all three missing colours. For example, if C₂ is at most 0.04 after uncertainty, at least 96% of the selected weight is in the joint signal. Repeating one chart while calling it four charts can falsely return zero.

| Preparation after the three signs | Least C₂ | Least C₄ |
| --- | ---: | ---: |
| Joint determinant | 0 | 0 |
| One contact independent of the other two, allowing mixtures over the split | 2/3 | 2 |
| Three independent contacts, allowing classical mixtures | 1 | 3 |
| Six independent uniformly mixed colours before selection | 2 | 4 |

The [native column audit](NATIVE.md) shows which preparations obey the third bound. All 33 completed primary inputs touching a colour preserve it. Classically chosen whole swaps route the labels. Under the stated independence conditions, neither this routing nor the electric history can supply the missing correlation. The coherent reference comparison uses additional apparatus. Starting from six independent maximally entangled five-level home pairs, filtering the references for colour and then using the [Bell procedure](../references/README.md) gives **2/703125** per attempt, conditional on those six singles and the other preparation requirements.

## Why the bounds hold

On a contact the three normalized odd combinations are labelled by the missing colour in cyclic pair order. A common unitary rotates them by its conjugate up to a common phase. Consequently the four charts act as four mutually unbiased bases on each contact. For a pair of contacts the sum of the four equal-answer projectors is I + swap. To see it, summing over j and k in the three Fourier charts enforces equal sums and equal sums of squares of the two indices modulo three. These determine the unordered pair, including repeats. Z supplies the extra diagonal term for a repeated index.

Summing over the three choices of contacts gives 3I plus the sum of three swaps. Its eigenvalues are 0, 3 and 6 on the alternating, mixed and symmetric parts, of dimensions 1, 16 and 10. For two settings, let T be three times the Z and X sum. In cyclic coordinates T is integral. With d the six signed permutation entries of the determinant, the calculation verifies

    (T−3I)(T−6I)(T−12I)((T−9I)²−27I) = −1944 ddᵀ,     Td = 0.

Here dᵀd = 6. This fixes the one-dimensional kernel and a gap of at least one after division by three. Direct trace moments confirm both spectra. For arbitrary selected mixtures, including unread references, the determinant weight f satisfies

    f ≥ 1 − C₂,        f ≥ 1 − C₄/3.

A product across any one-contact split has f at most 1/3 by the three equal Schmidt weights. This bound survives mixtures. An ordinary label 0 at one contact and the normalized alternating pair of 1 and 2 at the other two reach both stated collision minima for this class.

For a product of three contacts write pᵢ for each single-contact distribution in one chart. The pair sum is (‖Σpᵢ‖² − Σ‖pᵢ‖²)/2. The first squared norm is at least three. Across b charts, the squared norms of one contact’s distributions sum to at most b/3 + 2/3. Indeed their deviations from uniform are orthogonal projections of the traceless density onto mutually orthogonal diagonal spaces. The total squared deviation is bounded by purity minus one third. Hence the sum for product sources is at least b − 1. Apply convexity. Ordinary labels 0, 1, 2 reach equality for either set.

## Finite trials and the false alternatives

Choose a contact pair and chart uniformly and independently on each selected copy. Against any mixture over independent splits the per-trial collision probability is at least 1/9 for two charts and 1/6 for four. The chance of no collisions falls below 1% after **40 or 26** selected trials respectively. The calculation needs the conditional bound at each trial, blind setting choices and no discarded readings. With a known downward probability error ε use (1 − p + ε)ⁿ instead. This is a design calculation. No archival hit count or laboratory precision is claimed.

Of 10,935 [matching and label choices](../references/README.md), 8,964 can give the three odd signs. Exactly 24 then give zero collisions. The 192 other choices that imitate the ordinary colour words all fail the two-setting test. For 144 the scores are (1,3), and for 48 they are (3/2,9/2). The receipt separates numbers of labels from their probabilities. The latter are proportional to the recorded integer weight. The test can detect these false alternatives without reconstructing their phases. Equal scores alone do not identify a source.

From the research root run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_13.colour_selection.collisions
.venv/bin/python -B -m "$p.study"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$p"
~~~
