# How much excitation do two receipt histories require?

**2a and 2b · OW-26 source calibration · bounded Level 202 opening 1486.** Let T be observer 40's elapsed time from receipt 1 to 93. Under the clock and passive measurement hypotheses below, the mean excitation of the apparatus times T must exceed **$9{,}109\pi\hbar$ on preparation A and $9{,}128\pi\hbar$ on B**. At least one must exceed $10{,}674\pi\hbar$. The test uses readings along the paths connecting two observers as well as those between the paths.

[Native books](records.json.gz) · [Replay](boundary.py) · [Common histories](../PAST_93.md) · [Funding control](GRANT.md)

## What repeats

Use command, shift and route zero, thresholds 113 and 118 and compare the two intake priorities separately. At clearance admit 312 units at 3 and 728 at 10 together in A. Swap the amounts in B. There are no later grants. Number each observer's receipts from one after this cut.

The interval from 40's receipt 45 to 49 encloses entries 447–467 at 10, or 446–467 with reversed priority. Follow the earliest path in through 23 and the latest return. This signed segment contains 14 payments. It occurs **15 times without overlap** inside the longer enclosure from receipts 1 to 93, in both preparations. The starting balance after posting drops by 20 between consecutive copies. The signed pattern alone cannot distinguish these copies. Assigning them equal duration would require an extra assumption.

Use the [common past comparison](../PAST_93.md#when-can-a-third-observer-tell-the-histories-apart). Up to receipt 93 at each leaf, the two trials agree on the full predecessor histories of signed payments. The funding records distinguish them. Assume each leaf assigns the same elapsed reading to equal payment pasts on the same clock preparation. Assume a stationary duration ratio R of 19 to 40 within each trial. Test $q=R_B/R_A=15/11$ from the [square-root interpretation](README.md#a-test-of-the-clocks). The books leave other rates possible.

## Two paths for each enclosure

Write $I_0=T$. In A take the largest interval $J_k$ of receipts at 19 enclosed by $I_k$ at 40. In B take the largest interval $I_{k+1}$ at 40 enclosed by $J_k$. Use the measured order of transfers. For example, the first pair runs from 40[1,93] through 19[2,92] to 40[3,91]. The identical-past assumption transfers the durations between trials.

Each enclosure leaves two disjoint intervals, one from the outer start to the inner start and one from the inner end to the outer end. In each, follow $40\to23\to10\to3\to8\to19$ or its reverse. Use the earliest arrival at the first donor and the last dispatch from the second. Match each possible middle payment by directed ordinal. The first donor's readings through that payment and the second's from its receipt are ordered and disjoint. At each donor read **balance after posting and signed peer**. Every answer differs within the first 895 postings of that donor. All the selected paths lie there.

Require a fixed passive instrument at each donor giving those answers with certainty on independently stopped copies at reproducible physical dates, without receiving the index. Within each preparation use one undisturbed autonomous evolution with a lower-bounded generator. Include the timing, memory, signals, controls and power resources. Denote its mean excitation above ground by $E_A$ or $E_B$, **each in 40's units on its own trial**. No equality of the two energies is assumed.

For each middle link add the [unequal-gap bounds](../../phase_marks/FALL.md#the-time-used-inside-the-source) for those two donor sequences. Each bound prices excitation times duration in units of $\pi\hbar$. Take the largest result among alternative links. Add the results for the two ends of the enclosure to get $\alpha_k$ in A or $\beta_k$ in B. Overlapping alternatives are never added. Positive transit times give
$$
 I_k > J_k/R_A+\pi\hbar\,\alpha_k/E_A,\qquad
 J_k/R_B > I_{k+1}+\pi\hbar\,\beta_k/E_B .
$$

After p pairs, inside $I_p$ take 10's readings via 23. Use the larger of the unequal-gap and [finite weight](../../phase_marks/MANY.md#a-finite-rational-test) bounds for their count, denoted by $C_p$. This terminal comparison holds separately in each preparation. Substitution gives
$$
\frac{T}{\pi\hbar} >
\frac{a}{E_A}+\frac{b}{E_B}+\frac{c}{\min(E_A,E_B)},\qquad
a=\sum_{k=0}^{p-1}q^k\alpha_k,\quad
b=\sum_{k=0}^{p-1}q^{k+1}\beta_k,\quad c=q^p C_p .
$$
The extra q in b comes from converting $J_k/R_B$ to $J_k/R_A$. Only the terminal term uses the smaller energy, because both experiments satisfy the same terminal duration bound.

## Checks on the energy scale

The replay gives these strict lower bounds for either priority. The last column uses the unrounded sum. The two counts show ordinary and reversed priority.

| Pairs | Receipts at 40 | Answers at 10 | a | b | c | a + b + c |
|---:|---|---|---:|---:|---:|---:|
| 12 | 37–58 | 199, 200 | 1,273 | 1,292 | 7,836 | 10,401 |
| 13 | 39–55 | 137, 138 | 1,822 | 1,641 | 7,210 | 10,674 |
| 14 | 43–52 | 83, 84 | 2,401 | 2,430 | 5,718 | 10,549 |
| 15 | 45–49 | 21, 22 | 3,422 | 3,079 | 1,626 | 8,129 |

Take $a+c$ and $b+c$ at 12 pairs for the individual bounds. At 13 pairs multiply by $\max(E_A,E_B)$ to get the joint test. The rows reuse readings. The shortest interval loses many distinct answers even as the duration multiplier grows.

**Scope.** A measured upper budget below a bound would reject the joint hypotheses. [Equal rates with waits](FRONTS.md#what-remains-possible) fit the order without the factor $15/11$. No receipt count has been used as elapsed time. The archive supplies no physical T, passive instrument or autonomous energy calibration. Applying a bound to OW-26 also requires [coverage by the weighed source](../../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs) in the same units and preparation. Comparing two lower bounds establishes no mass difference.

Run `python3 -IBS boundary.py` here.
