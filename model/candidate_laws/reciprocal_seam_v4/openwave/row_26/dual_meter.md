# What can the observers measure with the inverse colour matrix?

**Two local pass bits measure the least statistical cost of shifting three recorded means.** The matrix of that cost is exactly G⁻¹. This gives the [dual face construction](dual_face.md) an operational meaning in the space of records. It leaves the identification with proper distance, area and volume open.

[Lotteries and frequencies](dual_meter.json) · [Calculation](dual_meter.py) · [Full word checks and active control](test_dual_meter.py)

## 2a · Charge a cost for changing answers

Use the [six-holder follow-up](three_balance.md), Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Number 288,291,290,481,483,480 from 0 through 5. Keep the occupied singlet preparations, parked lowers and matched release. On fresh copies at the chosen stop record all six colour names in one shared basis. The extra coins below can be tossed **after** the terminal reports.

For i=0,1,2 let dᵢ be the indicator of colour 1 at i minus its indicator at 5−i. Write y=√3 d/2. The three means vanish. By common colour symmetry each choice of colour gives one third of the full inner product of the one-hot differences. Thus E[yyᵀ]=G, the Gram matrix of the three half-differences used for the faces. Estimate it from unfiltered copies. Keep the answer scale and the three choices of axis fixed.

Choose a signed vector a with Σ|aᵢ|≤1. Select i with probability |aᵢ| and then choose one endpoint fairly. For positive aᵢ, pass if i reports colour 1 or if its partner reports anything else, asking only the selected endpoint. For negative aᵢ reverse the answer. With any remaining probability use a fair coin. Given the word, pass probability is (1+a·d)/2. Repeat with independent coins on the same recorded word. Count every trial, including both failures.

Each bit passes half the time. Write m for the shift of the mean y among words passing the first bit. Write J for the fraction of all trials on which both bits pass. Direct averaging gives

    m = (2/√3) G a,       4J − 1 = E[(a·d)²].

The first reading can use twice the all-trial average of y times the pass bit. No record or initial preparation is discarded.

## Why this cost selects the inverse

Allow any change of weights r on the words with E[r]=1, r≥0, E[ry]=m, on the original support. Use Pearson's chi-square cost E[(r−1)²]. For invertible G the difference r−1−mᵀG⁻¹y is orthogonal to every component of y. Hence

    E[(r−1)²] = mᵀG⁻¹m + E[(r−1−mᵀG⁻¹y)²].

For m=2s/√3 choose a=G⁻¹s, provided the lottery is feasible. The ratio of passing to original word probabilities, with each list normalized, is r=1+a·d. This attains the minimum exactly. Along a small variation with mean derivative m the same projection on the derivative of r proves the minimum Fisher information at zero. It is the full word distribution being reweighted. There is no claim of minimum mechanical work or of making the unfiltered holders change their earlier reports.

Compare s₊=(1,0,1)/5 with s₋=(1,0,−1)/5. The difference J₊−J₋ reads 4(G⁻¹)₀₂/75. Axes 0 and 2 are orthogonal in this metric exactly when the difference is zero. Repeating with the three unit axes at the same scale and their pairwise sums determines the whole quadratic form whenever those lotteries are feasible.

## Held frequencies

The [pressure changes](held_pressure.md) use the matched stop before A. The calibrated lotteries give

| Preparation | Both pass for s₊ | Both pass for s₋ | Difference |
|---|---:|---:|---:|
| −1/54 | .307863 | .305555 | +.002307 |
| Balanced | .306667 | .306667 | 0 |
| +1/54 | .305520 | .307823 | −.002303 |

The signs survive absolute error .001 per joint frequency including all calibration errors. Here the direct element G₀₂ is −31/3240, 0, +31/3240, respectively. Changing from the cost of selecting an answer shift to the variance of a prescribed bias would reverse the sign. As a control increase the pass probability by (indicator of equal names on 23 minus its mean)/20. This gives valid probabilities for these lotteries. It leaves the three shifts unchanged by colour symmetry and increases J by the variance of this indicator divided by 400.

On each of the [four fixed-determinant preparations](dual_face.md), take the face signs v and the specified stretch h. Before reading the terminal words, use a = (17/8)[I/h + (h²−1/h) vvᵀ/3]s. The independent test sums over all 90 allowed colour words and verifies the requested means and

    J₊−J₋ = (17/450)(h²−1/h) v₀v₂.

The magnitude exceeds .00088 on both noncentral settings, resolvable with total error below .00044 per J. The test checks the statistics using the same words as the face construction.

## What changes in an active experiment?

Let one ordinary A visit pass and use fresh copies immediately before B. Apply the phase exp(−iφdᵢ) by opposite local phases on a mirror pair, then read d₂ after B. On 05 the pulse cannot affect 23 during this visit. For a pulse on 23 itself, with odd rate p₂₃, the result is

    E[d₂ after B] = (3p₂₃−1) sin(2φ)/3.

Indeed swap S reverses d₂, so T†d₂T=i d₂S. The pair marginal is uniform within each sign sector with weights 1−p₂₃ and p₂₃. The trace of d₂² on either sector is 2. The checks at φ=±π/4 give ±28/51 on the pressure arms and ±4/9 on the nearby steady reference. In particular the disjoint 05 pulse gives zero on 23 even when conditioning on a 05 answer changes the 23 reports. The choice of control and the meaning of cost matter.

## 2b · What remains independent

The Fisher metric in the coordinates of the requested means is G⁻¹ at the reference. Nothing in the lottery establishes that a unit answer shift moves a physical station, that its cost is squared proper distance, or that a determinant held fixed by this procedure fixes proper volume. Those identifications still require a [matched survey](ball_survey.md) or an implication from independent calibration records.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.dual_meter"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_dual_meter"
~~~
