# Two products distinguish the alternating contribution

**2a · Observer comparison.** A single exchange visit can raise the sum of the four contiguous alternating weights from zero to 1/6. This tests the freedom left by the marker measurements in [the score extension](pair_extension.md). The marker uses only two colours, so every fully antisymmetric triple has zero weight there.

Use the [six-holder follow-up](pair_ruler.md) with observers 288–291–290–481–483–480 in that order. Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups with supplied product preparations, fixed exterior and terminal detectors. Compare fresh copies at launch and one continuing record later. During visit A, 291 exchanges with 290 and 481 with 483. The ends wait. The three labels have equal charge.

Write B for the sum of the four normalized antisymmetric projectors, distinct from the name of the next visit. The entries give the expectation on triples starting at 288, 291, 290 and 481, in order.

| Launch | Before A | After A | Change in B |
|---|---|---|---|
| 121131 | 0, 0, 0, 0 | 0, 1/12, 1/12, 0 | +1/6 |
| 123111 | 1/6, 1/6, 0, 0 | 1/6, 1/6, 0, 0 | 0 |

Both preparations use the minimum two label changes from all 1. With fewer, exchanges preserve a palette of at most two colours. Among all 729 basis products, 54 gain 1/6, 54 lose 1/6 and 621 keep their sum. For a separately conserved base score, adding coefficients λ before and μ after times B requires μ/6 = 0 on the first preparation and λ/3 = μ/3 on the second. Thus both coefficients vanish if conservation is required on each visit for arbitrary products. This tests that one extension. Other score families, conservation only over longer periods and the physical identification with stress require separate arguments.

## Local terminal measurements

Supply one common random colour ray to all six holders on a trial. Each records yes or no for projection onto that ray. Choose support size 1, 2 or 3 with probabilities 3/20, 8/20 or 9/20. Choose the subset uniformly. Give each selected colour equal magnitude and an independent phase from the fourth roots of unity. The holders share the same choices and phase convention.

Let p for a set of holders be the probability that all in that set answer yes, summing over all other answers and averaging over settings. For three distinct holders,

    alternating weight = 1 + 10 p(ijk) − 4 [p(ij) + p(ik) + p(jk)].

Indeed the phases cancel matrix elements between words with different colour counts. On matching counts the third moments for one, two and three occupied colours are 1/10, 1/30 and 1/60. The averaged triple effect is the symmetric projector divided by ten. The pair effect is (I + swap)/12. Substitution leaves the signed permutation sum divided by six, exactly the alternating projector. Three different labels in one fixed basis alone give no such measurement. Overlapping triples share the same local records for their mean scores. The procedure assigns no simultaneous sharp projector outcomes.

If each marginal probability is known within ε, the worst error is 22ε per triple and 176ε on the difference of sums. Resolving the first ideal change against zero needs 176ε < 1/6 under this bound. The calculated probabilities carry no finite trial count.

## Exact check

The two exchanges give four paths with numerators 1, i, i, −1 and common denominator (1+i)². For each triple, multiply each path by its permutation sign, zero for a repeated label. Add amplitudes at identical spectator records before squaring, then sum over spectators and divide by 24. The [test](test_pair_triple.py) checks the decoder on every triple matrix entry, enumerates all product inputs by integer arithmetic and compares every output weight with the six-holder simulator.

From the repository root run

```sh
python -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_pair_triple
```
