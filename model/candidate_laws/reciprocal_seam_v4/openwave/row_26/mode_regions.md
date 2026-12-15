# Can one temporal report serve all seven regions?

**Grouping the seven mode labels cannot give the proposed regional entropy slopes.** Adding a random bit can reproduce all seven at one radius, even with shared answers on overlaps. A second radius distinguishes that supplied construction. At C the proposed source predicts a sign reversal under a single change in the mode weights.

[Checks](test_mode_regions.py) · [Temporal detector](branch_meter.md) · [Contact work](edge_work.md) · [Regional support](guide_support.md)

## 2a · Which data are available?

Use A…G on the [registered Level 202 guide](seven_flow.md), release `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are prepared follow-ups on the one-mark support. The archive supplies the contacts. On each copy A extracts coherently at local records 5+4j for j=0…81 with the [supplied memory and decoder](branch_meter.py). The test replays all seven mode preparations. On mode k, A reports k with probability η=1/2, otherwise a miss. No other mode is reported. The decoder acts on the stored amplitudes before their separate times are read.

Consider stationary mixtures p. Use natural logarithms and the [Gibbs reference](regional_action.md#the-gibbs-comparison) p★ₖ proportional to exp(−βωₖ), β>0, with the seven unwrapped frequencies in increasing order. Test all six independent transfers of weight from quiet to another mode. On each copy form **one** regional word from A's report. The question is whether the derivative of its Shannon entropy at p★ equals a positive constant times the derivative of its regional mean work, on every such transfer.

## A criterion for any deterministic grouping

Write Cₖ for one inner share and Lₖ for one leaf share in the [common-angle work](edge_work.md). Then ωₖ=2Cₖ+4Lₖ. With any fixed nonnegative spatial weights the target is Tₖ=uCₖ+vLₖ where u,v are the sums of the weights on the two inner and four leaf contacts respectively. Assume u+v>0. For **any** deterministic assignment of a regional word to the reported k or miss, equality holds exactly when

* v=2u,
* every mode has its own word and the miss is distinct,
* the gain multiplying T is 2ηβ/u.

This allows the miss to be merged when testing necessity. For sufficiency, retaining all labels gives ηβ times the change of mean frequency. A common gain across regions also requires their u values to agree.

To prove necessity, let P be the word probabilities at the reference. The coefficient of δpₖ in the entropy variation, up to a common constant, is −η ln P(word of k). Merging modes therefore requires equal T. For x=v/(u+v), ties among (1−x)Cₖ+xLₖ occur at just five distinct x values. Only one pair can tie at any x. The [interval test](test_mode_regions.py) uses the [2,048-bin enclosure](test_edge_work.py) for every pair, solves the linear crossing condition and checks the five brackets are disjoint.

At least five modes are singletons among the hits. Even if one shares its word with the miss, four remain pure. Their coefficients are ηβωₖ plus a constant. In every four-element subset some triple of points (ωₖ,Cₖ) has absolute affine determinant above .08 by the same enclosure. Substituting Tₖ=(v/4)ωₖ+(u−v/2)Cₖ forces v=2u. Now all targets differ. Merging a miss into any singleton lowers its coefficient strictly while leaving the others fixed. This proves the criterion.

## 2b · Apply the flat survey

Put each contact share at its midpoint in the [calibrated chart](guide_support.md). Take 1<R≤2b with b²=(1+1/√5)/2. Absorb πR into the gain. The normalized kernel at squared distance d² is (1−d²/R²)₊. The two contributing distances give

    ℓ = 1−1/(4R²),     n = [1−(5/4+1/√5)/R²]₊.

| Centre | Holders | u | v |
|---|---|---:|---:|
| A, E, F, G | AB, DE, BF, DG | n | ℓ+n |
| B, D | ABCF, CDEG | ℓ+n | 2ℓ |
| C | BCD | 2ℓ | 4n |

Since ℓ>n, each leaf and C fail the criterion at every allowed radius. B and D can individually pass when n=0. As a short control at R=5/4, each leaf sees ℓL alone. All seven L values differ by more than .003. The target falls on both transfers 3→4 and 5→6 while the frequencies rise. Even with a merged miss at least one of those transfers gives the wrong sign if all modes stay distinct.

## Why one random bit changes the test

An arbitrary stochastic channel can supply the requested slopes at a chosen radius. Let M have the seven holder lists as incidence rows, columns A…G. Its determinant is three. For the matrix T of target rows set D=M⁻¹T. On a hit k, choose a holder h uniformly and assign it one bit with probability of one

    1/4 + a [Dₕₖ − Σⱼ p★ⱼ Dₕⱼ].

Give every other holder a blank. On a miss assign everyone the miss symbol. For sufficiently small a>0 all probabilities are valid. At β=1, R=5/4 and a=1/2 they lie between .21 and .69. Each region reads its own subword of the same seven answers. In particular AB and BF are restrictions of ABCF.

The mass at each selected holder is η/7. Its bit has reference frequency 1/4, so its entropy derivative has factor ln 3. Summing over the region gives a common gain η a ln(3)/7 multiplying T on all normalized variations. The test builds all 15 possible words and differentiates their actual marginal laws. This construction works for arbitrary finite target rows because the bit probabilities **use the targets**. It supplies no evidence that these are physical regional records.

## One held transfer against any fixed processing

At C move probability from mode 2 to mode 1. The normalized target is

    2ℓ(C₁−C₂) + 4n(L₁−L₂).

It exceeds **+.144 at R=5/4** and is below **−.018 at R=3/2**. The unique zero lies between 1.46 and 1.48. The BCD holder list is unchanged. Any fixed processing of the same source report, including an arbitrary shared stochastic channel, has the same entropy slope at both radii. Even two independently positive gains cannot reverse its sign. Errors smaller than .018 in the respective normalized target units preserve the exclusion.

This is a conditional prediction for two independently calibrated radii, with one reference, the same release, interaction interpolation and fixed regional record. The guide alone does not establish two proper balls. If the physical register or its reference changes with radius, observers need an independent rule for that change. The allocation of phase to contacts, the conversion to stress and the identification of the material entropy in G2 remain hypotheses.

## Can timing at the rim mimic the two radii?

Yes for the sign alone. Use the same β=1 mixture on fresh copies **without extraction**. B, C and D record the [local ± signs](guide_entropy.md) at their respective [compatible stops](rim_clock.md). Keep the complete three-sign word. These follow-ups use the same contacts with new modal preparations. On transferring probability from mode 2 to 1 the entropy slopes are +.027774877 nats at (B9,C9,D6) and −.010369426 at (B10,C9,D7). Both signs occur with the same holder positions.

**Hold out two transfers from quiet, to modes 1 and 6.** Denote the corresponding entropy slopes by S₁ and S₆. The common-ramp work satisfies C₆>8C₁ and L₆>8L₁. Thus *any* nonzero nonnegative spatial weighting of these shares, fixed across the two transfers, predicts S₆>8S₁. It can change with radius. In contrast, on all 18 cuts

    S₁ > .0595,       0 < S₆ < .1556,       S₆/S₁ < 2.63.

Even independent errors below .035 nats per unit transfer in each inferred slope preserve the sign of S₆−8S₁. The bound holds for any lottery over cuts independent of the preparation, whether the cut is recorded separately or forgotten.

For the check, let Pₖ be the eight word frequencies on mode k. Use paired preparations with a small known increase and decrease of each weight at the expense of quiet, or compare the pure-mode frequencies on separate trials. At the Gibbs reference P★=Σ p★ₖ Pₖ, the exact derivative is −(Pₖ−P₀)·log P★. The [interval calculation](test_mode_regions.py) propagates the seven isolated spectral projectors through each cut. For an unreported lottery, each component of the pooled P★ lies between its extremes over the 18 cuts. Even allowing those eight ranges independently in the logarithm gives the stated bounds for every cut's difference vector and hence their mixture. With a recorded cut, average the separate slopes.

This excludes changing just the timing of this sign register to identify the proposed stress. It does not assign proper radii to the stops. A radius-dependent physical register would need independent calibration and a new held comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_mode_regions"
~~~
