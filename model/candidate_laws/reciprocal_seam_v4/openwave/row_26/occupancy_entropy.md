# Can the position register supply the regional entropy?

**One bit suffices to reject one source assignment.** Moving probability from quiet to mode 3 increases the sweep frequency but decreases the entropy of seeing the mark inside BCD. Keeping the exact position gives the same contradiction. The sign survives every compatible rim appointment, every decreasing mixture of the seven modes and every nonconstant deterministic grouping of the four outcomes.

[Interval checks and chronological replay](test_occupancy_entropy.py) · [Guide and clocks](rim_clock.md) · [Different sign detector](mode_regions.md) · [Whole-guide response](branch_meter.md)

## 2a · What the holders record

Use the [seven holders](seven_flow.md) on release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive supplies the contacts. These are calculated follow-ups with one colour 2 among six 1s, fixed exterior at G and steady preparations at write five. Each holder counts continuing local writes including waits. On separate copies the [six readings at eight](guide_balance.md#a-short-measurement-for-steady-mixtures) recover the mode weights in increasing order of relative sweep frequency.

On each trial B, C and D each answer whether they see colour 2. At C9 choose B9…11 and D6…8. At C10 choose B9…11 and D10…12. The four possible joint answers are B, C, D and outside. Count every trial. Compare the entropy of this word with that of just inside or outside. Keep the preparation label out of the word.

Each steady mode repeats after a sweep. Cutting any one edge divides the tree in two. The total mark probability on either side changes only at that edge, visited once per sweep. Its net change vanishes, so the transfer there is zero. Thus every individual sighting probability is constant. The three appointments form a [causal cut](rim_clock.md), so no two can report the one mark. The check also applies each projection in order and continues every branch, including misses. All 18 cuts give the same four probabilities. A preparation-independent lottery over cuts preserves the derivatives whether the timing label is kept or forgotten.

| Preparation | B | C | D | Outside |
|---|---:|---:|---:|---:|
| Quiet | 1/7 | 1/7 | 1/7 | 4/7 |
| Mode 3 | .044482 | .007832 | .044482 | .903205 |
| Mode 6 | .276223 | .238361 | .276223 | .209194 |
| Gibbs, β=1 | .104689 | .107970 | .104689 | .682652 |

## Why grouping cannot reverse the sign

Write nᵢₖ for a sighting at i in mode k and pᵢ for its reference probability. For each i in BCD the interval check gives

    Σₖ₌₀…ⱼ (nᵢₖ − 1/7) < −.011     for j=1,…,5.

The sum is zero for j=0 by uniform quiet and for j=6 by completeness. Weighting these partial sums by successive differences of nonincreasing mode probabilities gives pᵢ−1/7 ≤ 0. This includes every Gibbs mixture proportional to exp(−βωₖ) with β>0. Assume a full-support reference for two-sided variations.

Transfer unit probability infinitesimally from quiet to mode 3. Each inside change dᵢ=nᵢ₃−1/7 is below −.098 and their sum is below .097−3/7. With pₒ the outside rate, the four-outcome entropy slope is

    Σᵢ dᵢ ln(pₒ/pᵢ) ≤ ln(4) Σᵢ dᵢ < −.459 nats.

The binary slope uses ln[pₒ/(1−pₒ)] ≥ ln(4/3) and is below −.095. Use the same grouping on every unannounced cut. In any nonconstant deterministic grouping, the class containing outside has probability at least 4/7. Every other class loses probability and has mass at most 3/7. The derivative is therefore negative. For transfer to mode 6 every inside change exceeds .095, reversing every sign. Even the smallest absolute slope in either direction exceeds .027. To check just the signs directly one needs only pₒ>1/2 and the three individual differences. Read outside directly as the frequency of the joint absence word. Absolute error below .045 per measured probability preserves these inequalities, with exact preparations and appointments.

At β=1 the binary and four-outcome slopes are −.254136 and −.617912 toward mode 3, +.277467 and +.676240 toward mode 6. Varying the weight by ±1/128 around the reference gives the same respective signs and over .0039 nats separation between endpoints. These finite controls are distinct from the derivatives.

## 2b · What this excludes

Suppose the chosen word is the bulk entropy register of a fixed proper region. Test the [leading G2 contraction](guide_support.md#2b--what-is-being-tested-about-energy) with any fixed nonnegative kernel and positive calibration, and a source linear in the mode weights with nonnegative relative profiles and quiet zero everywhere. Toward mode 3 the prediction is nonnegative, even if all its weight lies outside. The measured negative derivative rules out this combination whenever the total uncertainty and omitted terms are smaller than the stated margin. No length or conversion fit enters this sign test.

The observations alone do not select the material register, identify the region as a proper ball or turn relative frequency into gravitational stress. Signed stress, a changing subtraction or extra boundary reports require separate checks.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_occupancy_entropy"
~~~
