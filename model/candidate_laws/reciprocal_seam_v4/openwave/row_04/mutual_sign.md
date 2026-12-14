# Can two copies expose an unread mark without a clean reference?

**Yes for the records below.** Compare two independent runs of the same challenged preparation. Use the [whole-guide exchange sign](../row_13/history_sign.md#what-the-observers-do), including every electric write. If each run must pass some checks, score

    Y = Pr(both pass) − 2 Pr(both pass and odd) = tr σ²,

where σ is the unnormalized passing output of one run. Without checks Y = 1 − 2 Pr(odd). Independence includes the choice of marks and any random inputs. A shared random draw can make two individually mixed outputs always agree.

[Reproducible checks](test_mutual_sign.py) · [Charged launch records](partner_kick.json) · [Mobile split records](../row_13/singlet_cuts.json)

## One bit on the charged pair

Repeat the [eight impulses](partner_kick.md) from 4174 to 175 on the Level 4 guide. Both runs get all 61 binary proximity checks from release through continuing count 60. With no extra mark, each surviving branch is pure and **Y > .877**. At any check leave one extra unread bit of whether the lower is on the 4925 side, including 4925. **Y falls below .493**, even allowing later collisions and checks.

On separate copies at each count measure the two half-path probabilities L and R jointly with passing so far. Use the actual addresses before any calendar conversion. Across 488 comparisons L²+R² < .493 even adding .0001 to each probability. An outside mark perfectly distinguishing these alternatives leaves two orthogonal blocks whose squared traces sum to this bound. Each block's purity contribution is at most its squared trace. The remaining all-pass map T is contractive, so ‖TρT†‖₂ ≤ ‖ρ‖₂ in Hilbert–Schmidt norm. Convexity of squared norm covers a classical choice of the mark time, with the calibrated half probabilities at each chosen stop. This also catches a full cell record.

## A split bit on the mobile nine

Use the [ten holders, four offsets and any singlet cut S](../row_13/band_cost.md) of the Level 202 mobile N or P release. At **any** chosen later count measure only the mutual odd rate. Compare with the mutual rate at release on other copies. Free visits leave it unchanged. A single unread binary projection onto S or its complement raises it by **more than .1055** for every fixed two-line input, including mixtures.

Indeed the split effect on the transported two-line space has eigenvalues tᵢ in [.333,.362] on N and [.303,.408] on P. In this basis the two projected blocks together have purity

    Σᵢⱼ |ρᵢⱼ|² [tᵢtⱼ + (1−tᵢ)(1−tⱼ)].

The bracket is at most .303²+.697². Initial purity is at least 1/2. This again covers an unknown classical time chosen independently of the input. The bound uses a projection preserving alternatives within each answer. It does not assume an instrument can identify the low lines by individual positions.

## What could any separate memory guess?

At a specified stop measure the yes probability p on matched fresh trials, conditional on the prefix passing. Let G be a separate memory's success probability for predicting that answer. Assume no subsequent feedback or resetting. Sorting the normalized guide ρ by the memory's guesses gives two positive summands. In each, the squared norm of the off-diagonal block between yes and no is at most the product of its correct and incorrect masses by positivity. Sum the norms and apply Cauchy. Hence

    Y ≤ tr ρ² ≤ p² + (1−p)² + 2G(1−G).

For the lower's half, |p−.5| < .004. Thus Y > .877 forces G < .75, or G < .752 allowing .001 error per final rate. For the nine with p ≤ .408 and terminal odd rate at most .001, the advantage over always guessing no is below .001/(1−2p) ≤ .00544. This last precision test works on pure launches. The baseline comparison above also works on mixed launches.

## What agreement misses

A common pure replacement can give the same mutual sign as the intended pure output. Even a definite split would do this. For a specified earlier stop followed by free motion, add the sharp split frequency on matched trials. Any mixture of definite answers then has Y ≤ p²+(1−p)². On the free charged guide the analogous joint cell histogram of the challenged copies at that stop suffices. For Bᵢⱼ = √pᵢⱼ a mixture of Schmidt rank at most two has Y ≤ 2‖B‖². Indeed for each product vector the expectation of ρ is at most ‖B‖² by block Cauchy as in the [impulse proof](partner_kick.md). Sum amplitudes in a two-term Schmidt decomposition and average over the mixture. The reported histograms give Y < .590 for that rival versus one for the free launch. These fixed-stop tests do not replace the clean reference against arbitrary replacements at unknown times. If observers could instead measure each earlier histogram on the **terminal** output by undoing the subsequent free visits, the largest of those bounds would cover unknown times. For 04 expand terminal purity as the mean of terminal expectations on the proposed pure components. Pull each expectation back to its component's proposed replacement time and use the rank bound there. For 13 bound each expectation by max(p,1−p) at that time. This extra inverse instrument is not part of the replay.

Both comparisons are simulated follow-ups to release `20261203-electric-seams-v1`. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6` for the charged pair and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` for the mobile nine.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mutual_sign"
~~~
