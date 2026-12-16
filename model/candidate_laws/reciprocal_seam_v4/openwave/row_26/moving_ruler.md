# How much ruler drift reverses all six displacements?

**About 0.171% of a nominal link, accumulated along the guide, suffices on the printed rates.** One independently checked span can exclude that explanation under a specified link tolerance. These are alternative calibrations of the [same six raw position laws](wide_push.md), with no change to the dynamics and no measured ruler drift.

[Calculation](moving_ruler.py) · [Receipt](moving_ruler.json) · [Tail-sum check](test_moving_ruler.py)

## 2b · A common ruler is a physical condition

Use the [Level 4 follow-up](wide_push.json), seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. On each phase and separation the 200 holders count five continuing writes per sweep. Keep the raw lower-letter reports before any alignment. Fix blank positions at \(j/199\). Assign the live positions \(j/199-z_j\), with a single profile for all six live runs. Keep \(z_0=0\) and \(z_j=0\) from 105 onwards. Both rulers are increasing with length one and give at least 1% to links 64…80. The lower starts at or above 107 and after one sweep remains at or above 105. Thus the two exact initial zero contrasts survive.

At 44 let p and q be the live and blank frequencies and \(D=\sum j(p_j-q_j)/199\). The new difference is \(D-\sum p_jz_j\). Two independently sharp infima for reversing **all six** signs follow. In each row take the maximum over the six preparations.

| Mismatch being limited | Infimum | Value |
|---|---|---:|
| Largest position difference | \(\max \frac{D}{\sum p_j}\) | .000292684221 |
| Largest link-length difference | \(\max \frac{D}{\sum p_j\min(j,105-j)}\) | .000008575019 |

The denominators sum over 1…104. For a position limit a, every displacement there is at most a. For a link limit e, walking from either fixed end bounds each displacement by \(e\min(j,105-j)\). Both envelopes are attained simultaneously at every site for the respective limits. The minus preparation at 22 cells fixes each infimum. Equality gives one zero contrast. Choosing a=.0003 or e=.000009 gives six strictly negative differences, all below −.000003. The position choice even preserves every link length on 64…80. The infima use exact arithmetic on the printed probabilities.

## A held comparison

Suppose e≤.000009. On separate matched copies compare the length from **4174 to 2646** (slots 0 to 64) independently of the moving letter, in units of the full span 4174 to 175. Require the live and blank answers to differ by at most .000005 including error. Neither reversing example passes. For every remaining profile,

    zⱼ ≤ min(e j, e(105−j), .000005 + e |j−64|)    on 1…104.

The worst corrected difference exceeds **.00000288** on each preparation. All these control envelopes give increasing unit rulers. Summing each arm's tail probabilities with its own link lengths therefore costs at most .000002 for simultaneous errors of .000001 per tail **per arm**. This preserves both the reversals and the held positive result.

The held range, blank calibration and link tolerance are supplied conditions. The position counts alone cannot certify them. Changing the final sign removes the three-stop argument against concavity on a common increasing clock. It establishes neither concavity over the full flight nor an inward gravitational force. These are signed positions in path order, with no independently stationary source or gravity scale inferred.

## Would the first echo bins supply the held range?

On the [five-write contact clock](priority_echo.md) take the first forward write as 1. With a far herald the earliest return across L links is at 1+5L. Defining the range by that **exact** elapsed count gives 320/995 for the held span on both arms. Here is a different hypothesis. Suppose each positive integer records a bin of an underlying prompt additive round-trip duration τ. Use only first home bins, with no extra timing of the far herald.

* **Centred bins.** For elapsed bin floor(½+τ), use 995 times the difference of positions. Keep the uniform blank and take the reversing live tent at e=.000009. Every interval changes by at most 995 × 52e = .46566 count. All 19,900 positive bins remain 5L. The live span to 64 takes 319.632845 against 320 with identical total 995. Its normalized change is −.000369.
* **Round up from a fixed clock edge.** If blank linearity is also unknown, give each link 4.999 counts, shortening links 0…51 on live and 53…104 on blank by .0089 each. Both totals are 994.3382. Each interval falls short of 5L by at most .6618 count. Every ceiling bin therefore agrees with a common uniform ruler of the same total. The two spans take 319.4732 and 319.8381, a normalized difference below −.00036. Both rulers agree from 105 onwards. Link differences stay below .000009 in normalized units and every displacement at 44 is below −.0000059.

Thus even all pairwise first home bins do not fix the span to .000005 under these continuous interpretations. The examples posit no waiting time. Neither supplies evidence for an additional clock between registered writes. A [resolution test](phase_budget.md) bounds the extra information needed under prompt additivity.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.moving_ruler` from the repository root.
