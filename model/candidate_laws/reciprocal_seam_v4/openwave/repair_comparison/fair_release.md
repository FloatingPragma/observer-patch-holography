# Can two readers wait for a fair placement?

**The ordinary service fails [FT-SEAM](../../../../../model/evaluation/EVIDENCE.md#ft-seam).** All twenty odd inputs stay put. Even averaging the release over arbitrarily many stop counts leaves a charged bias. A supplied controller can instead place the extra unit fairly on the same seam using only repeated endpoint readings. Its exact guarantee needs a potentially unbounded number of comparisons.

[Calculation](fair_release.py) · [Receipt](fair_release.json) · [Independent checks](test_fair_release.py) · [Single stop](ties.md) · [Earlier collar controller](coin.md)

## 1 and 2a · A direct check

Observers 0 and 16 use their mutually enrolled Level 1 link, priority 25. The receipt verifies the deposited wiring for `20261203-electric-seams-v1`, seed 2026120113, and gives both archive and manifest pins. Use **fresh** sharp single–vacancy orders on that isolated link. Hold the exterior fixed within each trial, park the field step and compare the two occupancy answers and opposite electric readings at matched local counts. Ten labelled odd orders admit this [release](../../SPEC.md#the-local-comparison). The ten double–single orders do not.

With outward integer flux E, right charge minus left j in thirds, g = π/4, d = j(2E+j)/216 and w² = g²+d², the swap probability after n uninterrupted visits is

    p_n = (g/w)² sin²(nw).

On separate copies average the terminal answers for n = 1,…,N. The limit is g²/(2w²), with absolute remainder at most g²/(2N w² |sin w|) by the geometric sum. Here sin w never vanishes, since w = kπ would give d² = (k²−1/16)π² rational for integer k. Every charged odd order has nonzero d. At E=0 a colour gives .4999826273 and a lower gives .4985967109. Even choosing a different distribution of stops cannot help when |d|>g. At j=1, E=85 every p_n is below .497. This last control uses the isolated integer parameter, with compensating exterior supplied. It makes no claim about available whole-sphere stocks.

**Short discrimination.** At E=0 with a lower, two uninterrupted visits give .99718856 versus .49999982 if the order is read sharply between visits. Absolute errors below .24 separate them. For neutral upper 4 the two rates are 1 and ½. A fair-looking average can conceal very different shared records.

## 2a · An unbiased placement without another coin

Supply a sharp order reading after each one-visit release and immediate re-entry in that observed order, with the actual reciprocal link. On a flip, E becomes E+j and j becomes −j, reversing d. Thus the successive flip indicators are independent with the same unknown probability p = p₁ in (0,½]. No outside random bit or whole exchange is required.

1. Take the indicators in disjoint pairs. Repeat on 00 or 11. Both leave the original order.
2. Stop immediately on 10. On 01 continue until the next flip, then stop.

The first unlike pair is equally likely to be 10 or 01, even given its pair number, the input and E. Both have moved the unit. The extra flip for 01 restores the original order. Thus the actual endpoint is fair, covariant under reversing the readers, and the mean electric increment in generator units is d. A sharp reading removes exchange coherence. The cost of monitoring and re-entry needs its own account.

Put r=1−p, q=p²+r². The expected visit count is 1/(pr)+1/(2p). At 2m visits the probabilities still searching and still awaiting return are q^m and pr Σₖ₌₁…ₘ q^(k−1) r^(2m−2k). Together these give (q^m−r^(2m+1))/p. At E=0 the timeout probability is below 10⁻⁶ after 42 visits for every allowed label. Keep timeouts as distinct records. **Conditioning on completion at a deadline can bias the answer.** A stop at two visits always means the unit moved.

## Why a fixed horizon cannot make this exact

Take a bounded deterministic decision tree on the same isolated charged pair. After positive integer blocks of uninterrupted contacts the readers may stop, reject, or resume from the observed sharp order. Require nonempty acceptance and exactly fair **terminal placement** at every integer E. The following excludes even heralding in this class.

Let E grow through integers with w modulo π approaching a point avoiding all zeros of sin(nw) for the finitely many block lengths. Such a subsequence exists because w differs from |d| by a vanishing amount and the step |j|/108 of |d| is irrational in units of π. Even if E selects the tree, a bounded visit horizon allows only finitely many such trees, so retain a constant one on a subsequence. Each accepted path with k recorded flips has probability asymptotic to a positive constant times w^(−2k). Stays tend to certainty. For each terminal order the smallest k dominates its sum. One order needs even k and the other odd k. The two positive sums cannot agree.

This obstruction concerns universal calibration over integer bias, not a single chosen E. The registered comparison has no in-flight order measurement and supplies only a finite record horizon. Repeated sharp re-entry and adaptive stopping are additional apparatus. They leave the [completed primary comparison](../../FOUNDATIONS.md#seams), its protected journals and the counterexample intact.
