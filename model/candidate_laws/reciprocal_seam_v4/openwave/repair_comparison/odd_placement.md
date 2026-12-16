# Does a fair placement survive one more visit?

**A terminal projective exchange sign makes the immediate placement fair. Put that same sign between two positive blocks of charged release and the final placement favours the starting end.** Forgetting the sign leaves the bias.

Use the [same fresh single beside a vacancy](fair_release.md) on observers 0 and 16, reciprocal integer bias E and positive blocks of matched local visits. These are calculated follow-ups. The [completed primary repair](../../FOUNDATIONS.md#seams) still leaves every odd order alone. The sign instrument and resumption after a reading are supplied. Double–single orders cannot enter this release.

## 2a · When the observers ask

Let S exchange both stocks with their electric write. Take g, d, w and the transfer probability pₙ from the [single-link calculation](fair_release.md#1-and-2a--a-direct-check). Set aₙ = 2d pₙ/g. After n visits, project onto sign σ = ±1 of S. Its probability is (1+σaₙ)/2. Immediate placement is fair [even given σ](README.md#2a--a-local-test-even-with-coherent-spectators). After m further visits the chance of finding the unit opposite its start is

    given σ      (1 − σaₘ)/2
    averaged     (1 − aₙaₘ)/2.

The same real symmetric two-order generator takes the sharp input to the sign or the sign back to the sharp input with equal probability. This proves the first line by complementation. For charged odd orders d is nonzero and sin(nw) never vanishes at a positive integer n, so the second line is strictly below ½ for n,m positive. With further unread sign measurements multiply aₙaₘ by one factor 1−2(d/w)² sin²(kw) per intervening k-visit block, using the [sign flip probability](ties.md#2a--one-supplied-sign-instrument). For |d| < g all factors are positive. No finite fixed sequence of strictly interior signs, or independent lottery over them, then suffices.

For a lower on the right and E=0, n=m=2 gives .49440265. Errors below .0027 per probability separate this from immediate fairness. The unread instrument changes the mean active price by d(1−2pₙ), here −.04143238 radians per visit. It preserves the mean swap sign and resets the electric mean to the midpoint.

**Instrument control.** A balanced eraser with operations (I±iS)/2 gives the same unread channel, but each port is fair and immediate swapped placement given its port is ½ ± g sin(2nw)/(2w). For an upper after one visit the two answers are certain and opposite. This is the single-swap version of the [ordered comparison](../../SPEC.md#switching-contacts), also obtained on a sharp input if the earlier A swap in BA fixes that input. The latter simplification need not persist after release. A terminal port frequency alone specifies no subsequent placement. Both examples require the stated output operations.

## 1 · Even one adaptive sign has a limit

Allow one projective sign after n positive visits, followed by m₊ or m₋ positive visits according to the sign. Decide acceptance from the sign and final order. No other readings or random choices. Even allowing the schedule and rule to depend on E, no bounded horizon gives nonempty exactly fair acceptance at **every** integer bias for fixed nonzero j.

As in the [sharp-order obstruction](fair_release.md#why-a-fixed-horizon-cannot-make-this-exact), take unbounded E with w modulo π approaching a generic angle t, and retain one fixed rule on a subsequence. Write bᵢ = sin²(i t) for integer length i, so aᵢ/(2dg/w²) tends to bᵢ. Each of the four joint probabilities approaches ¼. Equal accepted counts for each final order are necessary. If one of each is accepted with the same sign, their imbalance is strict. For opposite signs equality to first order requires 2bₙ+bₘ−bₗ=0 for the two continuation lengths in some order. This trigonometric polynomial has mean one, so avoid its zeros. If all four are accepted, first order requires sin²(m₊ t) = sin²(m₋ t). For distinct lengths again avoid the zeros. Equal lengths fail by the averaged formula. Only finitely many angles must be avoided for any bounded horizon.

This leaves fixed-bias tuning, more general instruments and [unbounded repeat controllers](fair_release.md) outside the exclusion. No sign analyser is selected by the primary service.

[Native two-order checks](test_odd_placement.py) · Run from RER with `.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.repair_comparison.test_odd_placement`.
