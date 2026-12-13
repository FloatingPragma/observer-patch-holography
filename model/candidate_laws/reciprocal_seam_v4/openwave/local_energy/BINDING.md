# Can terminal loads reveal electric binding after one sweep?

**Even with a freely moving aperture, early compactness is almost insensitive to electric work on this path.** Allow any nine of the ten occupied sites to count, with arbitrary changes of partner and no sign test. For a uniformly drawn compact starting location, nine fit inside ten consecutive sites with probability between .952601 and .953647 after one sweep. Removing the electric term gives .952602. A report above 94% on that test therefore has little power to identify the role of the electric term.

For **any individual start**, the probability of **any event based only on the terminal load pattern** differs from the price-removed comparison by less than .005621 for the ten and .001875 for the quartet. This includes selecting the best interval *after* seeing all loads. The statement compares the two processes on one preparation per trial. Repeated high-precision measurements can still distinguish small differences. The control retains exchange and can have correlations of its own.

[Registered rule](../../SPEC.md) · [Earlier twelve-site test](../../research/common_source/README.md#2-can-the-whole-group-move-together) · [Calculation](binding.py) · [Records](binding.json) · [Independent checks](test_binding.py)

## What the observers compare

Enroll the [verified path](../../research/tie_code/path.py) with 457 owners, from 1557807087 through 1557806862. Start at any specified consecutive four or ten sites with vacancies elsewhere. The quartet has three colours and one lower. The ten have six colours, two uppers and two lowers. Both inventories have total charge zero. Allow arbitrary coherent internal orders or mixtures within each launch, with their balanced link readings, zero exterior and face action parked. No companion location, charge class, sign or individual membership enters the detector. This covers the signed ten and the unmarked strict source placed on this path. It excludes coherent superpositions of different initial occupancy patterns.

Use the enrolled priorities and each owner's matched records, including waits. Each bond is visited once in the first seven layers. At that stop each owner reports only whether its load is one. Resolve a vacancy separately from a neutral upper as in the [direct load comparison](NEUTRAL.md). Combine the terminal reports in path order. The recorded width is the smallest number of consecutive owners containing the requested number of singles. Hops here are a path ruler. The setup supplies the count alignment and terminal readout.

| Required occupants | Window | Mean pass interval | Electric term removed | Largest pass ceiling over starts |
|---|---:|---:|---:|---:|
| All four | 4 | .254967–.255993 | .254990 | .501 |
| All four | 5 | .628376–.629633 | .628390 | .782125 |
| All ten | 10 | .251116–.254126 | .251116 | .503 |
| Any nine of ten | 9 | .625558–.629297 | .625558 | 1 |
| Any nine of ten | 10 | .952601–.953647 | .952602 | 1 |

Average uniformly over the 454 quartet starts or 448 ten-site starts, a supplied sampling rule. Intervals are rounded outward. Some starts permit a perfect nine-site score. No uniform exclusion for that test follows. As a sensitivity control, start half the stocks on each side of twenty vacancies. Even after both fronts advance seven hops the apertures in the table cannot span both groups. All pass probabilities are zero. Holding the compact inputs fixed instead gives one throughout.

## Why intermediate measurements are unnecessary

Across each cut the number of occupied sites on the left changes only when that bond acts. Given the initial pattern, its terminal change fixes whether a vacancy crossed, and in which direction. Thus the terminal pattern determines every earlier load pattern by replay in contact order. Two histories with different load changes cannot interfere in one such record. Internal alternatives with the same loads must still be combined coherently. This argument breaks on a second sweep because a bond can then undo its first change.

At a vacancy contact within one load history the outgoing and retained alternatives differ in load. Exchanging two distinct internal inputs maps them to orthogonal outputs including their fluxes. The conditional crossing rate is therefore a weighted average of the [two-site rates](../../research/common_source/price.py). Write f for the field before the move, f′ afterwards and g = π/4. In thirds the total positive charge bounds both fields by 3 or 6 in magnitude. Their difference is a single charge up to sign. Thus

    d = (f′² − f²)/216,    w² = g² + d²,    p = (g sin(w)/w)²
    quartet    |d| ≤ 9/216,     .499 ≤ p ≤ .5
    ten        |d| ≤ 27/216,    .497 ≤ p ≤ .5.

Indeed sin(w)/w is decreasing here. Its integral form ∫₀¹ cos(tw) dt changes by at most d²/6 from its value at g, since the absolute derivative with respect to w² of the integrand is at most t²/2. Squaring the amplitude bound gives p ≥ 1/2 − √2 g d²/6. The records check both directions of every bounding field pair. The changed control deletes the electric term, retains the same swaps, writes and schedule, and gives exactly one half at each vacancy encounter.

Build the finite binary tree of load changes. Equal loads create no branch. For each aperture event start with its indicator at the leaves. At each earlier vacancy encounter take the minimum and maximum of the two conditional predictions at the endpoints of the allowed rate interval. This enlarges the physically realizable choices, so the resulting bounds hold even for entangled internal inputs. The middle row of each numerical triple is the fair control. No rate is fitted to a pass fraction.

## A bound for every terminal load event

Let r be the likelihood ratio of a branch under an allowed process relative to the fair control. At a leaf use D(r) = max(0, r − 1). Its fair expectation is the total variation distance. At a binary node use

    D(r) = max over p of [D_stay(2(1−p)r) + D_move(2pr)] / 2.

The two terms allow each subtree its own future choices. The leaf is convex. Inductively the expression is convex in p at fixed r, so the two endpoints suffice. Maximizing over them preserves convexity in r. The [exact rational recursion](binding.py) at r = 1 gives the ceilings above, maximized across all launch locations. A direct six-holder coherent evolution and an exhaustive small event tree test both check the reduction.

A narrow aperture can reject even the quartet in one sweep. A slightly wider aperture can retain nine of ten even with the electric price removed. The [private-answer proof](../row_04/SCOPE.md) concerns a different comparison. Neither these widths nor a retained sign establish three tagged constituents below an independently measured separation threshold, a moving charge profile or a common rest-energy scale. Charge-sensitive measurements, later sweeps and different initial supports remain open. No row grade changes.

## Replay

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies contacts and priorities. These are new simulated preparations. From RER, omit `--mounted` for deposited receipts.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.local_energy.binding --mounted
    .venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/local_energy/test_binding.py
