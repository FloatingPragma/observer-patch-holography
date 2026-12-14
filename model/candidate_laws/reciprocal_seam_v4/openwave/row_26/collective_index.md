# How much does the choice of centre matter for a group?

**The lookup covers all 139,530 groups of three to eight linked repairs and all 885,430 member homes.** Choosing another member as the hypothetical centre can change the available clock bound by a factor of six, or lose it altogether. The records establish no gravitational mass for any group.

[Lookup](collective_index.py) · [Results](collective_index.json) · [Offline data](collective_dates.bin) · [Tests](test_collective_index.py) · [Group catalogue](https://ldc.floatingpragma.ai/v4/catalogue.html#collective)

## What the observer received

Use the [primary v4 run](../slice202/CATALOGUE.md), Level 202 radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Observer 0 at native offset 1597151118 has a certified prefix through T = 13,952. D dates the first receipt of a member's initial report on that observer's own clock. It gives no date of a repair, no lifetime and no observation of a travelling group.

The [Collider directory](https://ldc.floatingpragma.ai/LSS/data/reciprocal_seam_v4/collective.json) partitions these 442,715 strict repairs by enrolled quiet bridges. A group id is three times its smallest native home offset plus that home's strict slot. This anchor is an address convention. Connection alone establishes neither binding nor a preferred centre. Keep the 23 open groups flagged. They may extend beyond the survey. These groups share repairs with earlier catalogue views and cannot be added to those counts.

## Separate hypotheses at each home

For each member X separately, apply the [clock proof](catalogue_clock.md#clock-and-spatial-assumptions) with C = observer 0. Assume stationary clocks with equal proper units per entry, and exact optical accessibility for the dependencies and misses. For 0 < D < T the comparisons on entries j from zero to T−D give

    D−1 < optical distance + epoch difference + (α−1)j ≤ D,
    α = N(C)/N(X) < U(D) = 1 + 1/(T−D).

The epoch is eliminated. For any larger α the two extreme j cannot both fit. This gives an upper limit on a hypothetical lapse ratio. No positive lower limit on a gravitational effect follows.

| Choice of X | Total | No report | Only final tick | Lapse ceiling | Also 2D ≤ T |
|---|---:|---:|---:|---:|---:|
| Directory anchor | 139,530 | 3,449 | 19 | 136,062 | 33,997 |
| Each member independently | 885,430 | 21,843 | 101 | 863,486 | 215,746 |

The lookup also gives [two conditional geometric limits](gravity_index.md#two-conditional-bounds). Each additionally requires X as the centre of a static spherical source with a surveyed rim, monotone lapse, nonnegative enclosed geometric mass, a common optical geometry and a vacuum exterior with zero cosmological term. One option puts C at least two rim radii away. Its mass length bound also uses 2D ≤ T. The other needs a particular enrolled neighbour on or outside the rim. A bridge to another member establishes no such placement. Neither interpretation supplies a measured size, a stress correction or a [blank for weighing](weigh.md).

## Sensitivity to changing X

* In 136,036 groups **every** member gives a clock ceiling. In 54 only some do, including 28 whose directory anchor gives none. In 3,440 no member does. Of the 23 open groups, eight have some usable members and fifteen have none.
* In 33,984 groups every member satisfies the extra timing condition for the first mass length test. In 31 more only some do.
* Where all members give a ceiling, compare the largest and smallest **allowances above one**. Their ratio is (T−D_min)/(T−D_max). It stays within 1% of one in 129,170 groups and reaches at least two in 66. A connected group of k repairs has 2k homes. Each enrolled step changes a reported D by at most one. Thus D_max−D_min ≤ 2k−1, yet a small remaining prefix can magnify this difference.

For group 5708243354 the anchor 1902747784 gives D = 13,946 and U = 7/6. Member 1902747829 gives D = 13,951 and U = 2. Their excess allowances differ by a factor of six, the largest over fully covered groups. Group 11031218718 is closed but its anchor is unheard. Four of its six members still give limits. Never combine these alternative origins into a stronger limit, average them, or infer that either member has the larger physical mass.

## Reproduce or look up one member

The pinned collective.json SHA-256 is `e048af98dd2c6a7c78dd24956ee67547c4366ae9d2cef8554b99d2bfc7afcabc`. Topology and pattern numbers belong to this build. The builder checks every forward and reverse page digest. Archive rows increase with native offset. Sorting all listed member rows therefore aligns them with the reverse directory. The checks require distinct rows and offsets, exact agreement of every reverse group position and anchor, the canonical example for each of 154 topologies, and the one-step bound on every strict contact and bridge. For that last check alone clip an unheard date to T+1. The [central projection](gravity_index.py) uses the full journal and material keys. Its digest and the offline table digest are in the results.

From the repository root the first three commands use only the committed files. The last uses the pinned Collider directory including its collective subdirectory and the mounted source, or add `--dates` with the authenticated raw central uint16 projection. Use a new output path.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.collective_index" --group 5708243354
python -B -m "$p.collective_index" --home 1902747829
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_collective_index"
python -B -m "$p.collective_index" --catalogue "$DIRECTORY" --output "$OUTPUT"
~~~

The binary starts with ASCII RGC1 and little-endian uint32 version 1, group count and home count. Group rows in directory order contain uint64 id, uint16 topology and pattern, uint8 repair count and flags. Then come twice as many homes per group as repairs, in canonical order, each a uint32 native offset and uint16 D. Date 65535 means unheard. All integers are little-endian with no padding. Flag 1 marks a contact leaving the core, 2 a quiet contact reaching a strict contact with one reporting end, 4 an abstention towards another strict contact, 8 all members single complete footprints. Either of the first two bits marks an open group.
