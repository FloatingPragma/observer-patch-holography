# How far above its lowest mode is a group of repairs?

**Ask only the homes that began with a lower whether they have a lower again.** The probability of all yes answers after one sweep gives a sharp lower bound on the mean excitation above the lowest mode. On all 134,809 closed trees of three to eight repairs this bound exceeds **.959 radians per sweep** for each of two supplied field settings. It remains unchanged when every neutral upper is replaced with a vacancy. A bodily rest price is still undetermined.

[Look up a group](group_return.py) · [Results](group_return.json) · [Direct evolution](test_group_return.py) · [Interval verification](test_return_intervals.py) · [Two repairs](pair_return.md) · [Neutral controls](neutral_control.md)

## What is compared

Use [the indexed homes](collective_index.md) of the [Collider groups](https://ldc.floatingpragma.ai/v4/catalogue.html#collective) on Level 202, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The records identify the contacts, the strict writes and the labels. The following predictions concern fresh simulated copies. The experiment supplies isolation, a sharp launch in the same labels, absolute field, fixed exterior, continuing matched counts and the [repeated priority schedule](../../SPEC.md#which-clock-and-which-order). One sweep visits each retained edge once. Sweeps of different trees need not have equal durations.

Each repair leaves one lower L and one neutral upper U. Use [the strict-pair calibration](../rest_reference/formation_cost.md) with incoming f = 0 or −1, oriented from former double to former vacancy. The launch reading is f on LU and f+3 on UL. On a quiet bridge use f from L to U when unlike, canonical order otherwise. The experiment holds these settings fixed within a panel. Compare all strict links alone to the same releases with the connecting bridges active. Waits for parked contacts can be retained. Count every attempt, without reading any position during flight.

* On 103,742 of 134,809 closed trees, the bridges lower the probability of recovering the original charge placement. On the other 31,067 the first return cannot see the bridges. [Counting the lowers on each original repair](member_correlation.md) detects correlations on 30,500 more. The remaining 567 give independent readings at this stop. A classical exchange model has the same probabilities on the first sweep, so these comparisons alone do not establish binding or coherence.
* A further 23 observed trees have an open boundary. Test only the isolated reported fragment. Of 4,698 groups with rings, test **every** spanning tree that retains all strict repairs. For 3,539 the cut changes the result. The lookup reports the two extrema. V4 has no registered full release for a ring.
* For [group 4085446856](https://ldc.floatingpragma.ai/v4/?replay=collective&group=4085446856) all quiet contacts start alike. At f=0 the return probability is .12522658, giving a mean excess at least .95904. A tree with five unlike contacts would give .03134447 and at least 1.25400. Comparing these lower bounds cannot order two actual energies.

## Why every order gives this first return

Exactly one lower per repair exhausts the initial lower count. All yes answers therefore give the entire placement. Cut any tree edge. A transfer between unlike labels on its one visit changes the lower count on each side irreversibly for that sweep. No such path can return. On the remaining path every visit sees the initial labels. An equal pair stays fixed. For an unlike pair, the magnitude of the half difference in electric price is |2f+3|/72 on either launch. The [registered exponential](../../SPEC.md#the-local-comparison) gives, with g=π/4,

    h² = g² + ((2f+3)/72)²,     r = 1 − (g sin h / h)²,
    P(all yes) = rⁿ,     n = number of repairs + number of unlike retained bridges.

Idle electric phases disappear from its squared magnitude. This holds for every priority order, so no service rank has been used as elapsed time. On a six-home control the two-sweep return changes from .011410 to .037239 when the visit order changes. The first-return identity does not extend by taking powers.

## Optimal inference using only this probability

Let the repeat be unitary on a fixed sector. For **any** time-independent generator of the repeat, subtract its minimum and call the result H in radians per sweep. The accepted space contains the launch. The magnitude of its return amplitude is at most √P. No phase reference or choice of whole turns is needed. This sharpens the [single-stop bound](../row_02/launch_floor.md#a-lower-bound-from-one-ordinary-location-question).

For 2.332 ≤ x < π put

    a = (sin x − x cos x)/(1−cos x),    b = x sin x/(1−cos x) − 1.
    F(t) = t − a(1−cos t) − b sin t.

F is nonnegative on t ≥ 0. It vanishes at 0 and x, F′(0)>0, F′(x)=0 and F″(x)=(x−sin x)/(1−cos x)>0. The derivative is a shifted sinusoid with two zeros per period, so the only interior minimum of the first period is x. Later periods add 2π each. Average over H and use the amplitude bound to obtain

    mean H ≥ a − √P √(a²+b²).

A witness puts weight w=−b/(1−b) at x and the rest at zero. Choose x so that |1−w+w exp(ix)|²=P. This probability decreases continuously through all 30 panel values as w rises towards 1/2. The cosine and sine averages are then parallel to (a,−b) with positive coefficient. Both inequalities saturate when the accepted space is the launch line. This proves optimality **from this one probability alone**. The witness need not reproduce the full dynamics. The interval test independently encloses all roots and checks the printed lower endpoints. With experimental errors use an upper endpoint for P in the inequality.

A constant per retained stock, or a common price for the sector, shifts the generator and its lowest mode together. Neither the placement probability nor this excess measures that shift. Converting a sweep to seconds would leave it unknown. A [separate source and exterior comparison](weigh.md) would have to fix it before quoting a rest energy.

## Reproduce

From the repository root, `--home` also accepts a member offset instead of `--group`. The [offline table](group_returns.bin) has one byte per (topology, pattern) in sorted order from [the member index](collective_dates.bin). The low and next three bits are the smallest and largest unlike bridge counts. The top two give the ring count. The last command checks a rebuild against the pinned `collective.json` and `collective-patterns.json` in the Collider data directory.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.group_return" --group 4085446856
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_group_return" "$p.test_return_intervals"
python -B -m "$p.group_return" --catalogue "$DIRECTORY"
~~~
