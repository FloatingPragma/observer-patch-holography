# Same available work, different replies

**2a and 2b · Level 2 and bounded Level 202.** In the [one-grant test](../README.md), one station could already pay for an extra job. Here **all eleven stations can pay for exactly the same number of jobs** in both preparations. With no further intervention, P cannot tell the preparations apart on any of five clock registrations. Give the far station two extra units and H sees **010 or 001**. Each result contains one reply. P reads which occurred from a single changed H date.

The difference has a local explanation. Before the probe, one unit has already gone out and back in one preparation. That advances two stations to their next doors while leaving their available work unchanged. The test distinguishes relative timing at fixed job counts. It establishes no quantum coherence, mass or absolute duration.

[Native records](matched.json.gz) · [Acquisition](acquire.py) · [Independent replay](check.py)

## Preparation and controls

Use the [eleven stations](../../README.md). P and H each have 1,024 extra grants at opening. Follow H's three-station arm C1–M–C3. Choose the two layouts in which C1 and M have the same orientation. In each layout the two preparations use the same contacts, priorities, initial doors and funding. We selected the first dates by searching short branch schedules. We also check the next 21-purchase cycle.

* In orientation one use H triple $j=67$ and repeat separately at 88. In orientation two use 70 and 91. The laboratory admits a unit at C3 just after H's triple $j-1$ (early) or $j$ (late). The relative placement of this first grant is supplied.
* At completion of triple $j$, before adding anything else, test each station on its own copy. Hold every other payer and count actual payments until refusal. The counts match at all eleven stations. C1, M and C3 can pay respectively **one, zero and one** job. The only different job ticket is C3's. It pays a collector in the early case and M in the late case.
* On continuing copies at the same H comparison, give C3 two extra units. For controls give nothing, give C3 one, give C3 and M one each, or wait one more H triple before giving C3 two in both preparations.

On all **64 paired controls**, P and H have identical ordinary books and mutual credit reports through settlement between early and late. All delivered dates at P agree when P registers separately with any of the five active opposite-lane partners. On the eight unprobed pairs of orientation two even **all eleven complete ordinary words and all five pairs of report streams agree**. This last statement compares completed payment words. The two laboratory schedules differ. The prefixes at H’s cut need not agree.

## What moves a reply?

Compare paid prefixes at the cut. Only C3 and M differ. The early prefix has exactly two more transfers, **C3 → M → C3**. C3’s payment left it pointing to a collector. M’s return advanced its own door by one and restored C3's available work. One issue is enough to read the remaining difference on a disposable copy.

With the two additional units, C3 can now make three payments. It sends **one to M and two to collectors** in both cases. In orientation one C1 also pays M, so M can issue twice. In orientation two C1 pays a collector, so M can issue once. In either case M reaches C1 in this turn precisely when that earlier round trip occurred. With H’s next purchase this lets C1 reach H one group earlier.

Let $c=1$ if C3’s single test payment reached a collector, otherwise zero. H numbers groups by its issues to P and counts C1’s replies before its next issue. The forecast for groups $j$ through $j+2$ is $(0,c,1-c)$. Let $r_i$ be H’s credit delivered on P’s $i$th direct receipt. P uses the first eight replies on its own B arm to predict the repeating reply $b_{j+1}$ on H’s D arm. One more receipt comes from P. Therefore

$$
r_{j+2}=r_{j+1}+1+b_{j+1}+c,\qquad
W_H=1024+r_{j+2}-3(j+1).
$$

P can recover $c$ from those two successive dates with no access to C3’s record. Measure $W_H$ separately by letting H alone spend until refusal just before triple $j+2$. Repeat one intake later.

| $j$ | P reads H credit, early / late | H jobs, early / late | H jobs one intake later, both |
|---|---:|---:|---:|
| 67 | 122 / 121 | 942 / 941 | 940 |
| 70 | 127 / 126 | 938 / 937 | 936 |
| 88 | 159 / 158 | 916 / 915 | 914 |
| 91 | 164 / 163 | 912 / 911 | 910 |

All 16 pairs give the predicted replies, direct dates and job counts. Only one direct H report changes per pair. These tests reuse releases across both traversal orders, priorities and placements.

## Can C3 use its own clock?

The two-unit test above references H's cut, which puts the probe at **different points in C3's own history**. A second comparison keeps C3's instruction fixed. After the initial unit, pay M and wait for its return. Admit the two units immediately on that receipt. Use the early run with the original probe and the late run with the delayed probe. This pairing differs from delaying both probes.

The native funding log in both arms records one unit at C3’s local entry 18 and two at entry 20, or at 24 and 26 on the next cycle. The intervening entries are the matched issue and receipt. **C3's whole ordinary word now agrees**. The two H responses still differ, and P reads the same contrasting H dates as above. The stopped H jobs in the table were measured on the fixed-H copies. The local comparison checks the complete P and H records. No operation needs a clock common to the sphere.

For a common physical description, keeping only available work and P's passive reports loses an observable distinction. Keeping the relative order of the earlier transfers suffices here. The grant schedule and experimental choices remain supplied. The three-door rule accounts for the effect without invoking quantum amplitudes.

Run `python3 -IBS check.py` to reconstruct the tickets, histories, dates and 416 stopped counts. Run `python3 -IBu acquire.py` with the native dependencies to repeat the two traversals.
