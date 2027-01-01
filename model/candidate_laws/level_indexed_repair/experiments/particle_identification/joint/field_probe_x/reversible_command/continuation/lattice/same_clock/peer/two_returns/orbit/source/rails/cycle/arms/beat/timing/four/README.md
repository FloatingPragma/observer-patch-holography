# M times both grants on its own book

**2a and 2b · Level 2 and bounded Level 202.** Two preparations give P identical complete payment words and incoming dates on all six tested registrations. All twelve workers can pay for the same number of jobs at the comparison. Give M two more units and P distinguishes the preparations by one date from H. Both grants use only M's own entries, removing the [earlier reliance on H's clock](../matched/README.md).

[Native books](books.json.gz) · [Acquisition](acquire.py) · [Independent replay](check.py)

## One more neighbour

Take the [eleven workers](../../README.md) with C1 orientation two and M orientation one. Replace one collector at C3 by T, the second turn from M. T starts facing C3 with no extra work. It earns every payment through its contact with C3. P and H each open with 1,024 extra units.

* **Prepare.** Give M two units immediately after its seventh outgoing payment (early) or its eighth receipt (late). These are entries 14 and 15 on M's book.
* **Compare.** Stop at M's tenth outgoing payment, entry 18 either way. On separate copies, let each worker alone pay until refusal. C1, M, C3 and T have 2, 0, 1 and 0 jobs available respectively. Of all twelve tickets only C3's differs. Its payment goes to M in the early preparation and T in the late one.
* **Probe.** On continuing copies, give M zero, one, two or three extra units at that same local entry. Repeat on fresh openings by adding 24 to each incoming and outgoing ordinal, hence 48 to each entry number. The comparison then falls 55 H purchases later.

The first example came from a search. Both placements, both receiving priorities and both traversal orders give the same predictions. The laboratory supplies the funding and admits it immediately at the specified local service boundaries. The service lanes are fixed. No grant consults H or a background time.

## Predict the next reply

Early, C3 has already paid T and received the payment back. That advances their doors with no net change in available jobs. Let $k=1$ when C3's single test payment reaches M and $k=0$ when it reaches T. Before M next pays, it receives exactly $k$ further units. Its next three doors lead to C3, a collector and C1. With probe size $d$, M therefore reaches C1 precisely when $q=1[d+k\ge3]$.

H numbers groups by payments to P. The comparison lands in group $j=19$ or $74$. C1 first pays H and a collector. H then funds one payment to M, with the extra receipt from M needed for C1 to reach H again immediately. Groups $j$ through $j+2$ give $(1,q,1-q)$. With two extra units the replies are **110 early and 101 late**.

P reads H's credit $r_i$ on direct receipt $i$ and uses its own first eight B replies to predict the matching D reply $b_{j+1}$ by repetition. Thus $r_{j+2}=r_{j+1}+1+b_{j+1}+q$. H has spent $3(j+1)$ jobs by that intake. Its independent stopped count should be $1024+r_{j+2}-3(j+1)$.

| P's direct receipt from H | H date early / late | H jobs early / late | H jobs one intake later |
|---|---|---|---|
| 21 | 38 / 37 | 1,002 / 1,001 | 1,000 both |
| 76 | 134 / 133 | 933 / 932 | 932 both |

Zero or one extra unit leaves P's incoming dates unchanged between preparations for each opposite-lane partner (indices 1, 2, 4, 7, 9 and 11, each on a separate copy). Three makes C1 reply early in both. Even then, P registered with M reads **9 / 8** or **33 / 32** at the same direct receipt, and T's reports also differ. Restoring C3's absorbing exit in the first comparison removes the two-unit contrast at H.

The passive agreement concerns P's records and the mutual P–H comparison. M's own order differs and T receives different reports from P. Remaining jobs can agree despite different past work. The test establishes a local way to reveal that order. Identifying a quantum phase or physical energy requires a further argument.

Run `python3 -IBS check.py` to verify 8 paired challenges, 24 dose controls, 4 absorber controls and 224 stopped readings. Run `python3 -IBu acquire.py` with NumPy and a C compiler to reproduce the archive.
