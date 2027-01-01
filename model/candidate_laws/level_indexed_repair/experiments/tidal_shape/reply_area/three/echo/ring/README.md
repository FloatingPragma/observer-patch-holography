# Which side answers first?

**2a and 2b · OPH-09 and OW-27.** A distant observer changes one side connection. After short, separate purchases, observer 8 can predict the date and channel of the first change during a busy run. Even the differences over 256 intakes are predictable here, though the individual traffic counts need not be.

[Plan](PLAN.md) · [Signed books](books.json.gz) · [Acquisition](acquire.py) · [Replay](read.py) · [One route at a time](../ranges/README.md)

[The rhythm test](pitch/README.md) predicts the strongest signed frequency after the change. Six of sixteen new predictions fail when 8 uses squared differences instead.

## What 8 sees

Keep one resident per worker. P = 8 has a payer S and two arms leading to T. On one copy T pays collection through its spare door. On the other, an added worker there can pay T back. Shared workers keep the same initial doors. On fresh copies only S has extra units, 3,000. At each intake P counts its left and right receipts separately and one payment from S. The latter is guaranteed through the test. S can pay all three doors on each of its first 1,000 visits. Each neighbour can pay P at most once per visit, so P clears each intake at its next service.

| Preparation | S | Left via | Right via | T | Added worker |
|---|---:|---|---|---:|---:|
| Level 2 | 49 | 161, 166 | 15, 10 | 165 | 188 |
| Bounded Level 202 | 19 | 21, 38 | 3, 10 | 23 | 40 |

P numbers intake closes starting at one. The first difference is an extra payment on the indicated channel in all 16 tests.

| Seed | 1477 | 1478 | 1479 | 1480 | 1481 | 1482 | 1483 | 1484 |
|---|---|---|---|---|---|---|---|---|
| Level 2 | 20 L | 30 R | 43 L | 52 R | 39 R | 45 R | 20 R | 57 R |
| Bounded 202 | 25 L | 43 L | 38 L | 13 L | 31 R | 29 R | 14 R | 16 L |

Both receipt priorities give the same answers. Both service traversals reproduce every word at each priority.

## First recover the paths

Allow passive reciprocal trees or a single loop with P and T on it. The loop has two internally disjoint arms of at least two contacts each. Unused doors lead to collection or attached trees. Assume bipartite contacts, at most 6,452 workers and three cyclic doors each. On separate copies P and T each buy $B=65,537$ units alone. Read only four totals, the issues by each terminal per purchase.

As in the [tree calculation](../ranges/README.md#how-much-can-a-partial-turn-cost), divide issues by $3B$ to estimate the terminal block $G$ of $H=(3I-W)^{-1}$ for working adjacency $W$. The residual per worker from partial turns is at most two. For a loop, eliminate the attached trees. The remaining diagonals exceed $5/2$ and there are two neighbours per vertex. The inverse is nonnegative with row sums at most two. Indeed a negative minimum cannot solve a nonnegative input. At a positive maximum for the all-ones input half the maximum is bounded by one. At depth $j$ down an attached tree at most $2^{j-1}$ entries each carry a factor below $2^{-j}$ of the root value. Sum through twelve contacts then bound deeper workers together. By symmetry each terminal row of $H$ sums to less than $2(1+6+6452/8192)<16$. Thus **$32/B$ bounds every entry error**, covering trees as well.

Intersect both cross entries and propagate bounds through $k=G_{PT}/\det G$. All 64 settings give $0.247<k<0.253$. Eliminating the interiors adds one reciprocal path determinant per arm to $k$. Apply the [path bounds](../ranges/README.md#two-purchases-before-timing).

* A tree gives 1 for a direct contact, at least $1/3$ for two or below $4/21$ for three or more.
* A two-contact arm alone gives at least $1/3$. Two arms of four or more give less than $16/85$ together. With a three-contact arm a longer partner has at least five by parity, giving less than $4/21+16/341$ together.
* Both arms therefore have three contacts. Each contributes at least $1/8$. Even one attachment on an interior relay would lower its diagonal to at most $8/3$, giving an arm determinant at most $3(8/3)-1=7$. That gives at least $1/7+1/8$ together.

Each bare arm subtracts $3/8$ on both terminal diagonals. Thus $9/4-(G^{-1})_{ii}$ is the return fraction from the spare door. The possibilities are zero, $1/3$ for a single worker or at least $3/8$ with a further worker. At T the enclosures lie inside $(-0.008,0.008)$ and $(0.327,0.340)$ respectively. P always has one attached worker. Using it as payer is part of the preparation.

## Predict busy traffic from isolated purchases

Supply the cyclic order of the doors as in the [plan](PLAN.md). Withhold every starting door. On another copy per setting P buys one unit at a time, waiting for clearance after each grant. P records its own issues and receipts with grant boundaries. Each grant carries one surplus until collection. Keep every opening matching both P books. There are $3^8=6,561$ possibilities before the prompts. For each retained opening, let S pay every visit and propagate both arms together. Each worker spends its latest intake in cyclic order. Check the forecast against the busy books, then disclose the openings.

**Planned test.** With 128 grants per setting P alone fixes the first changed index and both count pairs. This holds across all possible openings. There are 197 distinct answers and every first change comes by intake 76. Using only prompts in the original setting fails in every one of its 1,296 record classes.

**Follow-up after inspecting the trials.** Subtract the two channel counts separately at each intake. The entire sequence of 256 differences is fixed within every class. The table gives shortest uniform prefixes of this particular calibration. Each bound fails with one fewer grant. The last column uses all 128 grants and adds the shortest uniform prefix of the original busy counts needed to predict both absolute sequences.

| Prompt books on each setting | Grants for first change and for all differences | Classes at 128 | Classes with ambiguous counts | Original busy intakes needed |
|---|---:|---:|---:|---:|
| P | 43 | 3,888 | 891 | 9 |
| P and T | 34 | 5,184 | 639 | 4 |

Two openings differing only at the added worker give P identical books for 42 grants. The first change comes on the left at 75 in one choice and on the right at 51 in the other. With both books another pair agrees for 33 grants then predicts 62 right or 48 left. Even after 128 grants, fits can disagree on early traffic common to both settings. That uncertainty cancels in the change.

Run `python3 -IBS read.py` to check the bounds, enumerate the openings and reproduce every word. Run `python3 -IB acquire.py` in the repository environment for both native traversals. Repeated preparations and the intervention are supplied. The channel is a detector label on P’s own receipt clock. The change can involve a different later payment. An angular calibration, an identified deflected ray and gravitational delay remain open.
