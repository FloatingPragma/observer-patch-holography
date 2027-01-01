# Observer 0 can recover the grant order alone

**2a and 2b · OPH-15 and OW-26 calibration.** Give observer 0 its own signed book on each of nine preparations of the [reversed Level 2 aperture](README.md#what-the-observers-compare). It can reconstruct the complete sequence of buyers, including purchases absent from its first book. Eight preparations including the original cannot guarantee recovery, even if 0 chooses later starts from its earlier readings. This lower bound holds at every length $216k$ for $k\ge1$ with all 51 original path counts fixed at reference.

Use [level-indexed repair v0.1](../../SPEC.md), seed 2026. The final law has not been found. Compare with the [experiment sharing all four books](FIVE.md). Here 0 has no access to any other book, ordered collector list, funding record or grant boundaries. Its receipt clock is local. The recovered order belongs to a repeatable preparation. This supplies no common clock or elapsed time between disjoint payments.

[Proof and decoder](hub.py) · [Two schedules at nine starts](hub.json.gz)

## What 0 receives

Each preparation has one resident unit at each working home. Clear each extra unit through 640 before the next grant. After warm-up at $7,7,33,33,65,65$, apply the indicated known prefix and then replay the same unknown buyer word. The protocol supplies this repeatability, the routing dictionary and the ends of the trials. Choose only among the 54 recurrent starts, with 0000 included. Keep the warm-up and prefix in the book and set their entries aside for decoding.

| Extra grants before replay | Next doors at 0, 7, 33, 65 | Extra receipts at 0 |
|---|---|---:|
| None | 0000 | 0 |
| 0, 0 | 2110 | 0 |
| 0, 0, 0, 0 | 2221 | 1 |
| 0, 7, 7, 33 | 1220 | 0 |
| 0, 7, 7, 65 | 0012 | 2 |
| 0, 7, 33, 33 | 2200 | 1 |
| 0, 7, 65, 65 | 2212 | 1 |
| 0, 33, 33, 65 | 0102 | 2 |
| 0, 33, 65, 65 | 2122 | 1 |

A grant at 0 starts its local contribution with an issue. A grant at a leaf either contributes nothing to 0 or starts with a receipt from that leaf. Thus any two distinct candidate buyers that both reach 0 give different first entries there.

For an opening $s$ and buyer $a$, let $L(s,a)$ be the ordered string of 0's entries during that cleared grant. Test each possible next buyer by checking its predicted string against the unread beginning of each local book. An empty string passes on that trial. Follow the unique passing buyer, mark its entries read and advance the predicted doors on each copy.

**Why this recovers every finite word.** Use the checked [opening translations](FIVE.md#how-to-read-the-order). Whenever the original reaches $s$, a copy begun at $t$ reaches $T_t(s)$. In every one of the $54\binom42=324$ choices of $s$ and distinct buyers $a,b$, at least one of the nine starts brings both routes to 0. They cannot both pass. The true buyer passes and consumes at least one entry across the nine books. Induction recovers the word until all books are exhausted. No frequency constraint or prior on orders enters this argument.

## Why eight can fail

A comparison at 0 can miss a difference recorded by another home. Write $M_a(s)$ for the opening after one grant at $a$. For all 324 cases the checker verifies that
$$
 L(s,a)L(M_a(s),b) \ne L(s,b)L(M_b(s),a)
$$
holds exactly when both candidate routes at $s$ reach 0. The doors after either order agree. This comparison includes the second grant even if the first has changed its route.

Restrict attention to the **102** cases with two distinct leaf buyers whose original paths use disjoint working homes. Swapping them preserves the original paths and all four original books. A single 216-letter word, `CONTROL` in [hub.py](hub.py), visits each opening and buyer once and realizes every one of these cases as an adjacent pair in one orientation. The checker locates all 102 positions and verifies the reference histogram after every individual swap.

For each possible start $t$ form the subset $D_t$ of these 102 cases where both routes reach 0 at $T_t(s)$. The original covers none. A further start covers at most 24. The following exhaustive recursion proves that seven further starts cannot cover all 102.

* For remaining cases $U$ and $r$ starts available, accept if $U$ is empty. Reject if $|U|>24r$.
* Choose the first remaining case in the fixed enumeration. Try every start covering it and recurse on $U\setminus D_t$ with $r-1$ starts. Accept if any branch succeeds.

Every cover must contain some start covering the chosen case. The checker rejects the full set with $r=7$.

Run any deterministic adaptive choice of starts on the witness. Exchange one adjacent pair missed by all starts actually used. All entries at 0 agree across the two programs at every queried start, so the choices also agree. Repeat the word $k$ times and swap only in the first traversal for the longer witness. The argument excludes guaranteed recovery for every word and every choice of random coins. It leaves average success probabilities open.

## A direct comparison on the tenth receipt

In the two schedules exchange grants 20 and 21 at original opening 1010, changing $65,33$ to $33,65$. Each schedule gives the reference path counts in the original. In all nine preparations the replay window contains 162 issues and 108 receipts at 0. Its entire local books coincide through the first eight preparations. On the ninth, after nine replay receipts, entry 20 is the next receipt from **65** in the first schedule and **33** in the second. The ninth prefix itself cost one receipt at 0.

The reader decodes both complete schedules from 0's suffixes before the checker consults any other book or laboratory cut. Run `python3 -IBS hub.py --proof` for the finite argument and projected comparison, `python3 -IBS hub.py` for the archive check and `python3 -IB hub.py --acquire` in the reference environment to reacquire all 18 trials.

As a consequence, a distinct nine-book tuple corresponds to exactly one buyer word. With the original tables fixed, uniform weighting of these tuples therefore has the [equal-order predictions](PROOF.md#equal-weight-per-grant-order). The local reconstruction establishes that correspondence. A physical distribution on the repeatable schedules remains to be justified.
