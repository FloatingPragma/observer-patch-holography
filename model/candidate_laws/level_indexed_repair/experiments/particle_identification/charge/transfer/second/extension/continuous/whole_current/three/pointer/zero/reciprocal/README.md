# A work calibration that survives moving a catcher

On a bounded Level 202 laboratory, the observers calibrated a unit from reference deposits, then used it to predict the readings of two seven-grant preparations. Interchanging the sources and the readers gave the same results. The first instrument lost its zero when one catcher moved. A second instrument, calibrated on the original eight stations, kept its zero, its unit and its five predictions when a ninth station joined. A six-grant version gives a three-payment unit in one exposure per arm. Each comparison comes from matching a payer's issue to its neighbour's receipt. [Original test plan](PLAN.md) · [Boundary follow-up](GUARD_PLAN.md)

| Source substitution at equal funding | U for B | D for B | UD for BB | UUD for BBB | UDD for BBB |
|---|---:|---:|---:|---:|---:|
| Eight stations, first calibration | +2/3 | −1/3 | +1/3 | +1 | 0 |
| Nine stations, same first setting | 6368/9397 | −3029/9397 | 3339/9397 | 9707/9397 | 310/9397 |
| Eight or nine, same guarded setting | +2/3 | −1/3 | +1/3 | +1 | 0 |

Each row uses its measured W−T unit. On the last row the unnormalized unit also stays fixed. The five preparations were purchased separately. The two single substitutions and their compositions test one additive response.

## How an observer takes a reading

The original pointer identifies five physical inlets C, W, M, J and K. The remaining neighbours of C are L and R. J's third neighbour is T. The original B, U, D recipes fund those five inlets respectively in counts (2,1,1,1,2), (1,2,1,1,2) and (1,1,0,4,1). Here the donors pay serially. The eight working stations each begin with one resident. The exterior neighbours act as empty catchers and the experimenter withdraws each deposit before launching the next. This boundary and the funding protocol are part of the measuring apparatus. [Original preparations and live-guide control](../README.md) · [Three preparations on an unrestricted guide](../paid_target/README.md)

Each working observer uses its own issue and receipt entries. After commissioning, repeat one recipe until the outgoing doors first return together at a recipe boundary. Divide the issue count on one named port by the number of recipes. The independent reader checks that all three ports give exactly that count, every injection reaches a catcher and the two ends agree on every transfer. The original long launch and the local replacement leave identical openings on these eight workers. Reversing the long launch and receiving priority also gives the same response. This apparatus cannot identify the distant source from these comparisons. [Native acquisition](acquire.py) · [Bilateral books](books.json.gz) · [Independent reader](read.py)

## Setting the scale on reference deposits

Compare a deposit at W with one at T (call the difference x), and a deposit at L and R with two at T (difference y). Use the same contrasts to read other deposits. The measured x-on-x, y-on-x and y-on-y port counts are 21/26, 3/4 and 159/80. Swapping x and y reproduces 3/4. The ratio (3/4)/(159/80) = 20/53 gives the compensation that nulls y. The actual paired drive of 53 deposits at W against 13 at T, 20 at L and 20 at R yields a nonzero x reading of 723/26. This sets one unit. B, U and D play no role in setting it. Omitting the compensation gives +5/14 and −9/14 on the original single substitutions.

Moving the catcher at 33360993 outward lets that observer pay onward through its own doors. The old side balance then misses zero by −310/9397 of the new x reading. Repeating the four standards gives a new compensation of 4100/11113. Pooling these completed standard runs restores all five ratios. The component-source trials on both mounts were acquired continuously. This particular recalibrated combination was evaluated by pooling, while the guarded drives below ran physically on both.

## Keeping the unit fixed when the boundary moves

Observer R (33360904) is the only contact joining the additional station to the old workers. Require R to report equal work in the two arms **as well as** requiring the original side balance. Its independent one-deposit calibration fixes a signed drive of 569 W minus 475 L, 10 R and 84 T. A common allocation makes both arms physical. The two lists of 5,424 deposits each ran on both mounts. Each arm closed after a single list. R saw zero difference. The new worker also saw zero. W−T measured 309 port payments in both laboratories. The positive and negative single component differences were +206 and −103 payments. [Paired native drives](guard.json.gz) · [Independent calibration and reader](guard.py)

**Six grants suffice if the laboratory also admits one at M.** Buy five grants at W and one at M on one copy, then compare five at L and one at T on another. All three doors at W show two extra payments and each door at T shows one fewer. This gives a three-payment unit. R's three counters agree between arms. At each station the two arms finish with the same door, so each port gives the same signed difference after just one exposure per arm. Both arms cost 15 transfers on the eight-worker mount and 16 on the enlarged mount. With the components as sources, the same fixed reader gives +2, −1, +1, +3 and 0 payments. Searching the eight-worker reference responses shows that six is the smallest equal positive dose on W, M, K, L, R and T meeting both nulls with a nonzero unit. [Six-grant records](compact.json.gz) · [Independent reader and dose check](compact.py)

A held attachment through K gave the same three-payment unit and zero at the new station. Moving the catcher at W instead spoiled the balance, with a side residual of 26/2917 of the altered unit. [One reference at W then restores all eight original readings](TRANSFER.md) for each held interior source, even on the failing mount.

There is a finite reason the setting transfers. Write t for the vector of measured per-port counts on a completed cycle and s for the purchased recipe. At each working observer equal initial and final holdings imply

$$3t_i-\sum_{j\ \mathrm{working}\sim i}t_j=s_i.$$

The matrix of these balance equations is symmetric. Its quadratic form is the sum of squared differences over internal contacts plus squared values at the contacts leading to catchers. When each working component reaches a catcher, this form is positive definite. The response is unique, linear and reciprocal. If its signed reading at R is zero, extending the signed response by zero into any finite passive addition attached solely there still satisfies every balance equation. Uniqueness then preserves all the shared readings. Attachment at another site, or a funded source inside the extension, changes the hypotheses.

For a drive supported away from C and J, their balance equations also yield U−B = W−C and D−B = T−C in its port readings. Thus the difference of the component responses is W−T, and their sum with multiplicities one U and two D is 2T−L−R. The measured zero on the latter and a nonzero unit on the former force the fractions in the table. Swapping the two roles tests the prediction using the recorded purchases at the component sites.

[Three independently measured work distances](RULER.md) transfer with the same W standard. [Two reference sources](TRANSFER.md#when-two-boundary-contacts-communicate) also calibrate a passive extension joining two contacts.

## Scope for OW-01, OW-12 and OW-20

The closed premise is a reciprocal, additive work measurement on these specified sources and on this class of boundary extensions. The work scale comes from two reference sites. Relating it to an electron requires an independent measurement of how a separately prepared product responds to an electric probe. On the connected free guide a twelve-grant receipt counter passes both side standards and fails the additive component tests. Rotating the physical inputs also changes the projection on a fixed reader. A force measurement on a released, independently identifiable product must distinguish that alternative. [Free-guide receipts](../paid_target/README.md) · [Rotated preparations](../dipole/rotations/README.md)

[Replay the calibration](https://ldc.floatingpragma.ai/?view=openwave&experiment=reciprocal-component-work)

Run `python3 -IBS read.py`, `python3 -IBS guard.py` and `python3 -IBS compact.py` for the standard-library checks. With the law's native dependencies, run `python -IB acquire.py`, `python -IB guard.py --acquire` and `python -IB compact.py --acquire` to reproduce the archives byte for byte.
