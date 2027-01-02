# One receipt before a choice of phase

**2a · OPH-02, OPH-04 and OW-03.** Observer 1028 on the complete Level 4 sphere and 32674306 on two bounded Level 202 patches receive their first sign. Only then does the laboratory choose between two orders of payment. On one branch the whole signed record stays fixed. On another, the third sign changes. **Three further measurements in straight order predict the entire distribution after the turn even with unknown preparation frequencies.**

[Prediction before acquisition](https://github.com/FloatingPragma/observer-patch-holography/blob/2c2bfafda3c28288d5c3de9a905ae34ed371b322/model/candidate_laws/level_indexed_repair/experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/first/PLAN.md) · [Payments](books.json.gz) · [How to dispense with known frequencies](UNKNOWN.md) · [Replay](read.py) · [Native acquisition](acquire.py)

## What the observer does

Use the [three facing pairs](../../README.md). Call the two members of each pair U and V. The controller writes both alternatives into each pair. Complete the gate at pair 2 in straight order. Retire spare units to collection, keeping the other two gates unfinished. Ordinary service is quiet.

1. Give U of pair 2 two units and let repair settle. The junction gets its first sign. Its book and **all** active signed books to this point are identical on matched copies. There is no command yet.
2. At pairs 1 and 3 restore the same funding and finish the gates, either both straight or both exchanged. If the first sign was plus, fund U of pair 1. Otherwise fund V. The junction records another sign and pays once.
3. Only on +− fund V of pair 3. On every other branch fund U. Read the third sign and multiply the three. Each funding of a selected member costs two units. Plus means mask 3 or 5, minus means 7.

The laboratory supplies the deposits, retirements, mounts and conditional commands, using actual receipts. It has preloaded both relay instructions. The intervention is late relative to the first delivery. No duration has been assigned to waiting for it. The control uses U at the last stage throughout.

## A measured change with the reference fixed

On the [positive L preparation](../../device.py) each branch occurs eight times per 32 instructions, with the original census multiplicities. Counts are positive products.

| First two signs | Straight | Exchanged | Earlier question answered, straight then exchanged |
|---|---:|---:|---|
| ++ | 2 | 2 | Z then Z |
| +− | 5 | 8 | M then L |
| −+ | 8 | 5 | L then N |
| −− | 8 | 5 | L then N |

On ++ even the complete five entries match for each instruction. On +− at 32674306 the common first three entries are `1b 3c 38` in hexadecimal. The next entry `3d` gives a positive product and `2d` a negative one. Both are actual receipts. The last issue is `39`. Only the ++ and +− branches were fixed by the first two U signs independently of the gate. The membership of the two negative-first branches can change. Count all four branches. Discarding some answers would change the experiment.

## What one straight run of the census predicts

At each split and initial product, the four orientations are equally represented in the enrolled lists. Any two queried signs are then independent fair signs. The first two can select the question without changing the distribution of splits or initial products. [Checks on orientations](../balance/ORIENTATIONS.md) require controls on the writer. For arbitrary sign weights use [these three extra questions](UNKNOWN.md).

Write $z,m,l$ for the signed means on ++, +− and both negative-first branches together in straight order. The predicted means on exchange are $z,l,-z-m,-z-m$. In particular, writing $x=(2l+z)/\sqrt3$ and $y=(2m+z)/\sqrt3$ gives

$$ (z,x,y)\longmapsto (z,-y,x). $$

This is an observed quarter turn on the calibrated coordinates. It predicts the **distribution** of all five entries, since each branch and product has a unique signed book for the mount and a unique sequence of mask-3 page records. It says nothing about repeating a turn on a spent pair.

* The [forecast](PLAN.md) is exact on **36 of 36** comparisons of the five sharp pairs and the additional T pair over three mounts. These are the premises for the [positive matrix interpretation](../../PROOF.md). No probabilities are sampled during repair.
* On the [timing lists](../../../../../two_returns/orbit/source/DETECTOR.md) it succeeds on 12 of 24. Both signs of slow2 and slow3 miss by **1/8** in total variation at each mount. The laboratory translates the timing records to instructions.
* **After the test**, measure $d$ by the earlier straight setting 3 on separate copies. Replace $-z-m$ by $-z-m-d$. This recovers all **60 of 60** histograms. On the tested five split types each product obeys $Z+M+N+D=0$ individually. In the two failed positive preparations $d=1/2$. Thus one further measured imbalance repairs the prediction, without making these two preparations calibrated qubit states. Distributions supported separately on splits 5 and 7 with positive initial product and equal orientations have identical straight records but their turned distributions differ by 1/2. The extra information is necessary in general.

## How much can even the full record tell?

Use total variation, half the sum of absolute frequency differences. For equal prior odds the best success probability is $(1+\mathrm{TV})/2$. Compare three pairs of preparations on the **same** instrument. Use the entire signed book, allowing a different decision rule for each comparison.

| Instrument | $u$ for Z+ vs Z− | $v$ for L+ vs R+ | $w$ for M+ vs N+ |
|---|---:|---:|---:|
| Straight | 5/8 | 3/8 | 3/16 |
| Exchanged | 5/8 | 3/16 | 3/8 |
| Control straight | 3/4 | 3/8 | 0 |
| Control exchanged | 3/4 | 0 | 3/8 |

All four reach the bound $u+2(v+w)/3\le1$. It applies to the enrolled comparisons with at most one independent sign from each pair, no private history, no extra copy or instruction label, and settings independent of preparation except for previous replies. It permits arbitrary reporting and later processing. This is a different question from [two unbiased outputs](../LIMIT.md).

To see the bound, grant the reader exact signs, including any it chooses to ignore. Any two replies label branches with preparation-independent probabilities. On a branch the final sign conveys at most the product in one of the eight original contexts. Straight and rotated splits are linear functions of three bits, so this holds even with a separate order choice for each pair. The [exterior argument](../../PROOF.md) explains the one-sign limit for closed writers. The eight measured contexts give $(1,0,0)$ for Z, $(1/2,3/4,0)$ for L or R, $(1/2,0,3/4)$ for M or N, and at most $(1/2,0,0)$ componentwise otherwise. Each satisfies the bound. Keeping the path label averages distances and forgetting it can only decrease them.

**Scope.** This is a physical second measurement on a prepared ensemble. Classical instructions with private records also explain it. The [quantum representation](../../PROOF.md) has additional premises. Neither the origin of the census nor a free particle frequency nor the time for a quarter turn follows.

Run `python3 -IBS read.py` and `python3 -IBS unknown.py`. The [independent service](verify.py) replays 60,704 payments in 768 histories with shared prefixes counted in each history. With reference dependencies, `python3 -IBu acquire.py` checks both traversal orders. The two collars repeat one design. These exact counts are not independent statistical samples.
