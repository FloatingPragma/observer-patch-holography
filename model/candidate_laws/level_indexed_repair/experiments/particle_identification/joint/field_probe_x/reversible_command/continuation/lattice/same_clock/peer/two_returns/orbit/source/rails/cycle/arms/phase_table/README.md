# A phase comparison from a continuing release

**2a and 2b · On Level 2 and bounded Level 202, grants at B and D shift their replies by two positions each while A and C receive no grant and keep every reference sign.** A paid operation changes a comparison from four agreements in eight to eight in eight. Reversing the operation restores the four periodic signals. A control pays the same amounts to the same stations in a different order and leaves the comparison at four.

[Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=phase-table) · OW-03

The frequency table comes from successive returns on a single running apparatus for each preparation. This removes the need for the [separate source and per-trial writer instructions](../../../../../../../choice/trine/README.md) for this table. The experimenter still supplies the apparatus, opening funds, grant programs and which pairs of records to compare. All the signs can be read together. P can pair two signs already in its book and disprove a single-qubit account of the full records. Ten classical labels suffice for the five counts. This test establishes a shift of recurring signals. It leaves quantum phase and conditioning open.

[Plan](PLAN.md) · [Paid programs](protocol.py) · [Native acquisition](acquire.py) · [Signed records](books.json.gz) · [Independent replay](read.py) · [Forecasting the cost and the arrival](BENCH.md)

## Two local clocks

Use the [four branches](../README.md#what-p-and-h-see). P is 0. H is 33 on Level 2 and 3 on bounded 202. Each has two near neighbours besides its partner. P buys from A and B, H from C and D. Each near station has an outer neighbour. Every worker starts with a resident. Start P and H with 1,024 extra units each. Each can afford a full turn of three payments per exchange throughout the readings, checked on the books. P and H number their direct payments by ordinal. They can match those numbers afterwards.

After each triple, record which branches pay back before the next triple. Over four groups a branch replies once or twice. Call these signs plus and minus respectively. At each of eight consecutive starts compare two branch signs. Count agreements. The starts overlap and cover one period. These are exact frequencies on the measured cycle. They are dependent trials.

For example, on the bounded patch A and B begin at 5 and 7, C and D at 8 and 10. Compare the answers in preparation T.

* **Reference.** P reads A and H reads C. They agree twice in eight starts. Every individual reference sign survives the operation at its matched position.
* **Second reading.** P still reads A. H now reads D. They agree four times in eight before the pulse and eight times afterwards. The inverse restores four. Each individual branch gives four of each sign throughout.

## Preparation and operation

All masks are blank. The near and outer doors point inwards. P and H start by paying one another. Start B with two extra units near. Put two extra near and two outside on each of C and D. For the opposite sign put those four near on each instead. Add one further near C except for Z. All four positive preparations L, R, T and S thus begin identically.

After 64 direct exchanges, spend six units on B and D according to the [fixed program](protocol.py). It acts once for the entire preparation. After 96 spend two near B and two outside D. After 160 apply the inverse by paying two outside B and two near D. At 192 spend six to restore the opening leads. Repeat with the control, or run the two rounds in reverse order. The control’s middle payments are two near and two outside B, then two near and two outside D. Both programs cost **20 per round**, with the same total at each station. Grants occur at H's completed triples. No measurement result selects a grant.

[Branch balance](../COUNTS.md#what-a-pulse-can-change) advances a branch by one position per near grant and three per outer grant modulo eight. Thus the pulse advances B by two and retards D by two, the inverse restores both, and the control leaves both in place. In each block read after the first twelve groups. The first eight starts after preparation are groups 77 through 84. Read 32 groups later for the pulse and another 64 later for its inverse.

**Boundary check.** A group belongs to the pre-grant test only when its reply opportunity has finished. At H's last triple before a grant, D has received the payment and can still be influenced by that grant. Extending the old periodic prediction through that group fails on 408 D replies over the 160 records. The replay counts these separately. It checks every complete earlier group after the settling allowance and all nine common placements of the eight starts within the short blocks. Both traversal orders agree, with both receiver priorities and two branch orientations tested on each placement.

## Five comparisons

Z compares A with C. L and R compare A with D and B with C before the pulse. T and S compare those same pairs after the pulse. Each entry counts agreements in eight. Opposite preparations replace each number $n$ by $8-n$.

| Preparation | Z | L | R | T | S |
|---|---:|---:|---:|---:|---:|
| Z | 8 | 2 | 2 | 2 | 2 |
| L | 2 | 8 | 2 | 4 | 6 |
| R | 2 | 2 | 8 | 6 | 4 |
| T | 2 | 4 | 6 | 8 | 2 |
| S | 2 | 6 | 4 | 2 | 8 |

This follows by comparing shifts of just one branch's first eight returns. On the two orientations the words are 10100100 and 10010100. The number of agreements between the four-group signs at displacement $d=0,\ldots,7$ is $8,2,4,6,0,6,4,2$. Use the [predicted leads](PLAN.md) and the two-position shifts above. Every pair also splits its agreements equally between ++ and −− and its disagreements equally between +− and −+.

**A mixture test.** One third L and two thirds R match T on Z, L and R, including both signs at each of these questions. The mixture predicts agreement **2/3** on the T test. The actual T preparation gives **1**. This distinction is produced by the continuing paid branches.

## Which description survives?

For one pair drawn at a uniformly counted start the table admits a common qubit representation. With coordinates along three perpendicular axes, use the following unit vectors and negate them for opposite preparations.

$$
 Z=(1,0,0),\quad L,R=(-1/2,\pm\sqrt3/2,0),\quad
 T,S=(-1/2,\mp1/(2\sqrt3),\pm\sqrt{2/3}).
$$

The predicted agreement is $(1+u\cdot v)/2$. The checker verifies all products with integers. Three independent directions are necessary for this unit-vector fit. Equivalently the signed table has rank three. The two transverse directions have cosine $-1/3$. This is a calibration of the restricted comparisons. No amplitude or sampling rule is used in service.

**One extra comparison at P breaks the equivalence.** Balance each preparation with its opposite. Every single named pair is then uniform. A common qubit with sharp opposite answers would have the same balanced matrix $I/2$ for every axis. But after the pulse P's A and B **always agree on balanced T and always disagree on balanced L**. H can do the corresponding test on C and D for balanced S and R. Even a larger representation with the same balanced matrix cannot give these results.

In fact all five counts can be read together over a round. The ten signed preparations have distinct deterministic reports. A fixed measurement predicting this whole report needs at least ten orthogonal supports, since an event certain on one and impossible on another separates their supports. Ten classical labels suffice for these counts. The physical operation is reversible on the recurring signals. It leaves its history and does not prove a reversible qubit dynamics on the full records.

Run `python3 -IBS read.py` here. Run `python3 -IB acquire.py` with NumPy and a C compiler to reproduce the books.
