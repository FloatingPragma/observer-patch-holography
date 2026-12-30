# How do neighbours calibrate the signed reading of a weighed capture?

Two references D and N agree, yet their calibration makes the same resting B read one unit under one paid drive and half a unit under another. Three neighbours of B recover the local drive instead. On a held reversal they predicted a reading of **−1** while the two references still gave **+1**. Seven independent exterior counters then gave **−47** across 47 genuine captures. In this local calibration, one capture supplies one signed work unit.

## Change the drive without touching the target · 2a and 2b

Start with the [weighed B flight](../../README.md). Donor D (32674318) pays I (32674315), which pays B (32674330). N is 32674335 and J is 32674325. Five workers can spend. All exterior recipients hold their earnings. Each observer counts complete turns from its own issues. Its neighbours sign the receipts. The signed response is the difference in full turns between two independently funded orientations, divided by 141 repetitions.

| Programme | Grants per orientation and repetition | At D | At N | At I | At J | At B | B in the D or N unit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 24 | 1 | 1 | 8 | −6 | 1 | 1 |
| B | 32 | 2 | 2 | 10 | −9 | 1 | ½ |
| C, held | 12 | 1 | 1 | −4 | 0 | −1 | −1 |

A pays 22 at I and two at N, against 19 at J and five at D. B pays 27 at I and five at N, against 28 at J and four at D. C pays one at J, seven at D and four at N, against twelve at I. Exchanging orientations reverses the signed response. [First two forecasts](PLAN.md) · [Held reversal](NEIGHBOUR_PLAN.md)

The larger pickup also opens X (32674404), Y (32674418), Z (32674326) and their five outer neighbours. Each orientation costs **2,600 grants**. Funding enters at the perimeter. B, I, J, X, Y and Z receive zero drive grants. Individually bought closing jobs verify restoration of all thirteen doors. Under A the three receiving homes X,Y,Z report signed full-turn differences (22,−19,0); under B they report (27,−28,0). Pooled, that gives **+3** and **−½** in D or N units. These are precisely the two readings predicted by the [seven-input substitution](../README.md). Withholding one perimeter grant breaks restoration. The five overlapping workers recover their original profiles on both installations. [Exterior forecast](POOL_PLAN.md) · [Signed records](books.json.gz)

## Predict the sign without a B calibrator

At B a complete turn pays I, J and N once each. Since the perimeter drive admits nothing at B, its signed field there is the average of the *neighbours’* full-turn differences. A gives (8−6+1)/3=1 and B gives (10−9+2)/3=1. On C the independently purchased neighbouring result is (−4+0+1)/3=−1. This calibration needs only three local issue books.

In the five-home pickup each exterior weight is the signed drive at its adjacent worker for X,Y,T,K, and zero at the other three exits. Reciprocity follows by summing the three-neighbour balances on symmetric contacts. A partial turn retains a change $h_u-h_v$ when $u$ pays $v$, where $h$ is the calibrated signed response. The three increments sum to zero at a worker. Paid opening and closing door surveys therefore correct a single redemption. On the original captured unit the two extra payments are B→N→K. A local replacement reproduces its signed reading and a vacant B gives zero. During the earlier D→I→B flight, the two guide doors retain zero on A and half of the calibrated D response on B. [Cold check](read.py)

We also [registered a product reading using **only the seven exterior books**](CYCLE_PLAN.md). Prepare the genuine B flight again for each trial. Keep its receipt in custody while commissioning the five doors to the previous trial's paid closing positions. Restore the caught unit and clear. After 47 distinct starting settings all five doors return. A 46-trial prefix stops short. Across the 47 caught trials X records nine payments. Y and Z each record eight, as do K and its other branch. T and its other branch each record three. Applying the held exterior weights −12,+1,+7,+4 at X,Y,T,K gives **−47**. This calculation neither reads B's pages nor applies an internal door correction.

| Input on each enrolled phase | Signed exterior total | Mean divided by the independent local field |
| --- | ---: | ---: |
| Genuine capture | −47 | +1 |
| Fresh B replacement | −47 | +1 |
| Capture kept in custody | 0 | 0 |
| Actual capture plus one fresh B grant | −94 | +2 |

Each single’s separately door-corrected value also equals −1 on C. A fresh refill reproduces the genuine books on every enrolled setting. The double contains one independently generated flight and one supplied reference. [Held archive](neighbours.json.gz) · [Blind local-field and exterior-only readers](neighbour_read.py)

## Does the field change the actual product’s payments?

Fund either source orientation while retaining the actual resting B on the **same copy**. After clearance the difference from the identically driven blank is exactly one extra B→N and one extra N→K payment. All other directed totals agree. This holds for both directions of A and B and after direct replacement. The capture’s marginal totals are thus independent of the direction of either drive.

A retrospective timing measurement resolves an interaction that those totals miss. N counts receipts from B before its first issue to K. Each cell gives the blank and caught counts.

| Service order | A positive | A negative | B positive | B negative |
| --- | --- | --- | --- | --- |
| Forward | 0, 1 | 324, 298 | 0, 1 | 460, 439 |
| Reverse | 0, 0 | 298, 1 | 0, 0 | 439, 1 |

Subtract the blank from the catch, then subtract the negative orientation from the positive. N’s two programme contrasts are (27,22) under forward service and (297,438) under reverse service. Their determinant is 5,292. The change cannot be absorbed by multiplying both programme responses by one clock-rate factor. N dates these measurements by its own paid receipts.

The two legal service orders, two priorities and collar widths three and five support these results. A few compact incoming slot numbers at the exterior change when an idle neighbour is present on the wider roster. The archive keeps both encodings. Each receiver’s ordered physical counterparties agree across widths when decoded with the matching roster.

The local-field calibration follows the spendable work of a caught grant, including through a sign reversal. Identifying electric charge requires an independent electric interaction on these same products and a common electron unit. OW-01 also requires coverage of independently isolatable products. OW-12 requires a confined constituent measurement. None of those premises follows from the work grant’s unit price.

## Reproduce

Run `python3 -IBS read.py` and `python3 -IBS neighbour_read.py` for the cold checks. Use `python3 -IBS neighbour_read.py --blind` to feed the two decoders only the three local issuer and seven exterior receiver books. With the reference environment, `python3 -IB acquire.py` and `python3 -IB neighbours.py` reproduce both complete native archives byte for byte. [Collider replay](replay.json)
