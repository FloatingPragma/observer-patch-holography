# Which clock gives the same geometry as the payments?

**2a and 2b · OPH-09 and OW-26.** On twelve openings, B and D can tell how many times A heard from P using only their own receipt totals. With matched entrance boundaries D can also identify each repeat. When the readers count the last exits **once per ordinary advance**, their reconstructed matrix predicts all the turns they actually paid for, including the turns during repeats. Counting every entrance gives a different matrix that misses the paid response on all five altered drives.

[Turn prediction](PLAN.md) · [Receipt predictions](CLOCKS.md) · [Calculation](read.py) · [Openings and books](../README.md) · [Three controlled schedules](../../../../../openRSI/switch/control_path/README.md) · [Two closer settings](../../../../../openRSI/switch/control_path/partitions/README.md)

## Two readers recover a third reader’s count

The workers form a path U–B–W–D. A and C are U and W in either order. A counts arrivals from P. Begin after 81 such arrivals, at clearance. In an ordinary advance a payment enters at A and clears. In a repeat the laboratory also grants one unit per collector outlet and clears again. Every worker then pays each of its three doors once, called a turn, and the four last doors are restored. Only actual receipts from peers count on a receipt clock. A grant increases the available work separately.

Take $s>0$ complete ordinary circuits of 55 advances and $h$ repeats in any allowed positions. The detector receives only the two total incoming counts $b$ at B and $d$ at D, with the start and end cuts supplied. The [reference circuit](../README.md) fixes the coefficients.

| A’s position | Turns at U,B,W,D per ordinary circuit | $b$ | $d$ | $b-2d$ |
|---|---|---|---|---|
| U | 21, 8, 3, 1 | $24s+2h$ | $3s+h$ | $18s$ |
| W | 3, 9, 24, 8 | $27s+2h$ | $24s+h$ | $-21s$ |

The sign identifies the position. Divide to get $s$, then use $d$ to get $h$. This predicts $55s+h$ entrances at A. At A = U the total receipts of A and C are $63s+2h$ and $9s+2h$. At A = W they are $72s+3h$ and $9s+h$. Giving B one spurious receipt or counting the supplementary grants as receipts breaks the reconstruction.

For example, B and D report **316 and 122**. Their difference $316-2(122)=72$ gives A = U and four circuits. The 110 repeats imply 330 entrances at A and **472 and 256** total receipts at A and C. The same last-door frequencies can come from one circuit and 275 repeats. That schedule gives 574 receipts at B. The two totals identify the numbers of circuits and repeats, leaving their order open.

## Locating repeats

For individual comparisons supply matching cuts around each A entrance including clearance of any supplementary grants. These marks are extra information. D sees two more issues than receipts on a repeat and equal numbers on an advance. Even asking whether D issued at least twice suffices here. One ordinary payment reaches D at most once on each of the checked 55 positions. A repeat pays all three doors at D.

The weaker rule “two receipts at B and one at D” catches every repeat. It also calls one or three ordinary advances per circuit repeats on the six A = W openings, depending on door order. At A = U it makes no errors. Selecting the advances by D’s signed record gives every admissible last-door tuple exactly $s$ times. The comparison uses the last issues immediately **before** each entrance.

## A test of the full response

Let $t$ be the four total turns. Subtracting two readers’ totals cancels the $h$ turns paid at each during repeats. At A = U the measured ratio $(t_U-t_B)/(t_B-t_W)$ is $13/5$. At A = W the ratio $(t_W-t_B)/(t_B-t_U)$ is $5/2$. One more counted turn at B changes either ratio. For the ordinary input the corresponding terminal matrix column gives $(2x-1)/(x-1)$, with $x=c$ at U and $x=a$ at W in the [path notation](../../../../../openRSI/switch/GROUND.md).

The stronger comparison includes every grant. Form the reciprocal terminal matrix $M$ from last issues, with D’s column divided by the independently compared path ratio $K$ after averaging its two exits. Test the hypothesis that this matrix converts the full input $55s\,e_A+h(2,1,1,2)$ to turns. Here the repeat vector includes the entrance from P. The B and D rows of the [inverse](../../../../../openRSI/switch/GROUND.md#which-volume-is-fixed-during-the-entropy-test) give

$$3t_B-t_U-t_W=h,\qquad K(3t_D-t_W)=2h.$$

Hence the prediction for $J=3t_D+t_W+2t_U-6t_B$ is $2h(1/K-1)$. **The four records give zero** on every drive. A common change of origin and positive scale preserves zero. Separate changes of the price at each worker would need another calibration.

| Drive | $s$ | $h$ | $K$ counting every entrance | Predicted $J$ | Inferred $S=(6V_{UBWD})^2$ |
|---|---:|---:|---:|---:|---:|
| Reference | 1 | 0 | 1 | 0 | 6/55 |
| Four | 4 | 110 | 3/2 | −220/3 | 8/99 |
| Nine | 9 | 495 | 1/2 | 990 | 98/495 |
| Interior | 148 | 1,760 | 5/4 | −704 | 1138/12375 |
| Smaller $a$ | 1 | 315,755 | 67/66 | −631510/67 | 2304/21373 |
| Larger $a$ | 1 | 151,745 | 45/46 | 60698/9 | 8243/74250 |

In this family $K=(61-15a)/(6a-2)$. For any positive number of repeats the observed zero forces $K=1$ and $a=3$ if one matrix is to explain both comparisons. This includes arbitrarily close changes. The advances give the reference matrix on every drive. Multiplying it by the **entire** input recovers all four turn counts exactly. This establishes agreement for that sampling rule. Other samplings giving that matrix are possible.

## Which volume did the entropy comparison hold fixed?

The every-entrance reading keeps the auxiliary O,U,B,W squared volume factor at $3/55$ and B's midpoint section at $64A_B^2=9/55$. In contrast the four actual readers get $S=(a+1+2K)/(55K)$. On the two closer drives this is respectively $1920/1943$ and $8243/8100$ of the reference. The paid matrix stays fixed, so on that ruler neither volume nor shape changes. The changes in entropy of the entrance samples remain genuine. Using those same frequency changes as a deformation of the paid geometry fails this comparison. The proper volume, choice of physical entropy and response to a freely moving probe remain open.

## Evidence

Use the Level 2 and two bounded Level 202 placements, both attachments and both priorities. The [replay](read.py) checks all 660 ordinary advances and the corresponding repeat operations. It reads the three full schedules and the separate 846-entrance control from signed books on all twelve openings. The two closer drives use finite composition of those transitions. Repeated circuits are dependent. No proper time is assigned to a circuit.

Run `python3 -IBS read.py` here. From the law directory run `python3 -IB openRSI/switch/control_path/control.py --native` with NumPy and a C compiler to compare every book and funding cut on the three schedules and control under both service traversals.
