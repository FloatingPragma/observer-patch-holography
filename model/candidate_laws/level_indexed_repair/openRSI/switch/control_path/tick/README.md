# B's clock can supply the missing entropy

**2a and 2b · Level-indexed repair v0.1.** On the same four-reader comparisons, B can preserve its answer and make the conditional entropy agree exactly across six settings. B reports its last door and, only when that door was the exit, a coarse reading of its own receipt clock. The required **extra exit entropy above either arm is forced** under the assumptions below. The grouping of ticks was designed to realize it. The repair rule does not select that grouping.

[Prediction](PLAN.md) · [Long release](books.json.gz) · [Acquisition](acquire.py) · [Proof checks and replay](read.py) · [What P distinguishes](../prior/README.md)

## A necessity test using both attachments

Start with [the fixed-section test](../CALIBRATION.md) on each of the twelve openings. Keep A,B,C fixed and attach D alternately to A and C. U is the neighbour of B without D. W is the neighbour with D. Write $N$ for U and W's last numbered doors at A's entrance. L goes to U, R to W and E is B's exit. The replay confirms that **the numbered doors at B stay the same while L and R swap**.

At a particular fixed $N$, [P's earlier replies](../prior/README.md) distinguish all three B answers. Require a register $O$ sufficient to reproduce that door decision perfectly without further side information. Make the following additional assumptions.

* Given B's numbered door the output law is common across both attachments, all neighbour reports and all settings. The law here is a distribution for a classical register or a density matrix for a quantum memory.
* Use the full register entropy conditional on $N$ in nats. For each attachment require that the reference is a maximum against the four-, nine- and 148-sweep drives. This is necessary for a saturated ceiling if the proposed section and volume stay fixed and those changes are allowed. **No equality is assumed between different settings.**

Perfect decoding requires mutually disjoint supports, or orthogonal supports in a quantum description. Indeed the effect identifying a door must act as identity on that support and vanish on the other two. Write $x,y_L,y_R$ for the three output entropies in order E,L,R. Put $K=6\ln(3/2)$.

The conditional register entropy equals the conditional door entropy plus the mean of these three extra entropies. The [measured menus and arm frequencies](../CALIBRATION.md) at $\Delta=3/55$ therefore give
$$
 \delta H=\frac{\Delta}{3}\big[
  (x-K+y_L-2y_R)\,\delta a+(x-K+y_R-2y_L)\,\delta c\big].
$$
Here $a,c$ are the two diagram parameters inferred from the selected exit frequencies. The four sweeps have $(\delta a,\delta c)=(-1/3,1/3)$. They require $y_R\le y_L$. The other attachment gives the reverse. Write their common value as $y$. The nine- and 148-sweep settings have $\delta a+\delta c=1/9$ and $-1/90$ respectively. Both signs can meet the maximum requirement only when
$$
 \boxed{x-y=6\ln(3/2).}
$$
Conversely this equality and equal arm entropies make the change zero throughout the family. The reference values themselves need not agree by assumption. An exit using at most eleven symbols or dimensions fails even with noiseless arm outputs, since $\exp K=729/64>11$. Twelve exit dimensions and two distinct arms suffice with unrestricted probabilities. A distribution on twelve symbols continuously interpolates from a point mass to entropy $\ln12$.

## A deterministic reader of B's book

Use no extra randomness. At each cut B sees its own receipt count $T_B$ since opening, including priming. Only an incoming payment advances it. Keep the numbered door. If it is E, also report the bin of
$$
 r=\lfloor T_B/27\rfloor\bmod729 .
$$
Group residues in order from zero into consecutive bins of sizes
$$
 128,128,64,64,64,64,64,32,32,32,16,16,8,8,2,2,2,1,1,1.
$$
For a uniform phase these sizes $n_i$ give $\sum n_i=729$ and $\sum n_i\log_2 n_i=6\cdot729$. Hence $x=\ln729-6\ln2=K$ and $y=0$. For the allowed menus LE, ER and LER the register entropy is always $\ln(27/4)$. For E alone it is $K$. The last case occurs on a fraction $3/55$ of the readings. All settings therefore give
$$
 H(O\mid N)=\ln(27/4)+\tfrac3{55}\ln(27/16)=1.93808331\ldots .
$$

**Resolution.** With noiseless arms and a deterministic partition of $M$ equally likely exit phases, exponentiating $Mx=MK$ gives
$$
 M^M/\prod_i n_i^{n_i}=(729/64)^M .
$$
Counting factors of 3 forces $3^6$ to divide $M$. At $M=729$ every nonempty cell size must be a power of two since the product in the denominator must equal $2^{6M}$. The [reader](read.py) exhausts the possible sizes in descending order, subtracting size and size times exponent at every step. Twenty bins are minimal **at this resolution**. Permuting the phases can keep the same entropy. Moving just one phase from a 128 bin to the other lowers $x$ strictly and the 148-sweep entropy then exceeds the reference.

## What was measured

On bounded Level 202 take T,Q,P,A,B,C,D at 6,19,8,3,0,5,10. Use seed 1477 and ordinary priority. T gets 760,000 extra units once. A received 43,405 payments from P with every previous trip cleared. Both native service traversals agreed. The independent [seven-book replay](read.py) checks the payments and matches B's count to each cut.

Keep entrances 82–40,176 inclusive. At every corresponding position in consecutive 55-entrance tours B's book advances by 27 receipts. **All 55 positions visit every phase exactly once.** All 24 exit positions give the predicted twenty-bin histogram separately. Omitting the last tour leaves only 728 readings at each position. The acquisition is a direct check on the reference opening with D at A.

## Transfer to the controlled drives

The extension uses the [cleared transitions](../partitions/README.md). At each corresponding position of a periodic drive the four last doors agree. Every ordinary tour adds 24 B receipts with D at C and 27 with D at A. Each five-grant repeat makes B issue three times. One unit is an external grant, so **only two receipts** are added. The native drive schedules make several sweeps. Placing all repetitions together for each of the 55 groups gives the same door histogram with a different clock stride.

| Setting | A entrances | Ordinary sweeps | B receipts, D at C | B receipts, D at A |
|---|---:|---:|---:|---:|
| Reference | 55 | 1 | 24 | 27 |
| Four | 330 | 4 | 316 | 328 |
| Nine | 990 | 9 | 1206 | 1233 |
| Interior | 9900 | 148 | 7072 | 7516 |
| Four grouped | 330 | 1 | 574 | 577 |
| Nine grouped | 990 | 1 | 1894 | 1897 |
| Interior grouped | 9900 | 1 | 19714 | 19717 |
| Smaller $a$ | 315810 | 1 | 631534 | 631537 |
| Larger $a$ | 151800 | 1 | 303514 | 303517 |

The first four rows use the signed payment replays, including counts of B's grants on the driven rows. The remaining rows use composition. For every stride $q$ the divisor $\gcd(q,27\cdot729)$ divides 27. Across $27\cdot729$ cycles, adding $q$ visits every member of a single residue class modulo that divisor equally often. Every 27 consecutive counts contain equally many such members. Thus each corresponding position gets every phase 27 times, independent of its initial clock value. This suffices for the same output distribution conditional on each door and neighbour report. It is a finite counting prediction with sufficient funding and records. The long driven schedules have not been expanded in the native implementation.

## What is still open?

This demonstrates balance of a calibrated **reading** on the specified family. It does not derive an entropy optimum over all physical variations. Changing the drive changes the weighting of observed last doors. Whether these frequencies determine a common proper volume and area must be checked independently against paid response and range. The chosen bins and clock resolution are inputs. No gravitational response follows yet.

There is an independent control on that interpretation. On each [supplementary repeat](../partitions/read.py) all four readers pay once through each of their three doors. Each gains one complete turn. Differences of turn counts over a drive are therefore the ordinary differences times the number of sweeps. Ratios of those differences stay fixed while the frequencies of last doors change. A volume inferred from the frequencies needs a separate test against the response measured with these paid turns.

The [full paid comparison](../../../../experiments/tidal_shape/reply_area/four/turns/README.md) makes the discrepancy measurable. The turn combination $3t_D+t_W+2t_U-6t_B$ is zero. Using every entrance to price the same inputs predicts a nonzero value on all five drives. The O,U,B,W volume factor stays fixed while the U,B,W,D factor changes. Selecting only ordinary advances restores the paid response. Under that selection the door census already agrees across drives and this argument no longer forces the extra exit entropy.

The register reproduces the B answer decoded from P. [The same answer can occur with different P histories](../prior/README.md#predicting-ps-actual-word-needs-more-information). A physical description must keep those separate records available where they can be compared. Nothing in the calculation reverses or replaces them.

Run `python3 -IBS read.py` and `python3 -IBS ../partitions/check.py`. With NumPy and the native compiler run `python3 -IB acquire.py` to check the long release against the archive.
