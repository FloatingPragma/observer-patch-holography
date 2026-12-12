# Could different arm lengths give the three benchmark masses?

The [nine-site comparison](../arm_count/) gives the receiver at 1569394661 three labels with the same enclosed charge. The receiver could calibrate its work in two different ways. **Both fail on the central shortest-path trees of this camera.** How far the exclusion extends depends on how the receiver sets zero.

| Electric work rule | Tree size required by the three target integers | Available links |
|---|---:|---:|
| Sharp electric lines, any common zero and positive unit | One path of at least 3,476 links | 188 from the central shortest-path trees, 376 for any other root in this component |
| Same, allowing half a unit each way on 207 and 3477 | One path of at least 202 links | 188 on the central trees |
| Complete positive electric work, even if each label gives a spread of readings | At least 11,832 tree links, even allowing rounding | 10,152 on **any** tree in the component |
| Same, with integral electric readings in thirds of $e$ | At least 13,308 links for means, 17,937 for sharp lines | 10,152 |

The [benchmark](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L113) gives whole numbers. We use the light reading as one unit. The half-unit allowance is a sensitivity check. The absolute comparison allows any nonnegative common addition. A subtraction of reference energy needs the first comparison or a separate calculation. These are exclusions for one instrument. Neither work calibration is established as a rest measurement.

[Lean inequalities](ArmSpacing.lean) · [Exact checks of the cuts and enrolled contacts](check.py) · [Three-label count and physical preparation](../arm_count/)

## What changes from one reading to another?

Observers use matched copies. They identify a preparation by its parity records, read the signed electric flux at both ends of each contact and pool the squares, counting each contact once. Work is the resulting sum in thirds squared divided by 36. The field step and other dynamics are parked. No duration enters. On the central tree they get 49, 67 and 103 before division. The middle line is one third of the way up.

Write $ij$ for upper readings at $i,j$ on a local five-site arm. The two lists are

$$
a=(02,03,12,13),\qquad b=(01,23,04,14,24,34).
$$

On the right use $5,6,7,8,4$ for $0,1,2,3,4$. The labels $T_{00},T_{10},T_{01}$ use $aa,ba,ab$ respectively. Each product is uniform on its list for the electric measurement. The signs in the preparation matter to the parity reader. The square reader only needs the probabilities. The nine distinct weak owners carry five lowers, a total of $-15$ thirds. Fixed positive references supply twelve thirds inside the cut. Each weak owner has at most three ports.

Use one tree for the changes of flux. The common background may include real circulations. Moving an upper changes the signed flux by three thirds on the connecting path. Thus, with all other records held, the flux for $ij$ has form $F+v_i+v_j$. On a given link $v_i$ is three times a bit indicating the side of the cut, with orientation chosen consistently. Off the tree the flux is common. The first test requires a **sharp** reading, meaning the same total work for every word on a given list. The second test also covers the means of split lists.

## Any common zero for sharp lines

This calculation adapts the sharp tree comparison developed in the parallel nine-tag study to the whole-number benchmark. Hold the opposite arm at one of its four $a$ words. Let $A$ and $B$ be the works on $a$ and $b$. Add the squares for $01,23$ and subtract those for $02,13$. Repeat with $03,12$ subtracted instead. Then add $04,23$ and subtract $02,34$. Expansion cancels the common field and gives

$$
36(B-A)=\langle v_0-v_3,v_1-v_2\rangle
=\langle v_0-v_2,v_1-v_3\rangle
=2\langle v_0-v_3,v_4-v_2\rangle .
$$

Divide the first two products by nine. A link contributes $(0,0),(1,1),(0,-1)$ or $(-1,0)$. The three nonzero possibilities split sites 0 to 3 into different pairs. A tree permits only one such split. Cutting a second link within either side keeps the opposite side together. Equality of the sums therefore leaves only the positive split or no split. The sum counts links shared by two paths. The last product forces that number to be even, say $2d$. The gap is $d/2$.

After sorting, the three distinct works are $A,A+p/2,A+q/2$ for positive integers $p<q$, and one path has at least $2q$ links. This includes the symmetric case $p=d_L,\ q=d_R$ when the left forks are closer. Changing a common unit and zero preserves the fraction $p/q$. The literal fraction $206/3476=103/1738$ requires $1738$ to divide $q$. Even with rounding,

$$
\frac1{17}<\frac{411}{6953}\le\frac p q
\le\frac{413}{6951}<\frac5{84}.
$$

Both $17p-q$ and $5q-84p$ are positive integers. Therefore $q=84(17p-q)+17(5q-84p)\ge101$. As a positive control, $6/101$ with a heavy reading of 3477 gives a middle reading of $20957/101$, inside the rounded interval. This only checks the arithmetic. The rounded test alone leaves some trees rooted away from the centre undecided.

## Complete electric work, including means

Use raw sums $X,Y$ before division by 36 for any two labels. Two bounds come from different parts of the measurement.

**Every label costs at least 21.** Write each expected square as the square of its mean plus its variance. Call the two sums $M,V$. The variance is the spread in readings on fresh copies. Contributions from independent choices add even on a shared path.

To bound $M$, give weak owners weights $w_i$ and all other owners zero. Write $q_i$ for the mean magnitude of the negative charge in thirds. Summing flux times weight drop over contacts gives $\sum_i q_i w_i$ by the local charge readings, choosing the inward sign. For a flux mean $m$ and weight drop $w$, $m^2\ge2mw-w^2$. Thus

$$
M\ge2\sum_i q_i w_i-\sum_{ij\text{ linked}}(w_i-w_j)^2.
$$

* On $T_{00}$ the eight paired owners each have mean charge magnitude $3/2$ and owner 4 has 3. Use weights $3/4$ and 1 respectively. The first term is 24. If $k$ of the four pairs occupy adjacent sites on the tree, the second term is at most $33/2-9k/8$. Indeed, counting three ports per owner gives $33/2$ and each direct pair removes twice the product of its weights. Each independent choice of an upper in a pair adds variance $9/4$ on every path link. Total path length with multiplicity is at least $8-k$. Hence $M+V\ge24-33/2+9k/8+9(8-k)/4\ge21$.
* On either other label the mean magnitudes are four 2s, four $3/2$s and a 1. Use $w_i=q_i/3$ to get $M\ge\sum_i q_i^2/3=26/3$. Every cut separating the five $b$ sites contributes at least 2 in variance from that list, checked on all 30 nonconstant cuts. Their connecting tree has at least four links. The two other pairs contribute at least $2(9/4)$. Again $M+V\ge21$.

**One link limits the separation.** Write $u,v$ for the mean and variance of the variable flux $3\sum_{i\text{ upper}}\mathrm{bit}_i$ on the first label, and $U,V'$ on the second. On each of the $2^9$ cuts and six ordered choices of labels the exact check gives

$$
V'-49v+\frac{49}{48}(U-u)^2\le\frac{73}{12}.
$$

This is the maximum of $(F+U)^2+V'-49((F+u)^2+v)$ over a common real reference $F$, by completing the square. The multiplier 49 is a choice of inequality that trades off the two terms in the bound. It makes no change to the recorded works. The control with site 4 alone on one side, $u=12,v=0,U=10,V'=2,F=-289/24$, attains the bound on one link.

For $N$ tree links this gives $Y-49X\le73N/12$. Common off-tree work only lowers the left side. The rounded heavy comparison on $sX+b,sY+b$ with $s>0,b\ge0$ implies $Y\ge3476.5X$. Combining both bounds requires $N\ge11832$. With the camera limit $N\le10152$ the ratio is at most $49+73N/(12\cdot21)\le20929/7$, about **2,989.86**. No family ordering was assumed.

### When every flux is integral in thirds

Here $Y-5X\le6N$. The same one-link check uses multiplier 5 and evaluates the two integers bracketing the maximum of the quadratic. On each link $m^2\ge |m|-1/4$, with $m^2\ge |m|$ wherever the flux is constant. The sum of absolute means is at least 15 by summing the nine weak owners' charge readings. Thus a varying pair contributes at least $9/4-1/4=2$ per path link above this bound. A varying $b$ cut contributes at least $2-1/4=7/4$. Overlap only makes this estimate conservative. This gives at least $15+4(2)=23$ on $T_{00}$ and $15+2(2)+4(7/4)=26$ on the other labels.

If all three are sharp, $T_{00}$ is lowest by the gap proof. Flipping one of its pairs preserves the squared sum, so $6D+9L=0$ for an integral oriented sum $D$ along a path of length $L$. Hence every pair path has even length at least two and $X\ge15+8(2)=31$. Substitution gives the two integral limits in the table.

## Replay and limits

The [portable camera](https://github.com/muellerberndt/large-defect-collider/blob/d77b91f6e8ba0f9f39514f90c9905ca03cfd00b6/docs/LSS/data/player-electric/row9.json) comes from release 20261203-electric-seams-v1, run level202-r3000, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. Of 10,210 owners, 10,153 are connected to 1569394661 by reciprocal contacts with nonzero service rank. The maximum shortest distance from this owner is 94, measured in links. Every shortest-path tree from this owner therefore has diameter at most 188. Every other root in this component has radius at most 188 by way of this owner, hence tree diameter at most 376 on shortest paths.

Run from the research repository with Python 3 and the adjacent Collider. The optional manifest check compares both camera source digests to the mounted release.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_11/arm_spacing
cam=../large-defect-collider/docs/LSS/data/player-electric/row9.json
python3 -B "$d/check.py" "$cam"
run='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r3000'
python3 -B "$d/check.py" "$cam" --manifest "$run/manifest.json"
proof="$PWD/$d/ArmSpacing.lean"
(cd Lean && lake env lean -DwarningAsError=true "$proof")
~~~

Lean proves the arithmetic implications, square inequalities and parity statement. The Python checks cover the finite cut identities and camera counts. The path and charge arguments above connect them. The camera and central comparison were known before this analysis. The bounds leave open other preparations, a different detector, additional label-dependent work, a larger region and changes of flux that use more than one tree. They supply no free rest comparison or family identity.
