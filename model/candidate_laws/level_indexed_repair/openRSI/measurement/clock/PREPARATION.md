# Which source weights suffice for a qubit description?

**2a · Private calibration on copies.** Three pairs compare first receipts. From five frequencies alone they can decide whether **every** assignment of signs passing the [two public tests](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/splits/README.md) gives a valid qubit state on the measured coordinates. This replaces the restriction to mixtures of nine specified distributions. It includes an example outside their hull. It does not establish that the repair law selects these frequencies.

The [independent sharp bound on the F preparations](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/splits/all_weights/README.md) obtains the same maximum and checks all 495 histograms at eight. We give an independent derivation, classify which sample denominators guarantee the bound, and check a different pooling control. The [split meter](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/split_meter/README.md) gives a public alternative to the private calibration on separate copies.

## Collect the five frequencies

Keep the [three-pair writer](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/README.md) in straight order. Compare the first incoming mask at each member of a facing pair. A mask of 7 gives a minus, 3 or 5 a plus. Record a split if the signs differ. The three yes answers have weights 1, 2 and 4.

| Buyer | Pair 1 | Pair 2 | Pair 3 |
|---|---|---|---|
| 1028 on complete Level 4 | 1566 and 1563 | 22 and 21 | 1074 and 77 |
| 32674306 on both Level 202 collars | 32674422 and 32674421 | 33363970 and 33360901 | 32676968 and 32676905 |

Use the [private readers](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/completed/PUBLIC.md#a-control-using-private-receipts) on calibration copies of the same source distribution. Keep their answers private. Disclosing one split can distinguish preparations that give the same public records. The buyer uses only the signs on its own first three receipts, separately for each question. A receipt dates an event for its owner. No common duration enters.

Require all splits to belong to $V=(1,2,5,6,7)$. Write $f_v$ for their fractions. No sign product enters $f$. For a channel that can see individual signs keep the [orientation check](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/ORIENTATIONS.md) as well. The private comparison supplies precisely the unsigned frequencies that the six orientation settings leave open. The comparison and its privacy are supplied laboratory arrangements.

## A sharp test with at most four numbers

At the buyer write $Z,L,R,D,M,B,C,N$ for the mean sign products at settings 0 through 7. First check $D=0$ and $B=C$. Put $z=Z$, $r=L-R$, $t=M-N$. For each ordered pair $(i,j)=(2,5),(6,1)$ define

$$
h=4(f_i+f_j),\qquad d=4|f_i-f_j|.
$$

Call the results $(h_x,d_x)$ and $(h_y,d_y)$. Set $m=\min(2f_7,h_x,h_y)$. Evaluate

$$
F(q)=q^2+\frac{(h_x-|q-d_x|)^2+(h_y-|q-d_y|)^2}{6}
$$

at 0, $m$ and whichever of $d_x,d_y$ lie in that interval. **The largest value is the greatest possible squared Bloch radius.** Hence the unsigned weights guarantee a physical qubit for every passing assignment exactly when this maximum is at most one. If it exceeds one, a particular assignment can still pass the radius test.

**Proof.** Let $w_v$ be the mass with positive initial product minus that with negative product at split $v$. The [sign inversion](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/splits/README.md#why-the-checks-suffice) uses only the support and the two public tests. With $x=r+t$ and $y=r-t$ it gives

$$
8(w_2,w_5,w_6,w_1,w_7)=(z+x,z-x,z+y,z-y,4z).
$$

Both sign masses are nonnegative exactly when $|w_v|\le f_v$. Reverse all products if needed so $z=q\ge0$. For either variable $a=x,y$ with its corresponding pair, the interval is

$$
[-8f_i-q,8f_i-q]\ \cap\ [q-8f_j,q+8f_j].
$$

It exists for $q\le h$. Including split 7 leaves $0\le q\le m$. The farther endpoint has absolute value $h-|q-d|$, obtained by taking the lesser of $8\max(f_i,f_j)-q$ and $8\min(f_i,f_j)+q$. The two choices of endpoint are independent. The squared radius $z^2+(r^2+t^2)/3$ equals $q^2+(x^2+y^2)/6$. This proves the formula at fixed $q$. Between consecutive listed points it is convex, so a listed point attains the maximum. Assign masses $(f_v\pm w_v)/2$, each shared equally across the four orientations of that sign product. This proves attainability, including zero frequencies. Rational data need only a finite census.

## Checks and controls

* The five sharp preparations and T each attain one. Maximizing $q$ is 1 on Z, 1/2 on L, R, M and N and 1/4 on T. The [timing preparations](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/../../../two_returns/orbit/source/DETECTOR.md) have the same unsigned frequencies as L. The first two pass at squared radius 2/3. The last two fail the public test at setting 3.
* Take two copies of every orientation with products minus, plus, minus, plus at splits 1, 2, 5, 6 respectively. Include each of the eight first-sign triples once at 7. This gives $f_v=1/5$ throughout. The earlier hull has $f_7\ge1/4$. The buyer gets **36 positive L answers in 40**, with the two public tests passing. The squared radius is exactly the maximum $64/75$.
* The [earlier control](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/PLAN.md) has one copy of each selected orientation and omits split 7. It passes both public tests and gives **16 positives in 16**. Its squared radius reaches $4/3$.
* The guarantee concerns one unsigned distribution at a time. Concentrating on split 1 or 6 alone forces all passing signed coordinates to vanish. With equal mass on both and a fresh choice of signs, $z=x=0$, $y=4$ is attainable and the squared radius reaches $8/3$. Mixing already certified signed preparations remains valid by convexity.

Run `python3 -IBS prepare.py`. The [check](prepare.py) reads the [original books](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/books.json.gz) at all 3,072 trials across both gate orders, compares the buyer and private readings, and tests both signs of ten preparations on three mounts. The two extra censuses reuse the measured instructions. It also compares the formula with independent vertex enumeration for all 210 unsigned histograms on six tickets. The counts are exact for the supplied census. A finite sample from an unknown distribution would need error bounds.

## When can the buyer pool two batches?

For positive integer split counts totaling $n$, allow arbitrary conditional sign fractions at each split. Exactly **5, 6 and 8** among $n\ge5$ guarantee the bound for every histogram after the two linear tests. The checker enumerates the cut positions of a sorted list. For $n=5,6,8$ the largest squared radii are $64/75,20/27,1$ respectively. Nine of the 35 histograms at eight attain one. For odd $n\ge7$ or even $n\ge10$ take counts $(1,k,n-3-k,1,1)$ with $k=\lfloor(n-3)/2\rfloor$. At $z=0$ choose $x=8k/n,y=8/n$. The squared radius is $32(k^2+1)/(3n^2)>1$ in both ranges. The counts specify unsigned weights, so an exact implementation can use several copies to divide the signs.

A controlled failure uses two batches of eight in split order $(1,2,5,6,7)$. Take counts $(1,2,3,1,1)$ and $(1,3,2,1,1)$. The largest squared radius after the tests is one for each. Give the first four splits products $-,+,-,+$ and the last split plus in the first batch and minus in the second. Use all four orientations for each ticket. **Each half now fails a linear test.** On the combined list both tests pass. The signed weights are $(-2,5,-5,2,0)/16$, so $(z,r,t)=(0,7/4,3/4)$ has squared radius $29/24$. All three buyers reproduce these readings. Certify each signed batch before mixing or check the histogram of the combined list. Mixing already checked preparations with unchanged signs preserves the bound by convexity.
