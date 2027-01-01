# Which work surveys can read the entropy change?

**2a and 2b · OPH-15 and OW-26.** On the Level 2 four-home experiment, observer 33 times the return of an inside record. Can the four observers predict its entropy contribution from the area they measure? **Three budgets suffice and two always leave an ambiguity** for the same dictionary on both clocks. Yet no single positive budget gives a section area that balances this entropy on both of two changes at fixed work volume. This holds separately at either outlet of 33.

[New signed purchases and funding runs](budgets.json.gz) · [Exact checks](budgets.py) · [Return measurement](README.md) · [Earlier exchange at budget 17](WORK_ANGLE.md)

[A second inside pair](MIXTURE.md) tests a common area calibration against a different comparison on precisely these marks. A positive mixture can fit one pair and fails to transfer.

## What changes at a mark

Use the same Level 2 mounting, seed 2026 with reversed priority. After six warm-up purchases, a circuit of 648 grants visits every one of the 54 recurrent settings with each of the four buyers three times. Pay one at a time and clear. At 33's terminal payment through outlet $c$ record the most recent numbered issues at 0 and 7 as the inside outcome. Each of 33’s two clocks gives 108 marks. At balance the two inside tables agree. Write $w$ for the number of occurrences of a particular outcome divided by three. Its probability is $w/36$ and its [price from recurrence](README.md#how-a-clock-measures-the-reference-price) is $K=\ln(36/w)$.

The eight new variations each exchange the first and last funders in one three-purchase block. The middle purchase, funded by 33, ends at its selected outlet. Both surrounding purchases end elsewhere. All numbered terminal payments, in order, agree with the reference. Funding totals, total work at each home and the final doors also agree. Only the one middle mark changes in the registered last-door records. The two orders use the same opening. Positions below count from one after warm-up.

| Outlet | Three funders in the first order | Starts of the two orders in the reference | $w$ on the two middle marks |
|---|---|---|---|
| 0 | 0, 33, 65 | 4, 10 | 2, 3 |
| 0 | 0, 33, 7 | 16, 22 | 3, 7 |
| 1 | 0, 33, 65 | 25, 31 | 2, 3 |
| 1 | 0, 33, 7 | 37, 43 | 3, 7 |

For each row mix the reference with the circuit changed at the first position for positive $t$, or at the second for negative $t$, using changed fraction $|t|$. Pool before computing entropy. The inside probabilities change linearly by moving $t/108$ from the first outcome to the second. For weights $w_1,w_2$ the [finite first law](RecordedFirstLaw.lean) gives

$$
 H'(0)=\frac{\ln(w_1/w_2)}{108}.
$$

The two-sided variation concerns these preparation frequencies. It needs no differentiable microscopic motion.

## Why varying the budget cannot give stationarity

On copies with the same working holdings and next doors, each home separately buys $n$ grants. Reconcile both sides of each payment. Read the [six squared work ranges](../../../../../work_area/README.md) in order 0–7, 0–33, 0–65, 7–33, 7–65, 33–65. Multiply by $3n$ to get integers $(x,y,z,t,u,v)$. For the midpoint cut separating 0 and 7 from 33 and 65 the area $A$ satisfies

$$
 64(3n)^2 A^2=4xv-(z+t-y-u)^2.
$$

Call the right side $B$. This uses the squared norm of the cross product of the opposite edges divided by 16 for the squared area. The signed surveys cover all 42 marked closing settings and $n=1,\ldots,18$, with 3,024 purchases. The replay verifies positive tetrahedral volumes throughout.

At either clock the three relevant settings in order of weights 2, 3 and 7 give the same six lengths up to cyclic permutation of the three leaves. The **whole distribution of work volumes** therefore stays fixed in both changes. The cut can change since it singles out 7. On outlet 0 the following are examples.

| Budget | $B_2$ | $B_3$ | $B_7$ |
|---|---:|---:|---:|
| 1 | 15 | 15 | 8 |
| 2 | 32 | 47 | 47 |
| 17 | 3692 | 3944 | 3692 |

A positive constant $\eta$ with $H'+\eta\langle A\rangle'=0$ on both changes requires $B_2<B_3<B_7$. **This fails at every positive integer budget.** Write the budget as $r+18k$ with $1\le r\le18$. An 18-grant purchase restores the working doors and holdings. The 18-grant vector is always $(30,30,30,36,36,36)$. Add $k$ copies to the measured vector at $r$. The cyclic permutation survives. To check additivity, put all the grants at the buyer initially. Paying out the first block as if the later funds were absent is still legal. Two legal clearing orders have the same counts. At the first issue that would exceed another complete list's count at a worker, that worker has paid equally often and received at most as much as in the cleared list, so it cannot pay. This comparison uses the fixed cyclic doors and counts an issued payment at its destination even if its receipt is pending. It bounds the counts in both directions. The quadratic coefficient in $B$ is common. For each residue and clock the replay exhibits one of the successive differences that starts nonpositive at $k=0$ and has nonpositive slope, by checking $k=1$.

Thus even replacing area by a nondecreasing function of that area at fixed volume leaves at least one absolute slope error of $\ln(3/2)/108$ or greater. The result tests this midpoint construction and this family of variations. A different physical volume condition could exclude the variations.

## Which joint readings do work?

Take the three $B$ readings at budgets **2, 8 and 10** on the same marked preparation. They give 39 distinct triples. Every triple selects just one $w$ on the entire measured support. For each of the 153 pairs of different residues, the replay finds two settings with unequal $w$ and identical $B$ polynomials at both residues. Equality at $k=0,1$ suffices because the leading term is fixed. This also covers taking the same residue twice. Hence two fixed budgets cannot do the job. The input is only the areas and their budgets. Giving the reader an outlet label, individual ranges or a volume would change this test.

Keep the three answers together. For example, take two equally weighted marks at outlet 0 from the census. These two choices of sample have the same separate distributions at all three budgets.

| First triple | Second triple | Corresponding weights |
|---|---|---|
| (64,831,1359) | (47,896,1511) | 2, 2 |
| (47,831,1359) | (64,896,1511) | 2, 7 |

This is a retrospective comparison of selected marks. The dictionary uses the balanced reference. It recovers the modular price for the [entropy differential](README.md#what-the-finite-theorem-now-gives), with the relative entropy correction for finite changes. It does not derive physical area, stress, or gravitational strength.

Run `python3 -IBS budgets.py` here. With the reference environment use `python3 -IB budgets.py --acquire` to repeat the nine funding runs and all survey purchases.
