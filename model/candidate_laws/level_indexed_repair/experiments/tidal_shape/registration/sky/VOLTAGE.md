# Can the observers still detect a source after the last payment?

**2a and 2b · OW-26 and OW-27 calibration · bounded Level 202, opening 1486.** Move funding between 10 and 3. Observers 19 and 40 can measure the effect on their own receipt counts. They can also exchange roles with 10 and 3. The two experiments give the same response per unit. A fresh probe distinguishes a change of 103 but loses the distinction at 104.

## Which readings change

Use the [288 two-reading preparations](../../../../openRSI/clock/returns/MENU.md). Each observer keeps its signed sequence of issues and receipts. Match priority, shift, route and thresholds and change the command. Call the history with the extra unit at 10 positive and the other negative. Compare **positive minus negative**. The opening transfer from 3 to 10 on the second route stays in both books. No technical step count sets a duration.

At the archived cut, all 144 pairs differ on just one of 16 internal directed totals. The counts on 10 to 3 and back read (51,51) versus (50,51). Consider a proposed static voltage for each bond using just that bond's two totals, with an arbitrary fixed function at each bond. The other five bonds on the loop 10, 23, 38, 21, 8, 3, 10 keep both counts. The drops sum to zero, so the function at 10 to 3 must give both pairs the **same** drop. With loop error at most ε in each history their difference is at most 2ε. Instruments using more of the history remain possible.

Continue to clearance. From that point use separate copies. Let D be the final difference in grants at 10, with the opposite difference at 3. The original contrast has D = 1. For 103 and 104 add 102 or 103 more units at the original extra site. For 0 and −104 add 1 or 105 at the other site. Clear each copy. In station order
$$
 U=(19,8,21,38,23,10,3,40)
$$
the measured differences in issue counts are the following in **every** pair.

| D | Issues in order U | Same next door everywhere? |
|---:|---|---|
| 0 | 0, 0, 0, 0, 0, 0, 0, 0 | Yes |
| 1 | 0, 0, 0, 0, 0, 1, −1, 0 | No |
| 103 | −12, −36, −9, 9, 36, 86, −87, 12 | No |
| 104 | −12, −36, −9, 9, 36, 87, −87, 12 | Yes |
| −104 | 12, 36, 9, −9, −36, −87, 87, −12 | Yes |

At 104 the **receipts** change by −12 at 19 and +12 at 40. At 103 those two readings alone look identical to 104.

## Why the answer follows from the first three issues

The [replay](voltage.py) checks every issue against the three repeating destinations at each station. Internal contacts run both ways. Count each exit to collector 42 separately. Write
$$
 (Lh)_u=3h_u-\sum_{v\ \text{on the three doors of}\ u}h_v,\qquad h_{42}=0.
$$
The quadratic form is the sum of squared differences on the eight internal bonds plus one squared endpoint per exit. Every component has an exit, so L is positive definite. If the issue differences are whole turns, dividing them by three gives h. Counting the two ends of each transfer forces $Lh$ to equal the difference in grants.

**The converse holds here.** Take two legally cleared histories with the same door cycles and initial phases and at least one issue at each station in both histories. Suppose their grant difference is $Lh$ with h integral. From the first issue counts subtract $3h$. Extend cumulative destination counts periodically backwards if needed, subtracting one payment per door for each removed turn. These adjusted counts now obey the second balance.

Consider the stations with adjusted counts above the second counts. Each has a positive surplus of outgoing payments. The others can contribute only zero or negative differences on each door. Summing balance over the positive set forces every surplus payment to stay inside it. In particular the last actual issue in the first book at each of those stations stays inside, since adjustment by whole turns preserves its destination. A recipient of that payment must issue again after receiving it to clear under the retain-one rule. Following these last issues would require a later and later issue in a finite history. This excludes any positive set. Exchange the books and negate h to exclude deficits too. Only causal order was used.

Here
$$
 H=(-4,-12,-3,3,12,29,-29,4),\qquad LH=104(e_{10}-e_3).
$$
The unique candidate is $h=DH/104$. Since 3 and 104 are coprime, 104 is the smallest positive D giving whole turns everywhere. The **net** change across 10 to 3 is $29-(-29)=58$, also the sum along the other arc. The squared differences including exits sum to $104\cdot58=6032$. This is a dimensionless check on the books.

## Exchange the source and receiver

After each 103 and 104 clearance give 26 new units to 40 on one copy and 26 to 19 on another. Subtract the run funded at 19. Use the complete books in the proof, so even a station silent on the last segment has an earlier issue. The common prefix cancels. In order U,
$$
 K=(-10,-4,-1,1,4,1,-1,10),\qquad LK=26(e_{40}-e_{19}).
$$
Again 26 is minimal, since one entry has magnitude one. On each of 576 backgrounds the **new** receipt differences at 10 and 3 are +3 and −3. The two measurements agree after dividing the receipt contrasts by three issues per turn and by the applied grant contrast,
$$
 \frac{12-(-12)}{3\cdot104}=\frac{3-(-3)}{3\cdot26}=\frac1{13}.
$$
This reciprocity follows from symmetry of L. Both sides were measured separately.

Now keep the new sponsor fixed and compare positive and negative histories. At 104 the difference in total grants is still $LH$. Thus the same proof gives exactly the old issue differences. Subtract them. **All subsequent door counts agree** for any common additional grants to these stations brought to clearance, provided the working contacts, cycles and retain-one rule stay the same. Inductively this holds for common experiments chosen from those new counts alone. Observers still have their old records.

At 103 the next door at 10 differs by one place. Either new sponsor must produce a fresh issue there. The sponsor makes at least 26 payments. Its relay, 8 or 23, gets at least eight and sends at least two back. The sponsor therefore makes at least 28 and the relay at least nine. Each of the relay's two other neighbours gets at least three and pays through each door. This reaches 10 directly from 23 or via 3 from 8.

**Result.** At 103 the new **totals at every door still agree** in all 288 comparisons, but 10's first new payment goes to 3 in the positive history and 23 in the negative. At 104 the new signed sequences of all eight observers agree entry for entry in all 288 comparisons. Equality of order here is measured for the specified probes. The general proof above covers totals. Observers can distinguish a lasting local difference from an earlier purchase by asking where the next payment goes.

Run **python3 -IBS voltage.py** here. To repeat the native experiment run **python -IB drives.py** in the model environment. The [acquisition](drives.py) verifies the original readings first, clears the residual payments, then checks both service orders against each other and the archive. In row order each [continuation](drives.json.gz) contains the clearance suffix, the four separate grants in order 0, 103, 104, −104, then the four probes in order (103,40), (103,19), (104,40), (104,19). Each segment holds eight signed words in order U. The grant times are part of the preparation.

## What a voltage in the plane could predict

One further measurement would give these comparisons physical meaning. At the same two stations, compare reversible work for opposite signed test charges with local background work subtracted. Use a common charge calibration, translate work to observer 19's units, check the other path around the loop and bound drift, loading and contributions from supports. Record the result during the preparation used for the gravity test. A change in integrated payments can survive in memory after the local response has disappeared.

For example, if such an independent calibration established a change of at least $58\nu$ in voltage between the two preparations, at least one would have absolute drop at least $29\nu$. One needs the baseline to assign it to a particular preparation. The counts establish neither a positive conversion ν nor a static voltage.

**Conditional prediction.** Use the [normal survey](NORMAL.md#a-source-reading-sufficient-for-three-predictions) with its static reflection symmetry, Einstein balance, calibrated coupling $\kappa>0$ and test motion. Write $\ell$ for radar range measured by 19. Let x run between two stations along a straight distance d in the survey plane. Assume a regular static electric potential V in 19's units on the rectangle $0\le x\le d$, $0\le\ell\le L$. Choose sign so that
$$
 V_x=Na E_x,\qquad V_\ell=N^2 E_z .
$$
In local orthonormal units require the following bounds, including all other sources, supports and uncertainties,
$$
 \kappa\rho+\Lambda\ge\kappa E_x^2/2,\qquad
 B=\kappa(\rho+p_x+p_y-p_z)/2\ge\kappa E_z^2 .
$$
They hold for the indicated Maxwell contributions with nonnegative residuals. Allow the electric components to change direction. Let $\delta>0$ be a certified lower bound on $\sqrt\kappa\,|V(d,0)-V(0,0)|$.

Set $w=\log N$, $q=-Na'/a$, where primes are proper normal derivatives and dots here denote radar derivatives. By the balance equations,
$$
 \ddot w=N^2 B+q^2,\qquad
 \dot q=\dot w q+\tfrac32 q^2+\tfrac12 N^2(\kappa\rho+\Lambda).
$$
Both $\dot w$ and q start at zero and remain nonnegative, so $a\le1$. For any $0<s<L$ set $A=\dot w(s)$.

* If the normalized absolute drop stays at least $\delta/2$ through s, at each depth some x gives $\sqrt\kappa\,Na|E_x|\ge\delta/(2d)$. The geometry is independent of x. Hence $\dot q\ge\delta^2/(16d^2)$ throughout. Integrating $\ddot w\ge q^2$ gives $A\ge s^3\delta^4/(768d^4)$.
* Otherwise the normalized potential at one endpoint changes by at least $\delta/4$ along the normal before s. Cauchy's inequality, $w(\ell)\le A\ell$ and $\int_0^s\kappa N^2 E_z^2\,d\ell\le A$ on that side give
$$
 \delta^2/16\le A\int_0^s e^{2A\ell}\,d\ell=(e^{2As}-1)/2 .
$$

Thus **one planar drop** suffices under these hypotheses, even without knowledge of its continuation off the plane. Put
$$
 c=\min\left\{\frac{s^3\delta^4}{768d^4},\frac{\log(1+\delta^2/8)}{2s}\right\}>0 .
$$
At L, convexity gives $\dot w(L)\ge c$ and $N(L)\ge\exp((L-s)c)$. The [release and optics equations](NORMAL.md) give three readings.

* At release from rest the inward radar acceleration measured by 19 is at least c.
* A supported receiver's pulse interval divided by 19's send interval is at least $\exp((L-s)c)$.
* For an oblique ray reaching that depth the ratio of received to sent sines of the angles from the normal is at least the same factor.

The [free return deadline](../../../../openRSI/clock/returns/APEX.md#a-reading-on-only-part-of-the-slab) uses just convexity and this slope bound after s. Its speed, free motion and coverage requirements still apply.

**Controls on the implication.** On $|z|\le1/4$ take $\sqrt\kappa V=x/2$, $a=\cos z$, $N=\cosh z$. The required totals are $\kappa\rho+\Lambda=2-\tan^2 z$ and $B=1-\tan^2 z$. They exceed $1/(8N^2a^2)$ and zero respectively, with residual stresses allowed. Keep V but take $N=a=1$. The density bound fails and there is no fall or clock shift. Keep $a=\cos z$ and set $N=1$. The density bound holds but $B=-\tan^2 z$ fails the second bound away from the plane. Again both readings vanish. These examples test the implication, with sources assigned by balance.

The experiment measures a reciprocal transfer response. Establishing a voltage or an independent stress bound for those same observers, the physical geometry, the coupling and the balance remains open. The local inequality alone gives no radial inverse-square law or astronomical bending angle.

[The same books](MASS.md) give a separate energy test using the changes at 10 and 3 that observers 19 and 40 can enclose between two receipts.
