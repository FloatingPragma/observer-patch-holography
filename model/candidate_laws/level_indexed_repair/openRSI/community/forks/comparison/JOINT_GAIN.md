# Joining two entropy measurements at fixed local volumes to first order

**2a and 2b · OPH-15, OW-26 and OW-27 calibration.** Reuse [DENSE](DENSE.md), [TOGETHER](TOGETHER.md) and [FRAMES](FRAMES.md). Level 2 seed 1492, 14 million extra units at 58, same seventeen workers. Each completed trial starts with a grant to 33 and gets one vote. Match 38's replies to 33 by ordinal. A turn is three issues on that observer's own book.

**Result.** No fixed nonnegative weights on the local work traces can make their sum stationary with the joint entropy, even with a nonnegative subtraction for their shared mark, if both A47 and D47 are stationary references. Even fixing both local volumes to first order leaves a test. A different price, read from the five contact marks, works exactly on the uniform family. The difference is conditional mutual information. These are work variables and Shannon entropies. Neither the physical area nor a source of free acceleration is identified.

## Why adding the local readings changes the question

Let A and B denote the last doors at 33 and 38. Let Y be the four exterior inward bits, with i and j inward on the two sides. Score the two last doors given Y. When the legal assignments are uniform given Y, the entropy at 33 in MASKS is H(A given B,Y). Indeed only the inward bits at its two exterior tips and the bit B=33 forbid a choice at 33. Extra detail in B,Y cannot affect the remaining uniform choices. Likewise the local score at 38 is H(B given A,Y). Therefore

    H(A,B | Y) = H33 + H38 + I(A;B | Y).

The local scores and the joint score refer to different information. No identification with a gravitational matter entropy follows from the combinatorics. Let T33,T38 be the mean numbers of local marked contacts and V33,V38 the probabilities of all three local marks. With L = ln(3/2), each local score under conditional uniformity is

    Hk = ln 3 − (Tk−1)L + Vk ln(3/4).

This follows by counting zero, one or two inward replies. At fixed volume the local gain for trace is L if the trace varies. This corresponds to 3L/(4π) if the area proxy is the integrated squared supporting distance.

## An exact joint price

Let n=i+j equal the number of distinct marked contacts minus two. Let S be the shared mark indicator, V the sum of the two local triple indicators, U the indicator that all five are marked. Under uniformity the legal count and conditional means are

    Z = (3−i)(3−j) − 1
    s = E[S | Y] = (4−n)/Z
    v = E[V | Y] = 1[i=2] + 1[j=2] + (1[i=1]+1[j=1])/Z.

For example a local triple with just one inward tip requires the opposite centre to point here, and then the local door is unique. The five possible rows in 1,n,s,v,U have full rank. They fix the following identity exactly, with expectations over trial ends.

    H(A,B | Y) + c_n E n + c_s E S + c_v E V + c_u E U = K.

Read each row below as the dot product with (ln 2, ln 3, ln 5) divided by three.

| Quantity | ln 2 | ln 3 | ln 5 | Approximate |
|---|---:|---:|---:|---:|
| K | 20 | 9 | −10 | 2.55202503 |
| c_n | 13 | 0 | −5 | 0.32124126 |
| c_s | 22 | 18 | −20 | 0.94516697 |
| c_v | −31 | −9 | 20 | 0.27122835 |
| c_u | 21 | 9 | −15 | 0.10067757 |

Check each row of the legal count by substituting ln Z for the entropy and s,v for S,V. All prices are positive. The identity holds for D1, D47, F and A47. At fixed local volumes, the extra all-five reading still matters. The coefficients are unique in this affine family when required on all five exterior classes.

**Control.** With arbitrary conditional assignments use s,v computed from Y in place of actual S,V. The deficit from K then equals the conditional relative entropy to uniformity by TOGETHER. It vanishes to first order at any positive uniform reference. Keeping the raw S and V without the uniformity premise is unsafe. D2 and D47 have the same branch rates and hence the same predicted work matrix. Their measured contact frequencies differ. On D2 the raw left side exceeds K by between 0.0000842498098 and 0.0000842498099 nats. There is no universal raw ceiling on those five counts.

## A simultaneous first variation

Write x=r96, t=r37, q=r35=144/329. With b=1/(3−q−t), put

    c = r0 = (3−x−b−5xb)/(1+5x+5b−15xb),   a = 1/(3−x−c).

At 33 use rates (x,b,c). At 38 use (q,t,a), eliminating 33 in the same work matrix. With elementary symmetric expressions e1,e2 on the three odds r/(1−r), each centre has

    D=3+2e1+e2,   V=e2/D,   T=2+V−3/D.

Here V is a determinant proportional to squared work volume in the chosen interpretation. These formulas agree with the local contact counts in the two archives. The choice of c gives V33=1/5 identically. At A47 take (x,t)=(25/64,19/47), and at D47 take (16/41,20/47). At both, ∂x V38 is positive. In each neighbourhood use the smooth curve with V38 fixed at *that* reference, differentiating with dt=1 and dx=−∂t V38/∂x V38. These are two separate stationary-reference tests. They do not require equal V38 between A47 and D47.

DENSE gives a dense family in (x,t) here, with a product census on all four tips before discarding illegal assignments. It uses supplied schedules and adequate storage. Approximate points at offsets ±1/m along each curve within m⁻² by those schedules. Every finite member has V33=1/5, and V38 differs from its reference by O(m⁻²). The derivative of V38 is zero in the limit. This establishes the simultaneous tangent in the closure. The finite pairs need not agree on both volumes.

For each Y multiply the four Bernoulli weights by Z and normalize. Differentiating the resulting expectation of ln Z gives the following changes. The replay uses rational derivatives and bounds each logarithm by the positive series for twice atanh.

| Reference | dHjoint | dT33 | dT38 | d E S | dI |
|---|---:|---:|---:|---:|---:|
| A47 | −0.84877343 | 3.53845602 | −0.04965930 | −0.35323363 | 0.56581191 |
| D47 | −0.80945895 | 3.39343023 | −0.03390366 | −0.35107376 | 0.55271186 |

At **either** reference, keeping the local gains L gives a strictly positive residual dI in the joint variation. Subtracting a nonnegative fraction of the shared mark from the trace sum increases this residual. Thus counting the shared mark just once does not repair the mismatch.

Even granting two independent positive gains g and h, joint stationarity for g T33 + h T38 would require

    A47     g − 0.01403417304 h = 0.23987112458
    D47     g − 0.00999096963 h = 0.23853708205

to the shown precision. Subtraction forces −0.329947 < h < −0.329946. This excludes that universal positive additive trace account if both are required to be stationary. It leaves one reference alone with free gains, and other information choices and geometric calibrations open.

More generally subtract p E S, with p nonnegative, from the weighted traces. Write k = −dT38/dT33 and q′ = −d E S/dT33. The two equations now have left sides g − k h + q′ p. The rational replay checks k_A > k_D > 0 and 0 < q′_A < q′_D. Subtracting the D equation from the A equation gives a nonpositive left side for h,p ≥ 0 and a strictly positive right side. Unknown positive gains for the two local traces and a shared subtraction cannot solve both.

[The crossed purchases](CROSSED.md) offer a separate, stronger test when mixtures of schedules are allowed. Their first change at D47 preserves the two local report tables and the all-five frequency, yet changes the joint entropy to first order. No differentiable cost of those readings alone can then restore stationarity even at that one reference. The uniform conditional identity above does not extend to these variations. [Four rates and eight unsigned frequencies](OUTER.md) suffice to recover the distribution on that menu, including its departure from uniformity.

The missing comparison for OPH-15 is an independent spatial boundary measurement at fixed proper volume on the same releases. Agreement of the information counts alone cannot identify that boundary. Run `python3 -IBS joint_gain.py` for the [exact checks](joint_gain.py).
