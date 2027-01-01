# Can two changing returns keep the same mean?

**2a and 2b · q97, moved A and B · both priorities at 27.** The [later fork](../fork/PROOF.md#three-returns) gives equal round trips at 186 through 145, 149 and 233 in the experiment with extra funding. Transferring just the mean of the latter two relative to the first predicts the 3/5 split at 233. **One earlier clock hypothesis misses that mean by only 1/13, yet it requires a change exceeding 11/13 on one return.** The distinction matters if load changes handling.

## Compare the returns separately

Use the [expanded delay assumptions](../EDGE.md) on the original records, with no transfer between A and B. Normalize the three earlier round costs through 145, 149 and 233 to $(1,x,y)$ in units $R=[7,8]_{186}$. As in the fork proof a round cost is the sum of the two directed delays between intake closes. The old books need not contain an immediate two-leg path. The matched path inside 233’s return gives

$$
\frac{[11,12]_{186}}{R}=2+x,\qquad
10(1-f)=2+x+y,\qquad
f=\frac{[3,4]_{233}}{[3,5]_{233}}.
$$

Thus 186 can infer $x$ from its own two intervals. Combine that reading with 233’s fraction to obtain $y$. No shared clock origin is required. The mean $\mu=(x+y)/2=4-5f$ gives the split if transferred. It does not distinguish opposite changes. The readings are proposed tests.

| Hypothesis on the [five stops](../LAUNCH.md) | $f$ | $\mu$ | Smallest allowed bound on both individual deviations across the two purchases |
|---|---:|---:|---|
| Minimum frequency span | $5/7$ | $3/7$ | $4/7$ attained |
| Minimum with 110’s ratio two on A | $8/13$ | $12/13$ | Any bound strictly above $11/13$ |

For the first row the mean gives the lower bound. For the second, on B use $Q=[5,6]_{233}/R$ and $z,s$ from [the four-date comparison](../RECTANGLE.md#why-the-inequalities-are-necessary). The signed equations give

$$
x=90+z+s-Q-[13,14]_{145}/R<94-Q.
$$

Here $z<3$, $s<1$ and the subtracted gap is positive. At $Q=1220/13$ this forces $x<2/13$, $y>22/13$. In particular 186’s ratio is below $28/13$ on B at this minimum.

**Allow the reference to drift too.** If each of the three numbers is required to be within relative error $\delta$ of an unknown common value, the least error for a given list is $(\max-\min)/(\max+\min)$. The midpoint equalizes the two extreme errors. The two thresholds become $\delta\ge 2/5$ and $\delta>5/6$ respectively. These hold even if one common value must work across both trials. Include the number one in the list.

## A joint bound with observer 227

On B let $J=[10,11]_{227}/[5,6]_{227}$. The [relay comparison](../relay/README.md) gives $J=P-23$ for $P=[2,3]_{233}/R$. For any isolated three-level dial with exact cyclic labels at all five stops and all three launches, the [period proof](../LAUNCH.md#why-an-arbitrary-three-level-clock-obeys-the-bound) gives $P=10a/m$, $10f=10i/m$, with $a,i$ of the same nonzero residue modulo three and frequency span $\beta\ge m/15$ turns per round. Therefore

$$
|J+1-2\mu|=|P+10f-30|
=\frac{10}{m}|a+i-3m|\ge\frac{10}{m}\ge\frac{2}{3\beta}.
$$

Both rows attain equality. A limit on the frequency span and error bounds on these two ratios could exclude the entire clock class. A directional difference in the relay can still come entirely from [handling](../flight/README.md).

## Reproduce the sharp bounds

Run `python3 -IBS transfer.py` here. The replay verifies the payment identities on all four original books. It normalizes each list of delays to one common round before taking the following convex combinations. A positive weight on a strict assignment preserves every strict order. Weak endpoints alone can have ties.

* **First minimum on A.** Mix the [weak late assignment](../phase/README.md) and the two [corner rows](../corners.csv) with $(w,t,z,s)=(0,3,-1,0),(3,0,-1,0)$ in proportions $12:8:1$. This gives $(x,y)=(0,6/7)$. Mix that result with the strict [launch assignment](../launch.csv) at $m=7,z=0$ in proportions $8:9$. Both costs become $3/7$.
* **First minimum on B.** Mix the weak launch assignment at $m=7,z=3,s=1$ and the strict one at $z=18/7,s=4/7$ in proportions $8:3$. This again gives $3/7$ twice.
* **Second minimum.** The strict A assignment gives $(1,11/13)$. On B the weak assignment at $z=3,s=1$ gives $(2/13,22/13)$. Mix in an arbitrarily small positive fraction of the strict B assignment $(9/130,231/130)$. The five clock predictions remain unchanged.

The old assignments answer a question about how much transfer each clock permits. They do not establish physical transfer to a funded continuation.
