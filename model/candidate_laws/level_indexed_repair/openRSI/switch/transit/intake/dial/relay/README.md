# Two returns at 227 test the clock at 233

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Observer 227 sends to 190 and hears back, then later sends to 276 and hears back. On purchase B the [two minimum clocks at 233](../LAUNCH.md) predict different ratios of these waits on 227's own clock. They give **9/7 and 21/13**. Equal total delays between intake closes in both directions around one six-contact loop would give **one** and exclude every exact uninterrupted three-level clock in that test.

[Signed books and preparation](../../CLOCK.md#what-was-measured) · [Which payments count](../EDGE.md) · [Exact replay](check.py)

## Which readings to compare

Use moved A and B after 18's credit 57, at both priorities of 27. Use the [expanded delay hypothesis](../RECTANGLE.md#the-test). Each first-service payment in the comparison takes a positive repeatable delay $d_{uv}$ **between intake closes** on the directed contact within one purchase. Preserve strict order on the signed books. Assume a constant positive conversion of durations at each reader. The arithmetic below uses comparable units. Origins can differ.

Write $[i,j]_u$ for the interval on $u$'s clock between the two closes. Count lifetime credits on the six readers of the loop, including 227. Count from the cut at 233 and 276. The signed books give two immediate returns

* $227[5]\to190[5]\to227[6]$,
* $227[10]\to276[4]\to227[11]$.

Here the receiver forwards the return on the first service after that same close. Both returns and the complete signed words of 227 and 233 agree across the four books. The independent duration readings remain open.

**On B compare the local ratios**
$$
J=\frac{[10,11]_{227}}{[5,6]_{227}},\qquad
P=10\frac{[2,3]_{233}}{[3,5]_{233}}.
$$
The prediction is $J=P-23$. Neither reader needs the other's origin or clock rate. Absolute errors at most $0.1$ in $J$ would distinguish all three answers above. A count of incoming payments gives one for both intervals at 227, whatever the durations.

## A relay comparison with the same answer

Let $R=d_{0,5}+d_{5,0}$. Follow the next two paths in the order printed. Bracket pairs are local waits before the next leg.

| Path | Recorded closes |
|---|---|
| Out | 149[9] → 190[4,5] → 227[6] → 180[14] → 141[27] → 112[24] → 149[11] |
| Back | 149[11] → 112[26] → 141[29] → 180[16] → 227[7,11] → 190[10] → 149[18] |

Every arrow is a matched payment. Neither direction completes all six legs without a local wait. Starting at any close of the loop, the longest uninterrupted run around it has five legs out and four back. The recorded paths above use just one wait each. They need no claim about the identity of a token.

Define the circulation $\tau$ as the sum of $d_{uv}-d_{vu}$ over the six outward contacts. The outward and return paths give

$$
\tau=[9,11]_{149}-[4,5]_{190}-[11,18]_{149}+[7,11]_{227}.
$$

Adding any difference of observer origins to the directed delays leaves this sum unchanged. The payment equations give $[9,11]_{149}=7R$, $[4,6]_{190}=11R$, $[5,6]_{227}=R$ and $[3,5]_{233}=10R$ on both trials. Each reader can thus report its contribution divided by $R$ using a ratio on its own clock.

**On B** the same equations give

$$
[4,5]_{190}=4R,\quad [11,18]_{149}=26R,\quad [7,10]_{227}=22R,\quad
[2,3]_{233}=24R+\tau.
$$

To check the identities the replay writes each gap as the difference of signed payment sums from a common root. The remaining edges give homogeneous equations on the delays. Integer elimination reduces each claimed equality to zero against those equations. Substitution yields

$$
\frac{\tau}{R}=J-1=P-24.
$$

## A frequency bound from one loop

Consider just B. Start 233 in any of the three launch sectors at close 2. Use one isolated three-dimensional unitary clock and one fixed measurement. Require the correct credit sector with certainty at each of closes 2 to 6, using separate copies for different stops. Let $\beta$ be the frequency span in turns per $R$. The [period argument](../LAUNCH.md#why-an-arbitrary-three-level-clock-obeys-the-bound) gives positive integers $a,m$ with
$$
P=10a/m,\qquad a\equiv -m\ne0\pmod3,\qquad \beta\ge m/15.
$$

Here $a$ counts thirds of a period between 2 and 3, and $m$ counts them between 3 and 5. Equality $10a=24m$ would force $3$ to divide $a$. Thus $10a-24m$ is a nonzero even integer and

$$
|J-1|=\frac{|\tau|}{R}\ge\frac{2}{m}\ge\frac{2}{15\beta}.
$$

The lower bound needs no agreement with A. For the [paired trials](../LAUNCH.md), $(m,a)=(7,17)$ attains equality and gives $J=9/7$. Keeping 110's ratio of two on A gives $(13,32)$ at the new minimum and $J=21/13$. The [strict assignments](../launch.csv) for those predictions are checked by [the launch replay](../launch.py).

## Two controls

* **Equal delays.** The strict equal-price assignment passes every order on B and gives $P=24$ and $J=1$. It fails the uninterrupted three-level clock test at every frequency. The native credit-driven dial receives an input on each receipt and can still give every sector.
* **Change the purchase.** On A start with price 10,000 in every direction. Add one in both directions on 58–87 and subtract one in both directions on 149–190, or reverse both changes. The replay checks all strict orders and payment equations. Both assignments preserve every circulation, $R$ and the two returns at 227. Yet $P=24\pm1/10000$. Thus even all circulations cannot fix $P$ on A.

**Flight control.** [Six local reports](../flight/README.md) separate flight from handling. All 71 flights on the loop can take $R/64$ at either clock minimum. At a [higher common frequency](../STOP.md), even fixing the two returns at 227 leaves the middle date at 233 ambiguous.

Run `python3 -IBS check.py` here and `python3 -IBS ../launch.py` for the clock assignments. These comparisons concern delays including service and intake handling. The elapsed readings remain open. A directional difference in these totals alone establishes no gravitational rotation.
