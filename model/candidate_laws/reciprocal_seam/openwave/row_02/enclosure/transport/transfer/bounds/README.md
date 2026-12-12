# Moving the lower two links with no residual circulation

**Ten hops and two free records suffice. Each is a minimum. The least possible peak field work is 11/18, including the starting 7/36.** The temporary increase is 5/12. The destination costs the same as the start.

Use the [twelve enrolled contacts](../../readings.json) around 1553777120 from release `20261203-electric-seams-v1`, Level 202 radius 7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a simulated preparation. Put a lower at ring address 0 and one positive colour on each leaf of 0, 2 and 4. Every other address holds an upper. Start with the stationary electric gradient and zero face mean.

Only the lower exchanges with a neighbouring upper on the ring. Count +1 in ring order and −1 in reverse. Field propagation is parked during each exchange. Allow arbitrarily many free records between exchanges. Require signed travel **+2**, with zero final ring sum $S$ of the oriented electric means and zero face mean $B$. The receiving owners can check $B$ after a free record by tripling any ring link's change. Occupancy alone cannot certify the transfer. Two direct forward hops reach address 2 with $S=6$, leaving 1/6 excess work.

## Why no shorter word can work

A forward hop adds $e=(3,0)$ to $(S,B)$ and a backward hop subtracts it. A free record applies $T(S,B)=((S+6B)/3,B-S/3)$. Give each hop its sign times $t^j$, where $j$ counts subsequent free records. Sum these terms to form $P$. The final pair is $P(T)e$.

The vectors $e,Te$ are independent, and $M(T)e=0$ for $M(t)=3t^2-4t+3$. Polynomial division therefore gives $P=MU$ for any exact return. The quotient has integer coefficients. Otherwise clear the smallest positive denominator and reduce modulo one of its prime divisors. The product of the nonzero polynomial $M$ and the nonzero cleared quotient would vanish over a field.

Since $P(1)=2$, we have $U(1)=1$. Hence $U(-1)$ is odd and

$$
 \text{hops}\ \ge |P(-1)|=10|U(-1)|\ \ge 10.
$$

The degree requires at least two free records. A single net forward hop is impossible since $P(1)$ must be even.

## Why the peak cannot fall with more waits

The first nonzero block of hops between records has size divisible by three, by the leading coefficient of $M$. Earlier blocks of net zero leave $(S,B)=(0,0)$ and return the lower to address 0. During the first nonzero block the lower must reach the opposite address 3 with $|S|=9$ and $B=0$.

The stationary ring readings at addresses 0 and 1 are respectively $(-1,-1,0,0,1,1)$ and $(3,-3,-1,-1,1,1)/2$. Rotation by two covers every placement. Three leaves read −1 outward and the others zero. Adding $S/6$ on every ring link gives the unique readings with that sum and those charges. Substituting into the [field quadratic](../../short/README.md) gives

$$
 216 W = 42 + 9(i\bmod 2) + (S-B)^2 + 5B^2
$$

at address $i$. The forced visit costs $132/216=11/18$. The [signed-link replay](test_bounds.py) takes three steps forward, waits once, takes four backward, waits once and takes three forward. It checks every intermediate work reading and reaches the bound. This measures temporary field work above the common ground. The bound omits apparatus and material costs and assumes exact return on one active face.

From RER run

~~~sh
python3 -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/transport/transfer/bounds
~~~
