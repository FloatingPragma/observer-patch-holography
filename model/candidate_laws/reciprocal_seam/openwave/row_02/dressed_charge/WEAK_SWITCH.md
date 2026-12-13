# Can the switch start the release at a fixed work price?

**No orientation of the measured lower line has a sharp opening work in this apparatus.** For the two sources the standard deviations are .46212 to .46219 and .58216 to .58223 neutral exchange units. Every unit column on the same line requires mean work of at least .21259 with standard deviation at least .43467.

[Port records and bounds](weak_switch.py) · [Full generator check](test_weak_switch.py) · [Measured release](WEAK_CORRIDOR.md) · [Mean balance and variance in an ordinary repair](../light_balance/support/fringe/WORK.md)

Use the [same sharp field and accepted inputs](WEAK_CORRIDOR.md#a-sharp-field-release) on fresh copies at 79044661257994 in `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 and T 1553752644 keep the [same two fixed ports](WEAK_PORTS.md). Count work from just before opening the six exterior contacts. Preparation of the sharp field has already finished.

## Read the work before the trip

On separate launch copies R counts occupied slots among 0 and 8. T counts occupied slots among 2 and 8. Add them to give $s$. Both include neutral occupants. Use all successful preparations independent of any future arrival.

| U,L,L | Zero | One | Two | Three | Mean work | Variance |
|---|---:|---:|---:|---:|---:|---:|
| 4,2,10 | 63243090067 | 37816139825 | 6262054793 | 245691020 | .237409–.237433 | .21355–.21362 |
| 1,3,8 | 30659316593 | 59390474101 | 16372365353 | 1144107116 | .444214–.444239 | .33891–.33899 |

Let $H_0$ contain all the pre-existing internal exchanges and the electric price. The starting column $v$ is an eigenvector at $E_0$. With the initial field constant subtracted, $E_0=5-\sqrt{10}/2$. Write $H=H_0+J$ for the opened apparatus. The work statistics here are those of a sudden change, comparing energy immediately before and after the switch. Because $(H-E_0)v=Jv$, its first two raw moments are $\langle J\rangle$ and $\|Jv\|^2$.

The six added swaps are disjoint. Both ends of the two interior links are vacant. Each occupied end slot faces a vacancy. On a given set of $s$ occupied mouths, the joint odd flags of $J$ have the fair binomial count law. Indeed, any nonempty product of swaps on those mouths puts a stock at a previously vacant relay slot and has zero return. A swap on two vacancies acts as the identity. This also proves the count law on a coherent sum by expanding the flag projectors. Hence
$$
 \mathbb E W=\mathbb E s/2,\qquad
 \mathbb E W^2=\mathbb E[s(s+1)]/4,\qquad
 \operatorname{Var}W=(\mathbb E s+\operatorname{Var}s)/4.
$$
This identifies only the first two moments of the total energy change. The [full graph test](test_weak_switch.py) finds a different third moment from the one for $J$ alone on both preparations. A common shift of the energy zero cancels.

## A bound for the whole line

Let $M$ be the compression of R's occupied count to the lower four. It commutes with the reflection fixing both mouths. On the two odd columns $M=I/2$. The full traces of $M$ and $M^2$ are 2 and $16889/15125$. The [integer contractions](weak_switch.py) use the unordered pair projector and lift in the [port calculation](WEAK_PORTS.md), separating the coefficients of 1 and $1/\sqrt{10}$. Therefore the two even eigenvalues are $1/2\pm21\sqrt{10}/275$.

Write $x$ for R's mean and $l$ for the smaller even eigenvalue. Since $l\le x<1$ and every integer count satisfies $n^2\ge n$, R contributes at least $2x-x^2\ge2l-l^2$ to the sum of mean and variance. The independently supplied uniform double at T contributes mean $1/6$ and variance $5/36$. Thus
$$
 \mathbb E W\ge (l+1/6)/2,\qquad
 \operatorname{Var}W\ge (2l-l^2)/4+11/144.
$$
The second bound need not be attained.

If a proposed isolated supplier starts independent of the apparatus, prepares this pure opened column, ends independent and conserves the total energy distribution, its mean loss must equal the first reading. Its initial variance must exceed its final variance by the second central moment. This follows by adding variances of the two independent energy readings at each end. A supplier initially sharp in energy fails that requirement. These observations constrain a switch implementation. They do not measure a free carrier mass.

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_switch`. Seed 79044661258071 uses $2^{73}$ original simulated starts per setting in $2^{59}$ blocks. Keep all preparation failures. For $n$ successes use radius $\sqrt{\log(8192/.01)/(2n)}+10^{-9}$ times the range, 1.5 for the mean and 3 for the raw second moment. Subtract the squared mean interval with reversed endpoints. The union bound gives simultaneous counting coverage above 99% at these settings.
