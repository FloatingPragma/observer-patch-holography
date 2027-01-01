# A third prediction for the fourth receipt

**2a and 2b · Observer 233 · [Two-clock setup](README.md) · [Parallel probe model](../phase/README.md)**

At 233 record the phase between receipt closes 3 and 4, with an independent calibration over closes 3 to 5. On the two [moved q97 purchases](../LAUNCH.md) the two minimum clocks give the fractions $X=5/7$ and $Y=8/13$. Test a third prediction $C=3/5$ for the same early fraction. Treat $C$ as a hypothesis here. In particular, if its justification uses a purchase made after close 5, that argument must show why the prices of the later trips apply earlier. Register the early reading **before** choosing any such extension. No new purchase or probe observation is in this comparison.

| Decision | Fewest parallel uses for certainty | One exact calibration in turns | Best tolerance for disjoint alternatives |
|---|---:|---:|---:|
| Is the fraction $C$ or one of $X,Y$? | 165 | $3/8$ | $r<1/181$ at $79/181$ |
| Which of the three? | 291 | $7/18$ | $r<1/242$ at $7/18$ |

The exact cost assumes zero calibration error. The tolerance describes when the sets of possible phases remain disjoint. It does not promise perfect decoding of arbitrarily close phases with finitely many probes. At $7/18$ all three possible dates are separated as well as the original two in their worst pair. Keeping the earlier setting $1/18$ instead puts the first possible collision at $1/1422$.

## A five-probe test

As in the [seven-probe experiment](README.md), write the common probe phase at close 4 as $p=f(k+t+u)$ modulo one. Here $f$ is the hypothesized fraction, $k$ an arbitrary nonnegative integer, $0<t<1$ the nominal outer phase and $|u|\le r$ its uncertainty. Use the same apparatus assumptions. Compare hypotheses for all allowed windings and errors. No side information about either is available.

For each of the five phases $Ct+j/5$, read one equal superposition against that prediction. As before, the probability all five separate outcomes are orthogonal is
$$
 4^{-4}\sin^2(5\pi(p-Ct)).
$$
Let $\|z\|$ denote distance to the nearest integer. For $C$, $\|5(p-Ct)\|\le3r$. For either rival $f$ it is at least five times the distance from that rival's nearest nominal phase to the nominal $C$ set, less $5fr$. Thus whenever the uncertainty arcs for $C$ are disjoint from both rival sets, the largest flag probability on $C$ is strictly below the smallest on the rivals. The same randomized decision as before beats chance uniformly. Four uses cannot, since the constant term gives the average probability on each of the five-, seven- and thirteen-point sets. This is a test of $C$ against the union, leaving the two rivals unresolved.

## Which calibration?

For any pair $f,g$ let $m$ be the product of their coprime denominators, $h=m|f-g|$ and $w=m(f+g)$. The unsigned nominal separation of the nearest phases is $\|ht\|/m$ by the Chinese remainder theorem. For the three pairs $CX,CY,XY$, the triples $(m,h,w)$ are
$$
 (35,4,46),\quad(65,1,79),\quad(91,9,121).
$$
The two arcs meet as soon as $r\ge\|ht\|/w$. To isolate $C$ take $t\le1/2$ by reflection. The tolerable radius is bounded above by the smaller of $t/79$ and $(2-4t)/46$. They meet at $79/181$ where both are attained at $1/181$. For all three, $XY$ alone limits the radius to $1/242$. At $7/18$ the respective thresholds are $2/207,7/1422,1/242$. These are calibrations of the probe itself. Multiplying a frequency also multiplies any error in its accumulated phase.

## A certain answer with exact calibration

For $n$ parallel uses of one frequency the [overlap polynomial](../phase/README.md) is $P(z)=\sum_{j=0}^n p_jz^j$ with $p_j$ the probability of $j$ excitations. Orthogonal outputs are necessary between each pair of competing sets, including distinct unknown windings. Thus for each relevant pair $P$ must vanish at every root of
$$
 z^m=e^{2\pi i ht}\quad\text{and}\quad z^m=e^{-2\pi i ht}.
$$
The second sign also follows by real coefficients. The phase $ht$ cannot be integral since $P(1)=1$. A half-integral phase requires $m$ roots, any other admissible phase $2m$.

With all three pairs, generically this requires $70+130+182=382$ roots. Here is how to account for exceptions.

* The two signs within a pair coalesce only at a half turn. The pair with $h=1$ cannot coalesce since $4t$ would be integral. The pairs with $h=4,9$ cannot coalesce together.
* For two different families $(m,h)$ and $(n,k)$, a shared root requires $(hn\pm km)t/\gcd(m,n)$ integral, by raising the two equations to powers $n/\gcd(m,n)$ and $m/\gcd(m,n)$. A given pair of signs shares at most $\gcd(m,n)$ roots. The possible absolute multipliers of $t$ are $(45,59),(7,97),(38,52)$. Both multipliers of one pair cannot give integers since their greatest common divisor is 1 or 2 and half-integer settings are inadmissible. At most $2(5+7+13)=50$ roots in total can be saved by cross-family coincidences.
* Unless $9t$ is half-integral there remain at least $382-35-50=297$ roots. When $9t$ is half-integral the admissible reduced denominators are 6 and 18. Neither divides any of the six multipliers. This leaves exactly 291 required roots.

At $t=7/18$ take a factor $1+z^m$ for the half turn and otherwise take
$$
 1-2\cos(2\pi ht)z^m+z^{2m}.
$$
All coefficients are nonnegative. Multiply the factors and divide by the value at one. This realizes degree 291. One can prepare amplitudes $\sqrt{p_j}$ on one configuration of each occupied weight $j$ and measure the mutually orthogonal spans for the three hypotheses. Equivalently use separate coherent blocks of 70, 130 and 91 probes. Each block distinguishes its two designated alternatives exactly. Only the true answer wins both its comparisons. At degree 291 there is no other choice of polynomial up to normalization for a given setting, since all its roots are prescribed. All 18 exponent sums $35i+65j+91k$ with $0\le i,j\le2$, $0\le k\le1$ are distinct. A negative coefficient cannot cancel. Testing the admissible half-turn settings leaves just $7/18$ and $11/18$.

To isolate $C$ from both rivals drop the 91 family. Without a half turn at least $200-10=190$ roots remain. With $4t$ half-integral neither 45 nor 59 is divisible by 8, leaving 165. The two factors at $t=3/8$ attain this bound. The more tolerant $79/181$ instead needs 200 for certainty at zero error.

## A control on the proposed transfer

Uncertainty in the **fraction** behaves differently. Even a tiny nonzero interval around $3/5$ sweeps the entire phase circle for sufficiently large $k$. Hence with unrestricted winding, no phase-only decision can separate that interval uniformly from either rival. A measured discrepancy bound on extrapolating later delays to the earlier stops must be paired with a winding bound or another observation.

For example fix $t=7/18$, zero outer error, exact $X,Y$, and $0\le k\le K$ in each account. The first coincident phase occurs at a symmetric fraction error about $C$ of
$$
 \min_{0\le i,j\le K,\ f\in\{X,Y\}}
 \frac{\|C(t+i)-f(t+j)\|}{t+i}.
$$
This gives $1/65$, $7/12155$ and $7/105755$ for $K=0,12,90$. The finite checks do not establish which delays transfer or how many turns the probe completes.

Run `python3 -IBS three.py` here. [The checker](three.py) verifies the older witnesses, enumerates every setting where the required root count can change, checks coefficient signs, and checks the piecewise linear tolerances and the fraction-error examples by rational arithmetic.
