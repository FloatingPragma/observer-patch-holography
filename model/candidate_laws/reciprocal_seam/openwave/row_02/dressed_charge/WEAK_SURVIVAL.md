# Can B tell the two charge inventories apart at one fixed contact?

**Yes. A strict service rules out three singles. For the competing double and lower, the probability of missing every strict service in 32,768 attempts is below $1/4000$ in every input direction.** In a separate bank a single service converts the double and lower into the three-single line at the original price with positive probability. The reverse transition is absent from these operations.

[Detector and simulation](weak_survival.py) · [Exact bounds and controls](test_weak_survival.py) · [The two tied minima](WEAK_MINIMUM.md) · [Native comparison](../../../SPEC.md#material-repair-and-booked-measurements)

## One service record

Take fresh replicas of [A's delivery to B](WEAK_RETURN.md#a-double-travels-back) at booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the same backing, including the seven-link return. A 1553752664 recovers its uniform double and the leaves are vacant at the moving positions. B 1553752667 admits load three, charge $-6$ thirds, lower weak doublet, odd angular four and exact internal price $5-\sqrt{10}/2$. Use the ideal line test of the spin bank. Admit both copies, D,L and U,L,L, including their coherent mixtures and passive references. The finite frequency window admits leakage and needs a separate bound.

B presents port 1 to port 2 of Y′ 1553752666. Call these positions $b,x$. Both observers register strict or quiet on a completed native comparison. A strict comparison leaves an oriented collar and two singles. Keep both coins. A quiet comparison leaves stocks and field untouched. No absolute intermediate field, stock order or location is copied. The two orientations D,V and V,D give opposite collar signs. On separate sharp runs the electric change on a strict service is zero or three thirds in the corresponding direction with equal probabilities, and Y′ reports B's opposite. Quiet services give zero change.

Supply conflict-free enrollment, blank work collars and a fixed series of comparisons. Separate successive attempts by half a [neutral exchange exposure](WEAK_PAIR.md#preparation-and-clocks). No control depends on the intervening readings. Park face advance and other contacts. Run the thirty internal exchanges at B and the single bridge simultaneously during each wait. On these thirteen positions B's field to Y′ is $E=-9/2+3n_x$ in thirds, where $n_x$ flags L or D. The remaining fields are fixed. Subtract the constant closed price to get
$$
 H=\tfrac12\sum_{\rm edges}(I-S_{ij})+(E^2-81/4)/36
   =\tfrac12\sum_{\rm edges}(I-S_{ij})-n_x/2 .
$$
Each bridge swap includes its signed write. The comparison and field rule are native. The repeat schedule, coherent waits, return filters and controls are supplied on replicas. An abstention supplies no trial. No elapsed time is inferred from a service count.

## What silence implies

The all-single sector stays quiet because no displayed load is two. Singles may leave the chamber or change angular line during the waits. For D,L let $\Pi$ select words with D at either displayed position and a vacancy at the other. There are 22 among the 156 ordered words. Silence through $N$ attempts has probability $\|M^N v\|^2$ for a unit D,L input $v$, where
$$
 M=\exp(-i H/2)(I-\Pi).
$$
A last wait leaves the norm unchanged. The two inventories on a quiet history remain orthogonal. Thus the strict probability is the D,L weight times its conditional strict probability, also for entangled inputs.

Use the [pair matrices](weak_orbital.py) $h,c,z$ and put $A=10c+\sqrt{10}(10c-hc)$, $P=A/600$. The pair input fills either D,L order with amplitude $1/\sqrt2$ times the unordered amplitude. Write $Y$ for this lift without the divisor. For $J$ selecting pairs containing $b$ the first strict effect is $F=PJP/2$. Integer multiplication in $\mathbb Z[\sqrt{10}]$ verifies
$$
 P^2=P,\quad \mathrm{tr}\,P=4,\qquad
 (F-P/12)^2=P/200,\quad \mathrm{tr}(F-P/12)=0 .
$$
So $1/12\pm\sqrt2/20$ are the sharp probabilities, each twice.

**Eventual detection.** Write $G=2H-10I$. Start with the 22 selected basis vectors and append their images by $G^j$ for $1\le j\le11$. This array has rank at least 125 modulo 1009. Its exact left nullspace has dimension 31, is invariant under $H$ and annihilates $Yc$. Thus it is precisely the largest invariant subspace missing the detector. Every eigenvector of $M$ with unit modulus must miss $\Pi$ and hence be an eigenvector of the wait. There is no phase alias since $-I\le 2H\le22I$ by positivity of the exchanges and the absolute row sums, and $23/4<2\pi$. Such vectors belong to the 31 directions. Their space reduces $M$. On its complement all powers tend to zero. The initial D,L line lies entirely in that complement.

The angular restriction matters. Choose two independent slow one-site modes at B vanishing at $b$, extend them by zero at $x$ and take their antisymmetric product on D,L. It misses both displayed positions. Each one-site transposition has rank-one difference from identity, so the quadratic difference term on an antisymmetric product vanishes. The two exchange prices add to $5-\sqrt5$ and the field shift is zero. This D,L example stays quiet forever. Parking B's internal exchanges also prevents any further detections after the first test on the selected input.

## A finite bound without floating-point evolution

Ignore a scalar phase and compute $\exp(-iG/4)$ by the degree 24 Taylor polynomial in Horner form. The maximum absolute row sum of $G$ is 12. The unitary integral remainder is at most $3^{25}/25!$. Round real and imaginary entries to the nearest multiple of $1/L$ at each stage, $L=2^{43}$. A rounding contributes at most $111/L$ in operator norm by Frobenius comparison. The Horner amplification sum is bounded by $e^3<21$. Round to scale $D=2^{29}$ and zero the selected columns.

Square fifteen times with rounding at scale $D$. If the current norm error is $u$, the next error is at most $2u+u^2+\delta$ with $\delta=111/D$. Consequently $1+u+\delta$ grows by at most squaring. For $N=2^{15}$ put
$$
 y=N\big(3^{25}/25!+21\cdot111/L+2\delta\big).
$$
The final error is below $y/(1-y)<.0138$. The Horner stages have norm below 22. During squaring each rounded matrix has norm below two, so absolute dot products are bounded by $4D^2$ by Cauchy–Schwarz. Both calculations fit signed 64-bit integers. The final trace uses arbitrary precision.

For the resulting integer matrix $R$ at scale $D$, the squared Frobenius norm restricted to the input is
$$
 \mathrm{tr}\big(A Y^\top \operatorname{Re}(R^\dagger R)Y\big)/(1200D^2)<.0019^2 .
$$
The check uses $\sqrt{10}<3.163$ with a positive coefficient. Therefore the exact worst silence probability is below $(.0138+.0019)^2<1/4000$.

## Conversion at the same price

On separate D,L copies take only the first comparison. After a strict reading release for eight neutral exposures without further service. Y′ must recover its vacancy and B must see the original angular price and weak type on U,L,L. Write $S$ for the signed integer map from an unordered pair $\{b,j\}$ to U at $b$ with L at $j,x$, minus U at $x$ with L at $b,j$. It vanishes on the other pairs. The two collar coins have identical signed orders. Summing their probabilities gives the normalized input map $S/2$, including the chance of a strict result. The terminal map is $Z/\sqrt{66}$ where $Z$ inserts $z$ with $x$ vacant. Each placement in transit has its corresponding field.

On the 858 words, $A Z^\top(2H)^j S A$ vanishes for $j=0,1$. At $j=2$ the minor on rows and columns 0,1,3,4 has determinant 565 modulo 1009 with $\sqrt{10}\mapsto162$. The determinant of the transfer minor therefore starts at degree eight. The [spectral argument](WEAK_LIVE.md#exact-transfer-certificate) gives rank four at every nonzero algebraic exposure. At eight the numerical success range is .000032377 to .003548670 per prepared D,L. With B's internal exchanges parked the result is zero since both displayed positions remain occupied.

## Simulated records and scope

Run `python -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_survival`. Seed 79044661258104 uses $2^{60}$ attempts after both blanks are prepared. The ideal delivery bank accepts 38,505,206,930. All are quiet. The launch inventory and A's return in fact predict this. This service is an independent reader of a possible D,L admixture. For $n$ independent accepted copies the one-sided 99.5% upper bound on the strict probability after zero events is $1-.005^{1/n}$. Dividing by $3999/4000$ gives **D,L weight below $1.377\times10^{-10}$** on the two-copy domain. Using only the first service would give $1.091\times10^{-8}$.

| Supplied uniform D,L mixture, $2^{30}$ copies per setting | Unit exchange gain | Half gain |
|---|---:|---:|
| Quiet through 256 | 65,343,916 | 239,389,006 |
| Quiet through 32,768 | 923 | 703,745 |
| Converted and returned | 1,921,739 | 811,699 |

The changed law halves all 31 exchange rates during the waits while retaining the field, alphabet, comparison and geometry. Copying the field immediately after the first strict service separates the two orders and yields 2,339,408 conversions at unit gain. For the fifteen simulated control frequencies, Hoeffding radius $\sqrt{\log(30/.005)/(2\cdot2^{30})}$ covers all with probability at least 99.5% for ideal draws. The exact inference uses the finite bound above.

The work of switching, service and projection can change energy. These comparisons resolve one ambiguity in the measured line. They give no spontaneous decay rate, general stability under other preparations, fermionic exchange statistic, lepton family assignment or free rest mass.
