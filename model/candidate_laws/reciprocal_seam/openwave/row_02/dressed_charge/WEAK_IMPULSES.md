# Can energy readings calibrate the impulse without assigning momentum to a label?

**The same pulse cannot deliver the same free mechanical impulse to the stationary and moving lines.** Repeating a pulse at rest would give a rest energy of 3.011 to 3.029 in neutral exchange units. Opposite pulses on a travelling line would require 2.0165 to 2.0168. Even without repetition, the required squared direction cosine exceeds one. The test allows any angle between two momentum vectors in any dimension.

[Simulated counts](weak_impulses.json) · [Reader](weak_impulses.py) · [Independent field and free-particle controls](test_weak_impulses.py) · [Finite identities in Lean](WeakImpulses.lean) · [Stationary and travelling preparations](WEAK_SECTOR.md)

## A pulse on a charge counter

Use fresh replicas on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Observer 1553777120 counts three matched free records per neutral exchange exposure. The remaining rim in order is 1553777123, 1553777122, 1553777041, 1553777043, 1553777040. Put one weak lower and five vacancies on it, with positive thirds on the leaves of 0, 2 and 4. Use the same signed writes, c4 oscillator, c5 ground, coherent launch and simultaneous release as the [passive current experiment](WEAK_SECTOR.md). All preparations, controls and thresholds here are supplied. These are simulations on archived contacts.

Add a reversible counter with 48 positions and no free energy. A clockwise lower crossing advances the counter by one. The reverse decrements it. This can be booked by conjugating each two-site exchange by a counter shift conditional on the occupied endpoint, with idle on an empty pair. The backward term is the adjoint, and both endpoints keep their original signed electric writes. The counter is shared apparatus. Do not copy its intermediate positions. On sharp copies, the two returned routes on the ring now leave distinguishable readings at $+2$ and $-2$.

Initialize instead with the uniform sum of all 48 positions. The shift fixes this vector exactly and the rest and both travellers have their original dynamics. One pulse multiplies position $j$ by $\exp(2\pi i j/48)$. Successive pulses add and the reverse undoes them. After $k$ pulses the counter shift acts by $e^{-ix}$ for $x=2\pi k/48$. Interfering the two returned routes tests the factor $e^{4ix}$ on the central launch. The counter is calibrated as an operation. Its physical impulse is what we test.

On a coherent control compare the following two arms on the **same input**. Hold for $t$ exposures with the original opening on one arm. On the other apply the pulse, hold for $t$ and undo the pulse. Interfere the controls and keep both signs in each quadrature. Leave all material and field outcomes unread. A failed initial preparation stays in the first column of each count triple. There is no selection of a successful outgoing energy.

For the conserved two-seat sector $p$, the occupied counter gives precisely $H(p+x)$ of the [earlier construction](WEAK_SECTOR.md#what-evolves-without-a-drive). The physical two-seat label stays fixed. In particular a pulse neither edits the longitudinal price nor replaces the input vector by a moving eigenvector. The pointer reads
$$
 z(t)=\langle e^{-itH(p)}f,e^{-itH(p+x)}f\rangle.
$$

## The clock comparison

Let $k$ now denote the work from one pulse at rest and $d$ the work from two. Both signs give overlapping intervals at each magnitude. The [unpushed comparison](weak_sector.json) supplies the travelling energy above rest $K$. Starting on that line, read a gain $a$ and a loss $b$ with the two signs of one pulse. Reverse the entire comparison on the opposite traveller. The intervals below cover both orientations. All energies use the same action and neutral exposure as the launch. The changed opening halves all six charged exchange gains $g$ without changing the clock, the counter, the field or the routes.

| $g$ | $k$ | $d$ | $K$ | $a$ | $b$ |
|---|---:|---:|---:|---:|---:|
| 1 | .00835267–.00835284 | .03327383–.03327400 | .489758–.489792 | .11534398–.11534414 | .10680468–.10680485 |
| 1/2 | .00420355–.00420371 | .01674365–.01674382 | .245883–.245914 | .05766094–.05766111 | .05350337–.05350354 |

Suppose the readings are kinetic differences of one free mass with positive rest energy $R$. Write $F(K)=K(2R+K)$ for the squared norm of momentum times the squared limiting speed. Absorb the speed into both the initial momentum $P$ and impulse $Q$. No translation eigenvalue enters. If two pulses deliver $2Q$ from rest, $F(d)=4F(k)$, so
$$
 R_1=\frac{d^2-4k^2}{2(4k-d)}.
$$
Now drop that repetition hypothesis. If a single pulse and its reverse add $Q$ and $-Q$ at the travelling input, with $\|Q\|^2=F(k)$, then
$$
 F(K+a)=F(K)+F(k)+2P\cdot Q,\qquad
 F(K-b)=F(K)+F(k)-2P\cdot Q.
$$
Write $s=a-b$. Adding and subtracting require
$$
 R_2=\frac{2Ks+a^2+b^2-2k^2}{2(2k-s)},\qquad
 \cos^2\alpha=\frac{(a+b)^2[2(R_2+K)+s]^2}{16F(K)F(k)}\le1 .
$$
Here $\alpha$ is the angle between $P$ and $Q$. Both inverses have strictly positive denominators on the measured intervals. The two factors $(2R+2K+s)/(2R+K)$ and $(2R+2K+s)/(2R+k)$ decrease with $R$ here. The decoder uses this to enclose the cosine with the same endpoint of $R$ in both factors.

| $g$ | Repeated pulse $R_1$ | Opposite pulses $R_2$ | Required squared cosine |
|---|---:|---:|---:|
| 1 | 3.011–3.029 | 2.0165–2.0168 | 1.0398–1.0401 |
| 1/2 | 1.472–1.490 | .96429–.96450 | 1.0448–1.0453 |

The [test](test_weak_impulses.py) enlarges the four separate intervals for $k,K,a,b$ by .0001 on **each** side. Dividing each enlarged interval into six equal pieces, exact rational bounds on all $6^4$ boxes still put the squared cosine above 1.01 in each case. Thus even a separate unaccounted energy correction of that size on each reading cannot restore this interpretation. A non-collinear free control with mass 1.6 and speed scale 1.3 returns the planted rest energy 2.704 and an allowed angle through the same clock reader. The [Lean identities](WeakImpulses.lean) check the algebra given the kinetic premise and Cauchy's inequality.

## A separate test with the counter idle

There is also a test using only the signed readings from before the pulses. Allow unrelated choices of mechanical momentum at the two launches. Within each neighbourhood, suppose that the directed charge current measures the full velocity in pitches per exposure, and that the nearby circuit response is reversible motion of that same free particle. In one dimension $dE=v\,dP$ and the derivative of the circuit energy with respect to the phase is the measured current. Hence the local derivatives use the same momentum unit wherever $v\ne0$, extending to a simple rest point by continuity. A change of mechanical scale at only one launch or a separate work contribution breaks this premise.

Write $X$ and $Y$ for the curvatures at rest and in motion. The launch is lowest in its conserved sector. Its unchanged vector at a nearby phase gives a variational upper bound with equality at the launch. The two curvatures therefore obey
$$
 X\le g\langle\Re T\rangle_0,\qquad
 Y\le g\langle\Re T\rangle_{\rm moving},
$$
where $T$ includes the signed oscillator write. This bound allows the state to adjust. For a free particle put $y=R/(R+K)$. Differentiating $E=\sqrt{R^2+c^2P^2}$ gives $Y=Xy^3$ and $v^2=KX(y+y^2)$. The exact identity
$$
 896+1625y^3-1200(y+y^2)=(5y-4)^2(65y+56)
$$
then gives $v^2\le K(56X/75+65Y/48)$. At unit gain both measured speeds exceed .850970 against a ceiling of .835271. At half gain both exceed .425925 against .417099. This test needs neither a magnitude for the finite pulse nor the old assignment of a momentum to the translation. A velocity reader that tracks another observable would require its own calibration.

## Line resolution and controls

For each pulse estimate the energy change of the lowest line **in its sector**. The [preparation bound](WEAK_SECTOR.md#preparing-the-lines-and-checking-the-errors) gives sine below $1.5\times10^{-6}$ from the original lowest vector. The next energy is at least $1.90g$ above the lowest at rest and $.95g$ on the travelling preparations. The two recorded quadratures give $|\langle T\rangle|\ge .97$. With $h=|x|$, the operator change has norm at most $gh$. On the exact initial line its standard deviation is at most $gh\sqrt{1-.97^2}$. Indeed the variance of a rotated real part of the unitary $T$ is bounded by the sum of its two quadrature variances. The next energy after the pulse exceeds the trial mean by at least the previous gap minus $2gh$. Dividing the variance by this squared separation bounds the excited weight by .0025, for $h\le\pi/12$ at rest and $h=\pi/24$ in motion. Each pulse therefore leaves a principal phasor with phase error at most $\arcsin(.0025/.9975)$ even with every other line present.

The finite simulation also bounds the evolution outside the 17 retained oscillator levels. Let $n=17$ and $L(i,j)=z_0^{j-i}\sqrt{j!/i!}/(j-i)!$ for the one-hop displacement magnitude $z_0$. Expanding the lowering exponential before the raising exponential gives the following bound on the tail of column $k<n$.
$$
 \sum_{i=0}^k\frac{L(i,k)L(i,n)}{1-z_0\sqrt{n+1}/(n+1-i)}.
$$
The denominator sums the decreasing absolute ratios above the cut. For projected eigenvectors $U$, the component magnitudes of the evolved input are bounded at every time by $|U|\,|U^\dagger f|$. The weighted sum of the column bounds times $g$ is below $10^{-10}$ in every arm. Integrating the omitted drive in both arms through 32,768 exposures costs less than $6.56\times10^{-6}$ in the overlap. Replacing the prepared launch by the ideal one costs at most $2\sqrt2$ times the sine bound. The radius .000020 per signed component covers both allowances, the initial coherent tail and numerical margin. The independent replay starts from the original electric and magnetic operators, retains 26 modes at all six seats and checks every Ramsey sign.

Seed 79044661258204 gives $2^{51}$ simulated attempts per setting. Each record contains failures, minus and plus. Use signed count radius $\sqrt{2\log(1024/.01)/n}$ on $n$ successes. The 136 new means cost at most $.01(136/512)$ in total failure probability by Hoeffding. The 68 signs of the earlier bank cost at most $.01(68/128)$ at their original radius. Together they give better than 99% simultaneous count coverage. Enclose each measured complex mean by the disk about its centre through the corners of its error rectangle. Add the angular error from excitation weight to the disk angle. The first wait of eight exposures has $8gh<\pi$. Intersect successive clock intervals at 128, 2,048 and 32,768 exposures, rejecting ambiguous turns, inconsistent contrast or incompatible intervals. The raw counts suffice for decoding after the preparation checks.

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_impulses`. The clock reads the branch of a controlled circuit, with its backing and field. These comparisons reject two specific ways of assigning its work to one free carrier. They do not measure a vacuum-referenced electron mass or decide which degrees of freedom take recoil.
