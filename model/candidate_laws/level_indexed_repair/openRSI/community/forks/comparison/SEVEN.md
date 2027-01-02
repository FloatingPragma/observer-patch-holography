# Can any clock change save the same incoming directions?

**2a and 2b · OPH-15, OW-26 and OW-27 calibration.** No, under the reciprocal signal and local area assumptions of the [four surveys](OPTICAL.md). There it was possible to fit all four by changing the relative turn conversion. Here all seven comparisons have the **same triple frequency and work determinant at 33**, exactly $1/5$. Even an independently chosen positive conversion on every book in every comparison fails. The test uses only the single, pair and triple frequencies **within each observer's own three contacts**. No mixed area between observers enters.

Two different accounts survive on those same records.

* [Let the incoming directions vary](PROJECTION.md#a-changing-local-sky-under-the-signed-calibration). The two signed scores give a local direction table and each observer predicts the measured turn ratio. [Two short intervals](TICKS.md) separate ways to implement the resulting clock conversion.
* [Let the survey directions of the two shared signals deviate slightly from opposite](BEND.md). A fitted departure below 0.00030 radians works with equal turn units. This requires freedom to orient the external directions separately at each end. No such deflection or signal path has been measured.

[Complete replay](seven.py) · [New payment books](seven.gz) · [Exact optical test](reciprocal.py) · [Level-indexed repair v0.1](../../../../SPEC.md)

## Four additional purchases

Use the [same settled seventeen workers](CALLS.md#local-decisions-and-the-comparison-at-33), Level 2 seed 1492 with 14 million extra units at 58. One travelling surplus begins at 33. Every collector issue at 1, 37 or 7 triggers a decision from that leaf's own count. For a listed pair $a/b$ grant one replacement on collector issue $j$ if $\lceil ja/b\rceil-\lceil(j-1)a/b\rceil=1$. The first unreplaced loss closes the trial. Count every completed trial once. Match payments by payer, receiver and ordinal. A turn is three issues on one book. The laboratory supplies the grants and the cuts. There is no common elapsed time.

Keep [A47 and F](DENSE.md) and [D47](FRAMES.md#restoring-agreement-at-unchanged-rates). For each new schedule the column with three periods counts calls on 33's own book in order 96, 38, 0. A contact is marked at a cut if either end last paid the other. The five contacts join 33 to 96, 38 and 0, and 38 to 35 and 37.

| Schedule | Replacements per collector issues at 1, 37, 7 | Recorded issues at 33 | Calls per period | Complete trials | All five marks |
|---|---|---:|---|---:|---:|
| G | 24/30, 1/2, 4857/5368 | 20,703 | 273, 1357, 6901 | 4,244,358,655 | 245,948,913 |
| H | 36/42, 6/10, 4501/5276 | 22,803 | 339, 5942, 7601 | 25,421,325,755 | 1,588,606,469 |
| I | 96/102, 2/10, 8487/8722 | 28,281 | 669, 9314, 9427 | 97,516,991,045 | 4,768,870,476 |
| J | 109/114, 7/16, 2404/2606 | 35,097 | 717, 11699, 3212 | 44,726,847,585 | 2,486,890,608 |

The replacement rules and last two columns were calculated before acquisition. The settings were chosen using the predicted responses to give independent angular tests at fixed determinant. Selection used the model. The recorded prefixes test its predictions.

For the [whole-cycle construction](DENSE.md#a-dense-set-with-the-triple-fixed-exactly), the four input tuples $(p,n,u,v)$ are $(107,273,1,2)$, $(133,339,5,9)$, $(263,669,5,13)$ and $(282,717,8,17)$. The replay checks divisibility, turns and return fractions on the measured books. Each child period at 37 is coprime to 329 at 35. The three periods at 33 are pairwise coprime. The [last-door recurrence](DENSE.md#why-the-boundaries-of-the-cycles-close) therefore gives exact counts from the measured words and closing hands. The complete periods in the last two columns assume sufficient storage. Only the prefixes were run natively, at both receipt priorities and in both traversals. All 48 directed frequencies, 31 inclusion frequencies and 25 signed path means agree with the predicted values on each new comparison.

## Assumptions tested

Let $A=33,B=38$. Follow the [local optical calibration](OPTICAL.md#what-the-two-observers-compare).

1. At each observer the three incoming propagation directions stay fixed relative to each other across the seven schedules. They can differ between observers. The local send directions are free. On each schedule use one proper Lorentz transformation per observer for all its rays.
2. In the survey, each observer's three single, pair and triple mark frequencies give squared lengths, squared areas and squared volume. Their normalized inner products give the angles between incoming rays. Orientations and signs can change independently on every schedule.
3. Each signal has the same frequency and direction in the survey at both ends. The two directions on the shared link are opposite there. Locally take positive frequencies proportional to counts per own turn, with one conversion per observer on that schedule. If $r$ is the number of 38 turns per 33 turn, the two local sent frequencies divided by received frequencies are $1/r$ and $r$. The obstruction uses only that their product is one.

No conclusion about general Lorentz transport or gravity follows by dropping any of these premises.

## Eliminating both clocks

At either observer use index $i$ for the shared incoming ray, then $j,k$ in order 96, 0 at A and 35, 37 at B. Let $a,b,c$ denote the survey cosines for $ij,ik,jk$. From the local inclusion frequencies $p$ compute
$$
 a^2=1-\frac{p_{ij}}{p_i p_j},\quad
 b^2=1-\frac{p_{ik}}{p_i p_k},\quad
 c^2=1-\frac{p_{jk}}{p_j p_k},\quad
 d^2=\frac{p_{ijk}}{p_i p_j p_k}.
$$
Here $d$ is signed normalized volume. The Gram determinant fixes $abc=(d^2-1+a^2+b^2+c^2)/2$, nonzero on every record. Thus $c=fab$ for a known rational $f=abc/(a^2 b^2)$. The three signs of $a,b,d$ suffice. The replay checks consistency with $c^2$ separately.

In [stereographic coordinates](OPTICAL.md#can-the-two-surveys-actually-be-realized), write $-t/h,(1-t)/h$ for the local external directions relative to the pole $i$, and $-w/R,(1-w)/R$ for their survey counterparts. Here $h>0,t\in\mathbb C$ stay fixed on a given observer's book across schedules. All directions are distinct by the survey triples and invertibility. With $z=1-c$,
$$
 2z R^2=(1-a)(1-b),\quad
 2z |w|^2=(1+a)(1-b),\quad
 2z\,\Re w=z+a-b,\quad 2z\,\Im w=d .
$$
Put $X^2=h^2+|w-t|^2$. The pole frequency multiplies by $h/R$ on passage to the survey. The opposite survey ray has coordinate zero. Its local angle from the pole has one minus cosine $2h^2/X^2$. Equating the null inner product of the two shared rays in the local frames and the survey, then cancelling the reciprocal count ratios, requires
$$
                  X_A^2 X_B^2=R_A^2 R_B^2 .
$$
This condition no longer contains the two clocks.

## A certificate for all orientations

For each observer put $u=(h^2+|t|^2,\Re t,\Im t,1)$ and write
$$
 L=(2z,-2(z+a-b),-2d,(1+a)(1-b)),\qquad E=(1-a)(1-b).
$$
So $L u=2z X^2$ and $E=2zR^2$. Using $u$ for A and $v$ for B gives seven bilinear equations
$$
 (L_Au)(L_Bv)-E_A E_B u_4v_4=0.
$$
Multiply each equation by each of the 20 cubic monomials in $u$. These 140 equations are linear in the 140 products of one of the 35 quartics in $u$ and one coordinate of $v$. **The coefficient matrix is invertible.** All products would have to vanish, yet $u_4^4v_4=1$.

Here is the exact verification, including its treatment of the signs.

* The 42 positive rational numbers $a^2,b^2,d^2$ from the fourteen local triples are independent modulo rational squares. For every odd prime from 79 through 1999 avoiding the numerators and denominators, record a zero if each reduced number is a nonzero square and a one otherwise. The binary rows reach rank 42. A nonempty subproduct that was a rational square would give a nonzero vector annihilated by every row.
* Thus adjoining these 42 roots allows all independent sign changes by field automorphisms. Inductively the products of the earlier roots are a basis with distinct characters under their sign flips. An element whose square is a nonzero rational must be an eigenvector under every flip, hence a rational multiple of just one such product. Independence therefore keeps each next root outside the previous field. Its two choices double the basis and each earlier flip extends. It suffices to show nonvanishing of **one** determinant. The argument does not apply a field automorphism to unknown clock or sky parameters.
* Reduce the coefficients modulo the prime 10007, using a square root of $-1$ since $10007\equiv3\bmod4$. Every denominator used is invertible. A square in the prime field has a root there, and a nonsquare is minus a square. The replay verifies the chosen roots by squaring. Since products of distinct formal roots are a rational basis, an exactly zero determinant would reduce to zero under this evaluation. Equivalently, first expand in the basis over rationals with denominator prime to 10007 and then reduce. This only reduces the coefficient ring used in the calculation.
* Write each row as $A+iB$. Its two rows over the prime field are $(A,B),(-B,A)$, the coordinates of the row and its multiple by $i$. Elimination gives **rank 280**. Replacing the last survey by a copy of its predecessor drops the rank to 240. The latter is a control on independence. It does not prove six surveys have a physical fit.

These exact counts impose the obstruction even though small changes in the signal assumptions can restore a fit. They give no error tolerance for a noisy physical instrument. [Changing the angle of the two signals](BEND.md) and [allowing the incoming directions to move](PROJECTION.md) lead to different predictions for the local send direction.

Run `python3 -IBS seven.py` for the records, determinant certificate, signed projections and two clock controls. Run `python3 -IB seven.py --acquire` in the model environment to repeat G through J natively and check their uncompressed bytes. [A47 and F](dense.py) and [D47](frames.py) have their own native replays.
