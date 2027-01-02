# Can 33 and 38 use the same two optical signals?

**2a and 2b · A calibration test at 33 and 38.** Can both observers keep their three incoming bearings fixed and read their own turns as optical frequencies with a stable relative conversion? **Yes on three schedules. No on all four**, under the transfer and survey assumptions below. A relative conversion varying by less than 0.3% suffices for all four. That variation is a fitted possibility. The records alone do not measure a change in clock rate.

Start with the [FRAMES](FRAMES.md) schedules D1 and D47. Both observers can fit one optical survey per schedule, even with a fixed conversion between their turn units. With that conversion at least one observer must change $1-\cos\theta$ for the angle between sending and receiving on the shared link by a factor exceeding **1.03644172**. This bound is sharp to the digits shown. Even with freely changing turn conversions the two openings cannot both stay fixed.

A separate test rules out one candidate for the incoming bearings. Taking them at both observers from the [installed regular face](../../../../PORTS.md) fails on D1 and D47 separately, even with freely changing send directions. These results concern a proposed optical interpretation of the records. The observers have yet to measure the bearings or the frequency conversions independently.

[Exact replay](optical.py) · [Single receiver](COLOURS.md) · [Two observers' records](FRAMES.md#three-readings) · [F and A47](DENSE.md#the-two-measurements) · [Reference law](../../../../SPEC.md)

[Seven surveys at one work volume](SEVEN.md) test the changing conversion beyond the four settings of this fit. With opposite signals even arbitrary conversions fail on that larger comparison. [A change of the shared signal angle](BEND.md) and [changing local bearings](TICKS.md) give separate controls.

## What the two observers compare

Use the seventeen workers after settlement at Level 2, seed 1492, with 14 million extra at 58. One surplus starts at 33 per trial. The first two schedules differ in their replacements at 37. Each observer counts its own turns of three issues. At 33 this includes one call to 38, and at 38 one issue to 33. Write $A=33$, $B=38$. Over a closed comparison the ratio $r$ of B's turns to A's turns is also the fraction of calls to B that return. The [child counts and balance](FRAMES.md#restoring-agreement-at-unchanged-rates) give
$$
 r=(3-144/329-r_{37})^{-1}
 =\begin{cases}658/1357&\text{D1},\\329/703&\text{D47}.\end{cases}
$$
Thus A receives $r$ and B receives $1/r$ on the shared link per own turn. Each sends one. This is a count comparison. No common elapsed time enters it.

Test the following additional assumptions.

1. In each local frame the three incoming streams and the shared outgoing stream are steady future null rays. Their frequencies are proportional to counts per own turn, with positive multipliers $a$ at A and $b$ at B. The incoming directions stay fixed locally between schedules. One proper Lorentz transformation per observer per schedule takes all four rays into the survey.
2. Each directed signal has the same frequency and propagation direction at both ends in the survey. The two directions on the shared link are opposite there. This assumes transparent transfer. It leaves the relative orientation around the link free.
3. Use one vote per completed trial for the [last-payment marks](FRAMES.md#three-readings). At each observer interpret the three single frequencies, three pair frequencies and triple as squared lengths, areas and volume in the survey. Use the resulting angles for the three incoming rays. **No mixed pair across the two triples is used.**

## One necessary comparison

At either observer let $i$ denote the shared incoming ray. Take $(j,k)$ from $(96,0)$ at A and $(35,37)$ at B. Put $g_{ij}=1-\cos\theta_{ij}$ in the survey, and define
$$
 R^2=\frac{g_{ij}g_{ik}}{2g_{jk}} .
$$
Use $h$ for the same positive quantity as $R$ computed in the local frame. It stays fixed. By the [three null inner products](COLOURS.md#a-proposed-relation-between-signals-and-bearings), the survey frequency of $i$ divided by its local frequency is $h/R$. Write $P=R_A R_B$. The two survey frequencies are therefore $\Omega_A=ra h_A/R_A$ and $\Omega_B=(b/r)h_B/R_B$, indexed by receiver.

Let $s_A,s_B$ denote $1-\cos\theta$ between the incoming and outgoing propagation directions on the shared link, each in its own local frame. The same inner product of the two signals must hold in all three frames, so
$$
 r a^2 s_A=2\Omega_A\Omega_B=\frac{b^2}{r}s_B,\qquad
 \sqrt{s_A s_B}=\frac{2 h_A h_B}{P}.
$$
The second equality cancels both turn conversions. If $b/a$ stays fixed, the D47 to D1 ratios of $s_A,s_B$ must be
$$
 \frac{P_1}{P_{47}}\frac{r_1}{r_{47}},\qquad
 \frac{P_1}{P_{47}}\frac{r_{47}}{r_1}.
$$
For a positive reading define its change factor as larger over smaller. The larger of these two change factors is exactly the change factor of $P$ times $r_1/r_{47}$.

For each local survey the magnitude of a dot product follows from $\sqrt{p_i p_j-p_{ij}}$. The determinant equals the measured triple for the all-positive signs. Its only sign-sensitive term is twice the product of the three nonzero dot products. Thus the signs of $ij$ and $ik$ determine that of $jk$ by multiplication. There are four choices per observer. List the two signs first for A then for B. Values are rounded down within $10^{-8}$.

| Survey signs allowed | Minimizer D1 → D47 | Least change of $P$ | Least larger change of $s_A,s_B$ with fixed $b/a$ |
|---|---|---:|---:|
| All 256 transitions | `++ --` → `-- +-` | 1.00032107 | 1.03644172 |
| Same signs, 16 choices | `+- +-` → `+- +-` | 1.00289271 | 1.03910623 |
| All acute | `++ ++` → `++ ++` | 1.00423523 | 1.04049723 |

A discriminating measurement would compare both local openings before and after changing the replacements at 37. With stable relative turn units and all survey angles acute, A must see $s_A$ increase by a factor in $(1.04049723,1.04049724)$ and B must see $s_B$ decrease by a factor in $(1.03173940,1.03173941)$. With unknown relative units, compare their geometric mean instead. These bounds assume the exact cycle frequencies.

## Can the two surveys actually be realized?

To check sufficiency, put the incoming shared direction at the north pole in both descriptions of each triple. Use stereographic coordinates $z=\cot(\theta/2)e^{i\phi}$ with $\theta$ measured from that pole. The reverse survey direction is zero. Rotate around the pole so that the two external survey coordinates are $-w/R,(1-w)/R$, in that order. Indeed
$$
 |w|^2=R^2(2-g_{ij})/g_{ij},\qquad
 |1-w|^2=R^2(2-g_{ik})/g_{ik}.
$$
These formulas follow from $1-\cos\theta_{jk}=2|z_j-z_k|^2/[(1+|z_j|^2)(1+|z_k|^2)]$. They determine $w$ up to complex conjugation. Use $-t/h,(1-t)/h$ for the two external local directions, with $t$ fixed between schedules.

The map from local to survey coordinates is $z'=(hz+t-w)/R$. To see why, let $U=(k^0+k^3)/2$, $V=(k^0-k^3)/2$, $W=(k^1+i k^2)/2$ for a null vector. Then $z=W/V$ away from the pole. With $D=h/R$, $c=(t-w)/R$ the transformation
$$
 V'=V/D,\quad W'=W+cV/D,\quad
 U'=DU+2\operatorname{Re}(\bar cW)+|c|^2V/D
$$
preserves $UV-|W|^2$ and is connected to identity. It gives the required map and multiplies the pole frequency by $D$. Conversely, preserving inner products against the pole and between finite directions forces a Euclidean similarity of scale $D$ in this plane. Proper orientation and the ordered external directions fix its rotation. This also shows why one must test both possible handednesses.

Hence the local send direction has coordinate $(w-t)/h$. Write
$$
 X^2=h^2+|w-t|^2,\qquad s=2h^2/X^2.
$$
For equal turn conversions $a=b$ the two inner product tests become
$$
 X_A^2=P r h_A/h_B,\qquad X_B^2=P h_B/(r h_A).
$$
These equations suffice. The directions match by construction and the inner products with the incoming ray fix the outgoing survey frequency uniquely. The two survey triples can be oriented with opposite poles in the same three-space.

Take $h_A=1/20,h_B=1/4$ for an existence proof. At each observer the two schedules give two circles for its **one** local $t$, centred at their respective $w$ with radii $\sqrt{X^2-h^2}$. In each minimizing case in the table the distance between centres lies strictly between the absolute difference and sum of these radii. Choose positive imaginary parts for $w$ except at B on D47 in the `+- +-` case. The [replay](optical.py) verifies these strict inequalities with rational bounds. Either intersection supplies a fixed local sky. The scales here are examples chosen for this test. They do not establish the physical turn units or directions.

## Test of the regular face

For arbitrary positive turn conversions a necessary condition is $X_A X_B/P=1$. Take all three incoming cosines locally to be $1/\sqrt5$, as for directions to the three vertices of a regular icosahedral face. Then $h^2=(1-1/\sqrt5)/2$, $\operatorname{Re}t=1/2$ and $(\operatorname{Im}t)^2=1/4+1/(2\sqrt5)$. Over all 64 sign and handedness choices per schedule the smallest larger-over-smaller ratio of $X_A X_B/P$ and one exceeds **1.01203013 on D1** and **1.00394185 on D47**. This excludes interpreting both sets of local incoming bearings by that face under these optical and survey assumptions. The installed port labels themselves remain compatible with the payment books.

## A third schedule predicts a local comparison

Now include [F](DENSE.md#the-two-measurements). It changes the two outer streams at 33 while keeping $r_F=r_1$. Continue to allow the local sending directions to vary. First require that the signs of the **survey dot products** stay unchanged and that the handedness of each ordered survey triple stays unchanged. The signs distinguish acute and obtuse angles. Handedness is the sign of the oriented volume, equivalently the choice between $w$ and $\bar w$ once a reference orientation has been chosen. Neither convention restricts the sign of a frequency shift.

With $b/a$ fixed across the three schedules, **only two of the sixteen sign pairs fit**. Both force the 38 direction at 33 to be acute to 96 and obtuse to 0. At 38 both force 35 and 37 to be acute to each other. The two alternatives disagree on the sign of a change that either observer could measure.

| Survey signs at 33 and 38 | $s_A(F)/s_A(\mathrm{D1})=s_B(F)/s_B(\mathrm{D1})$ |
|---|---:|
| `+- ++` | 1.00160185 |
| `+- --` | 0.99789613 |

Thus the smallest distinguishing test under these assumptions is to ask one observer whether its opening increased or decreased. The unweighted marks alone leave both answers open. If all angles are acute and one allows handedness to change, exactly one choice of relative handedness survives. At 33 the D47 survey has opposite handedness to D1 and F. At 38 all three have the same handedness. This control explains the role of oriented bearings.

Here is a test for existence. Index schedules by $p$ and set
$$
 \delta=\frac{a h_A}{b h_B},\qquad
 M_p=P_p r_p,\qquad N_p=P_p/r_p .
$$
The required equations become
$$
 h_A^2+|w_{Ap}-t_A|^2=M_p\delta,\qquad
 h_B^2+|w_{Bp}-t_B|^2=N_p/\delta.
$$
At A let $d=t_A-w_{A1}$ and $u_p=w_{Ap}-w_{A1}$, with complex coordinates regarded as two real components. Subtraction gives
$$
 2u_p\cdot d=|u_p|^2+(M_1-M_p)\delta
$$
for D47 and F. The two equations have independent rows in every tested case. Thus $d=d_0+d_1\delta$, and
$$
 Q_A(\delta)=M_1\delta-|d_0+d_1\delta|^2=h_A^2 .
$$
At B use $N,1/\delta$ in the same calculation and multiply by $\delta^2$ to get $Q_B(\delta)=\delta^2 h_B^2$. Both quadratics are concave. Positive scales require their positive intervals to overlap. In the survivors the endpoints strictly interlace. For **any** prescribed positive $b/a$ the quadratic $Q_A-(b/a)^2Q_B$ has opposite signs at the two ends of the overlap. Its unique interior root gives the two local skies by the preceding equations. In particular the predictions in the table hold without choosing a special relative conversion.

## A fourth schedule rules out a fixed relative conversion

Add [A47](DENSE.md#the-two-measurements), which has $r=329/710$. Now allow every sign and handedness to vary separately at each observer on each schedule. Even then **none of the 4,194,304 choices works** with the same incoming triples and fixed $b/a$. The obstruction uses all four sets of readings together. It does not follow from local failure of the squared-area test. All four schedules pass that test at both observers.

For each observer $u$ choose a nonzero vector $c_u$ perpendicular to the three columns $1,\operatorname{Re} w_u,\operatorname{Im} w_u$ on the four schedules. The replay uses the signed three-row minors divided by a positive common scale for that observer. Define
$$
 J_u=\sum_p c_{up}|w_{up}|^2,\qquad
 L_A=\sum_p c_{Ap}M_p,\qquad L_B=\sum_p c_{Bp}N_p .
$$
Multiplying the four equations at each observer by the corresponding coefficients eliminates $t_u$ and $h_u$. Necessarily $J_A=\delta L_A$ and $J_B=L_B/\delta$, hence
$$
                         J_A J_B=L_A L_B .
$$
No division by a possibly small minor is needed. Each observer has $4^4$ sequences of signs and $2^3$ relative choices of handedness. Reflecting all four coordinates of one observer leaves its equations unchanged. This gives $2048^2$ comparisons.

For a check by integers, $L_A$ is a four-term dot product of $(c_{Ap} r_p R_{Ap})_p$ with $(R_{Bp})_p$ and similarly for B with $1/r_p$. The replay encloses $J_A,J_B$ and each dot product input within $10^{-15}$ of a grid value. All inputs and grid values have magnitude below 3. Thus each dot product has error at most $24\times10^{-15}$ and magnitude at most 36. The difference of the two products in the test has error at most $(2\cdot36\cdot24+6)10^{-15}$. Even after subtracting this allowance, every absolute difference exceeds $10^{-12}$ in the replay's normalization. This arithmetic margin depends on the choice of scale for the minors. A physical discrepancy would need an independent comparison of readings.

## How stable would an independent clock test have to be?

Keep the survey signs and handedness fixed at each observer. The largest relative conversion $b/a$ must exceed the smallest by **more than 20 parts per million**. If all survey angles are acute the lower bound rises to **110 parts per million**. These are necessary bounds on the spread, with no claim of optimality. They assume the exact archived counts and stated optical transfer.

Indeed the ratio of largest to smallest $\delta_p$ equals that for $b/a$. Call this ratio $1+\rho$. Put $A_p=c_{Ap}M_p$ and $B_p=c_{Bp}N_p$, and let $T_A,T_B$ be the sums of the absolute values of the respective four terms. We must have
$$
 J_A J_B=\left(\sum_p A_p d_p\right)\left(\sum_p B_p/d_p\right),\qquad
 d_p=\delta_p/\min_q\delta_q .
$$
Each $d_p$ and its reciprocal differ from one by at most $\rho$. Expansion gives
$$
 |J_AJ_B-L_AL_B|\le \rho(|L_A|T_B+|L_B|T_A)+\rho^2T_AT_B.
$$
With the same rounding allowance on the left and $24\cdot10^{-15}$ on every sum on the right, the replay excludes $\rho=0.000020$ for all 16 fixed sign choices and $\rho=0.000110$ for the all-acute choice. A sufficiently precise upper bound on the spread would therefore test this reading of the two clocks.

## A control with changing conversion

Keeping the two incoming triples, survey signs and handedness fixed, all four schedules can fit with the largest $b/a$ less than **1.003** times the smallest. This example gives an upper bound on the variation sufficient for a fit.

Choose `+- --` with all imaginary parts of $w$ positive. Set $t_A=0.8+0.7i$. For a trial value $H=h_A^2$ take
$$
 U_p=H+|w_{Ap}-t_A|^2,\qquad V_p=P_p^2/U_p .
$$
We need $V_p=h_B^2+|w_{Bp}-t_B|^2$. Subtract the first equation from the next two as before to obtain $t_B$, then recover $h_B^2$ from the first. At $H=0.3651496057$ and $0.3651496058$ the residual on the fourth equation has opposite signs. It is continuous between them and $h_B^2$ stays positive throughout. At a root the required relative conversions are
$$
 (b/a)_p=\frac{h_A}{h_B}\frac{P_p r_p}{U_p}.
$$
The replay bounds their spread over the whole bracket. This is a fit using the four sets of counts. An independent measurement of how each turn relates to frequency would test the extra freedom.

Run `python3 -IBS optical.py` here. It replays the checked books via [frames.py](frames.py) and [dense.py](dense.py) and uses [colours.py](colours.py) for rational enclosures of the angular inputs. The construction compares directions and frequencies at the two receivers. It supplies no flight paths, motion between trials, independently calibrated clocks or gravitational response.
