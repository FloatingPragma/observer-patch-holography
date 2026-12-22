# A remote reversal at equal initial cost

A pulse at 1 meets two different preparations. Both add half a unit to
the first electric cost. One gives **no change in any ring meter during
the hold**. Reversing just the current between 8 and 17 changes the third
closing meter at 1 and predicts which exit 11 takes. Even averaging over
the two source polarities leaves a signal. The ordinary nonlinear field
response accounts for it without any change in clock rate.

[Plan](PLAN.md) · [Settlements](runs.py) · [Reader](flip.py)
· [Results](flip.json) · [Independent checks](test_flip.py)

## 1 · What stays fixed

Use receiver 0's delivered history after settlement. All twenty homes
agree on these records. Each origin has the reference interval
$\pi/(6\ln 3)$ per active write. A matched comparison uses common meter
errors across controlled runs. This lets us test small effects much more
precisely than a single history could. Each arm used the full Relay law.
The reader checks both contact words in actual visit order and the
replies through write 36. It takes all 64 fresh triples, 18 calibration
triples and eight reversals. The separate clock bisections are excluded.

Orient each contact from the lower home to the higher. Write $f_k$ for
the vector of gains at the lower endpoints at write $k$. Let $D$ have
column $+1,-1$ at these homes and let $C$ list the twelve oriented
five-contact rings in its columns. The delivered graph gives $DC=0$
and ranks 19 and 11. Thus $C^\top x=0$ exactly when $x=D^\top h$.
For integer $x$, fix one value of $h$ to zero and integrate along a
spanning tree to obtain integer $h$. A cut of homes is one example.

**Finite implication for any compatible continuation.** Suppose two
histories start with identical electric readings before noise and with
links equal up to central factors $\exp(Y b_e)$ with $C^\top b=0$.
Here $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$.
Whenever $C^\top\Delta f_k=0$ through write $r$, set
$z_k=\sum_{j=1}^k\Delta f_j$. The electric difference after write $r$
is $Y z_r$ edge by edge. The link factor at the following opening is

$$
 \exp\!\left[Y\left(b_e+\frac13\sum_{k=1}^r z_{k,e}\right)\right].
$$

Indeed, the factors commute with every allowed block and multiply to
the identity round each ring. This also holds when varying any one
link on the right, so the entire [force](../../unison_loom/connection.py)
is unchanged even on a noncommuting background. The current adds
$Y\Delta f_k$, then the drift multiplies the link by the factor for
$z_k/3$. Induction proves the assertion. With matched errors both
opening meters at the next write and the present close shift by $z_r$.
All four ring channels stay equal through the next opening. Open-path
hands, priorities and future choices require separate tests. The
hypothesis concerns the **actual** gains through the specified write.

The [action calibration](../../unison_loom/ACTION.md) gives an electric
cost difference $(2z_r\cdot y(E_r)+\|z_r\|^2)/12$, where $y$ is the
central projection and $E_r$ refers to the neutral arm. In our intact
triples the first gain is $s e_0+q w$, where $s=\pm1$, $q=0,\pm1$
and $w=D^\top 1_S$ is the six-edge cut in the plan. The only later
gain through 36 is the same reply in all three arms. Thus $z_r=q w$.
For the recorded 30-component closing meters $p$ the measured contrast

$$
 \frac{(\|p_+\|^2+\|p_-\|^2)/2-\|p_0\|^2}{12}
 =\frac{6}{12}
$$

cancels the common error and the cross term at every held write.
The largest absolute residual was $3.02\times10^{-14}$ rounded.
Residuals for closes, both following opening meters and ring channels
were each below $6\times10^{-14}$. The source is measurable on the cut.

## 2a · The polarity-even response at home 1

Reversing edge 25 gives $w'=w+2e_{25}$. Put $c_e=C^\top e_e$ and
$L=C^\top C$. The [earlier signed launches](../exchange/DEPTH.md)
recover $c_e$ as nine times the arcsine of the write-two imaginary
triplet difference divided by six. We checked both needed columns
and the earlier fitted $L$ against contact incidence within
$2.4\times10^{-14}$. The full first turns recorded here give identity
initial links. Subsequent central kicks keep the links central, even
though new hand turns need not be central. In this preparation define

$$
 G(v)=\frac{12}{25}\big(\sin(v/3)+\sin(v/2)\big),\qquad
 v_2=(s c_0+2q c_{25})/3,\qquad v_3=2v_2-LG(v_2)/3 .
$$

Here $v_k$ is the opening ring angle vector. The two columns have
disjoint supports. The sender's rings 0 and 1 have coefficients
$(1,1)$ in $c_0$, $(6,6)$ in $Lc_0$ and $(-1,0)$ in $Lc_{25}$.
Consequently their third angles are $(v+qa,v)$ where
$v=s(2/3-2G(1/3))$ and $a=G(2/3)/3$. The first two closes on edge 0
are unchanged. The predicted third shift and its polarity average are

$$
 d_q=G(v)-G(v+qa),\qquad
 \frac{d_++d_-}{2}=\frac{24}{25}\sum_{j=2,3}
 \sin(v/j)\sin^2(a/(2j)).
$$

For $s=+1$ the observed $d_+$ and $d_-$ were $-0.03437219$ and
$+0.03461016$. The average was $s$ times $0.000118980933506$ for
both pulse signs and gates 5 and 6. With both exits available 11 chose
A for positive $q$ and B for negative $q$ in all eight reversals.

**The cost match is initial.** At the second close the difference
from neutral is $q(w'-u C c_{25})$ where $u=G(2/3)$.
Since $c_{25}^\top Lc_{25}=12$, the even cost is now
$(6-8u+12u^2)/12=0.39385758$. The real ring readings give the second
opening potential contrast
$12(5-3\cos(2/9)-2\cos(1/3))/25=0.08825081$.
This test supplies neither a conserved matter energy nor an
identification of that energy with gravitational stress.

## 2b · Which current differences can the rings recover?

This further inversion is retrospective. Hide the gains and electric
meters. Compare the four ring readings at successive common writes.
With the same full-turn start, write $m_k=C^\top\Delta f_k$.
Each entry is an integer from $-10$ to $10$ because each pentagon has
five unit-bounded contacts. The angle difference starts with
$\delta v_0=\delta v_1=0$ and obeys

$$
 \delta v_{k+1}=2\delta v_k-\delta v_{k-1}
                 -L\Delta G_k/3+m_k/3 .
$$

The complex trace differences $\Delta T_3,\Delta T_2$ compare
$3\exp(iv/3)$ and $2\exp(-iv/2)$ between arms. Common errors cancel.
Thus $\Delta G_k=0.08\,\mathrm{Im}(2\Delta T_3-3\Delta T_2)$.
For each proposed next angle difference $d$ on one ring, the next
traces $A=\Delta T_3/6$, $B=\Delta T_2/4$ must satisfy

$$
 (|A|,|B|,\mathrm{Im}(A^3 B^2))=
 (|\sin(d/6)|,|\sin(d/4)|,\sin^3(d/6)\sin^2(d/4)).
$$

The product cancels the unknown midpoint phase. Distinct candidates
$d,d'$ differ by at most $20/3<4\pi$. Equality of both magnitudes would
then require $d+d'$ to be a multiple of both $6\pi$ and $4\pi$.
For a sum divisible by $12\pi$ the third quantities have opposite
signs. If zero, the identical magnitudes require both angles to be
multiples of the same period $6\pi$ or $4\pi$, also impossible.
Hence the signed current difference is unique at each step. This
leaves exactly the gradient ambiguity above in the ring comparison.
The last common gain has no subsequent common reading to test.

| Paired histories | Pairs | Tested writes | Writes with circulation difference | Nonzero signed entries |
|---|---:|---:|---:|---:|
| Fresh against neutral | 128 | 5,251 | 118 | 514 |
| Calibration against neutral | 36 | 1,480 | 98 | 488 |
| Reversal against neutral | 8 | 326 | 46 | 192 |

All 84,684 entries agreed with the contact words. An independent
check used the change of the closing meters and the measured kick.
The largest correct discrepancy was below $3.2\times10^{-14}$.
Every wrong candidate missed at least one feature by more than
$2.37\times10^{-6}$. The pairs reuse observations.

After release 66 of the 164 intact comparisons had a first nonzero
circulation with a subsequent common reading. The first triplet
change on each ring has magnitude $6|\sin(m/18)|$ for that ring's
current difference $m$. The peak errors were below $8\times10^{-14}$.
The other comparisons need not stay quiet beyond the recorded interval.

**Resolution in one history.** Consider just the second ring readings
with known $s$, equal prior probabilities for neutral and positive
reversal, and independent Gaussian errors of variance 3 per component.
The mean separation is
$D_*=\sqrt{2[(6\sin(2/18))^2+(4\sin(2/12))^2]}$.
The optimal accuracy from this instrument alone is
$\Phi(D_* / (2\sqrt3))=0.64937$ by projection along the difference.
The exact inverse relies on matched errors across preparations.
These comparisons establish neither spatial depth nor a gravitational
clock shift.
