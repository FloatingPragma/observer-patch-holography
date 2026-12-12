# Can one positive clock to light conversion survive a change of source strength?

At a fixed receiver B compare the colour hand and the signed optical response on copies of the same standing preparation. At A compare the outgoing field work of red and blue on the same gate programme. **For a mixture of $m$ absolute winding counts, proportional responses with one positive ratio at $m$ specified strengths force strictly less outgoing work for red.** This tests the proposed identification of the active source with a positive red-minus-blue field work. The work of the whole controller and the rest mass of a free body are separate measurements.

[Gate programmes](NOTE.md) · [Two-exit calculation](response.py) · [Sender work](../NOTE.md) · [Standing preparation](../../../../standing/NOTE.md) · [Finite proof](Transfer.lean)

## What the observers compare

Use $h=1/3$, $S=\sin h$, $C=\cos h$, $K=\kappa=18$, and $D=3$ equally likely gateways. Fix a finite distribution of signed tickets before the comparison. Sender and receiver draw independently from this same distribution. For each distinct lap count $j>0$ put $w_j=4j$. Write $p_j$ for the sum of the shares of $+j$ and $-j$, $d_j$ for their difference. Thus $\sum p_j=1$. The sign selects the common exchange angle. It leaves the colour gap unchanged.

At B use the [stationary Gaussian](../../../../standing/NOTE.md) with excess magnetic variance $v$. Keep the spectral and angular profiles fixed. Scaling both displacement amplitudes by $\sqrt{k}$ multiplies the variance by $k$. Work on matched blank and occupied copies, keeping both exits. Let $V$ be the [one-turn blank visibility](../../../../flight.py), $V_j=V^{w_j^2}$ and
$$
 U_j(v)=V_j[1-\exp(-w_j^2 v/(2K^2))].
$$

* On stopped copies B reads the two colour quadratures. The occupied-minus-blank change of the addressed coherence is $-iS U_j$. Remove the idle phase $h$, take minus the imaginary part and divide by $Dh$ for the fractional loss per unit encounter density. Only the designated gateway carries the hand.
* On fresh copies B compares opposite pilot signs. For incident magnetic amplitude $u$ the occupied-minus-blank current on a ticket of sign $\sigma$ is $-\sigma w_j C U_j\sin(w_j u/K)/2$. Every gateway couples to the pilot. The negative slope at zero divided by $2h$ gives the local optical slowness coefficient. A finite reading at a known $u$ with nonzero sine determines the same slope for that ticket by the displayed sine law.
* At A the two colour preparations emit the same mean current. For one addressed encounter their quadratic current difference is $-\sigma S w_j^2$. The six links and the gateway draw give the field work difference per sender draw.

The resulting readings are
$$
 L(v)=\frac{SC}{Dh}\sum_j p_j U_j(v),\qquad
 N(v)=\frac{C}{4hK}\sum_j d_j w_j^2 U_j(v),\qquad
 \Delta W=-\frac{6hS}{2KD}\sum_j d_j w_j^2.
$$
Here $L$ and $N$ are first variations in the appointment density at zero, exact in the standing variance. In a finite single-draw slab divide both by its number of site and count slots for derivatives in the draw probability. The local coefficient $N$ enters the propagation calculation. An integrated pulse delay or bearing also depends on the aperture and the intervening sites.

## Finite implication

Fix a positive variance $v_*$ at B. Use the blank and $k v_*$ for $k=1,\ldots,m$. Ask whether $N(kv_*)=\Lambda L(kv_*)$ at every setting for one $\Lambda>0$. Put
$$
 z_j=\exp[-w_j^2 v_* /(2K^2)],\qquad
 t=4KS\Lambda/D,\qquad b_j=d_j w_j^2,\qquad
 a_j=(b_j-t p_j)V_j .
$$
The comparison says $\sum a_j(1-z_j^k)=0$. It holds at $k=0$ by blank subtraction. Subtract consecutive identities to obtain
$$
 \sum_j a_j(1-z_j) z_j^k=0,\qquad k=0,\ldots,m-1 .
$$
The $z_j$ are distinct and lie strictly between zero and one. To eliminate one of them, subtract $z_i$ times each equation from the next. The remaining coefficients acquire the nonzero factors $z_j-z_i$. Induction makes those coefficients zero and the zeroth moment then fixes the last one. Since $V_j>0$, this gives $b_j=t p_j$ separately for every winding. Consequently
$$
 \Delta W=-\frac{6hS}{2KD}\,t < 0 .
$$

The Lean declarations `moments`, `calibration` and `work_negative` prove these steps for any finite number of distinct attenuations. They take the measured response formulas as inputs. The Gaussian preparation, charged gate implementation and work calibration are the physical hypotheses. The argument concerns exact equality. At finite resolution a small visibility or two close attenuations can make the inversion poorly conditioned.

## Holding the sender fixed

A more direct test changes red to blue at A on each background, leaving the sender distribution, position, receiver and lag fixed. The [two-hit identity](../NOTE.md) makes $\Delta W$ independent of background. At lag $n$ let $G$ be the free magnetic response at B to one unit circulation at A. For each receiving winding write
$$
 k_j(G)=\sum_i d_i[1-\cos(w_i w_j G/K)],\qquad
 F_j=-\frac{S}{D} k_j(G) V_j.
$$
The red-minus-blue change in the receiver's mean cosine is $-F_j\exp[-w_j^2v/(2K^2)]$. The factor $1/D$ in $F_j$ is the sender's probability of addressing the hand. In the formulas for $L,N$, replace $U_j(v)$ by $F_j\exp[-w_j^2v/(2K^2)]$. These are the local responses to the same marked sender, after comparing its two colours at each background separately.

For this test take $v=0,v_*,\ldots,(m-1)v_*$. If every $k_j(G)$ is nonzero, proportionality at those $m$ settings gives $\sum (b_j-t p_j) F_j z_j^k=0$ directly. The same elimination gives $\Delta W<0$ (`active_work_negative`). A receiver inside the interval before the first possible arrival has $G=0$ and gives no test. More generally an invisible winding cannot be eliminated.

For instance take B at $(32,0)$ on its 128th paired count after launch, first on blank, then on the standing preparation with $v_*=0.02056109$ at B. The free response is $G=0.0071679031$. With tickets $+1,-a$ at equal shares, $a=3,4$, the factors $k_j$ equal $[\cos(ay)-\cos(y)]/2$ for $y=4 w_j G/K$. Both are strictly negative at the two receiving windings since $0<y<ay<\pi$. The [record](readings.json) gives the following ratios in the `lag_4R` column.

| Tickets | Sender $\Delta W$ | $N/L$ on blank | $N/L$ on standing |
|---|---:|---:|---:|
| $+1,-3$ | +0.38778631 | 0.45782874 | 0.46373702 |
| $+1,-4$ | +0.72709933 | 1.95108595 | 1.95174006 |

Thus an exact positive conversion independent of background fails even when both of these local responses have the desired sign. This test permits a change of the bath while keeping the sender contrast fixed. It makes no claim of a background-independent ratio for a general metric.

## A control matched at vanishing variance

Take tickets $+1,-4$ with shares $1-q,q$. Choose the weights deliberately to get $N'(0)=2L'(0)$, where the derivatives here are in $v$. With $t=8KS/D$ set
$$
 A=(16-t)V^{16},\quad B=(256+t)V^{256},\qquad q=\frac{A}{A+16B}.
$$
The 1024-period blank gives $q=0.3022213455$ and $\Delta W=+0.4011419463$ per sender draw. This is a target-selected control. It passes the weak slope test with positive work. For $x=\exp[-16v/(2K^2)]$, $u=(1-q)A$ and $b=qB$, the choice gives $u=16b$. The discrepancy at finite $v$ satisfies
$$
 \frac{4hK}{C}(N-2L)=u(1-x)-b(1-x^{16})
 =b[(1-x^8)^2+2(1-x^4)^2+4(1-x^2)^2+8(1-x)^2]>0
$$
for every $v>0$ (`weak_match_misses`). At the centre the specified standing preparation has $v=1$. Compare it with a second preparation at twice that variance.

| $v$ | Hand loss $L$ | Optical coefficient $N$ | $N/L$ |
|---:|---:|---:|---:|
| 1 | 0.002936454 | 0.005890924 | 2.00613529 |
| 2 | 0.005800487 | 0.011664369 | 2.01092920 |

These are calculated ensemble readings. At $v=1$ the test needs resolution better than $1.80\,10^{-5}$ in $N-2L$ per unit encounter density. The example also shows why the finite obstruction leaves a weak-field theory with corrections of higher order in the source amplitude undecided. A varying ratio, a different measure of active mass or independently chosen sender and receiver laws requires its own comparison.

## Reproduction

From the RER root with the Collider checkout alongside it, evaluate the two exits at zero pilot for the hand and at one unit for the signed current. The neighbouring signed pilot comparisons are odd in the incident signal. The tolerance checks numerical reproduction of the table.

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
python3 -B -W error - <<'PY'
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.mixed import response as r
h, K, D = r.H, r.K, r.CHOICES
t = 8*K*np.sin(h)/D
a, b = (16-t)*r.V**16, (256+t)*r.V**256
q = a/(a+16*b)
work = -6*h*np.sin(h)*(16*(1-q)-256*q)/(2*K*D)
assert work > 0
print(q, work)
def read(lap, v):
    w = 4*abs(lap)
    def pair(x):
        hand = r.scalar_gate(lap, x)[0]
        current = (r.scalar_gate(lap, x, 1.)[1] - r.scalar_gate(lap, x, -1.)[1])/2
        return np.array([hand.imag*np.cos(h)/(D*h), current*w/(2*h*K*np.sin(w/K))])
    return pair(0.) - pair(v)
for v, expected in [(1, 2.00613529), (2, 2.01092920)]:
    hand, light = (1-q)*read(1,v) + q*read(-4,v)
    print(v, hand, light, light/hand)
    assert light > 2*hand and abs(light/hand-expected) < 5e-9
PY
file="$PWD/model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/radiation/optical_mass/gateway/active/mixed/Transfer.lean"
(cd Lean && lake env lean -DwarningAsError=true "$file")
~~~
