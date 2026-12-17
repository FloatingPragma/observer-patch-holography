# Does the far link keep its phase between turns?

**OW-27 · 2a.** The [two-port test](TWO_PORT_PLAN.md) measures the
side and time of a first return on fork 204. The [signed readings at
visit four](two_port.json) distinguish the registered electric action
from counting that action only during an active exchange. Both give the
same isolated hop probabilities, the same returns through visit two and
the same mean of three AC appointments. The distinction survives the
actual integer field settings.

Use the [same launch and instrument](two_port.py). The pilot supplies
the signed field change from $2+d$ to $d-2$ on the right outer link HJ.
It determines the detuning $x=-2d/27$ in generator radians per write
under the [declared electric law](../../SPEC.md#release-and-detection).
The marker is label 1 among labels 5. The phase comparison is between
placements with 1 at J or elsewhere. Let $\lambda$ multiply this
detuning only when the link is idle. The registered value is 1.
Keep the active gate fixed.

## A comparison on the stored attempts

For one wing let $r=(1-i)/2$, $t=(1+i)/2$, $g=\pi/4$. The inner
and outer layers on C,H,J are

$$
 U=\left(1\oplus\begin{pmatrix}a&b\\b&c\end{pmatrix}\right)
 \left(\begin{pmatrix}r&t\\t&r\end{pmatrix}\oplus z\right),\quad
 \begin{pmatrix}a&b\\b&c\end{pmatrix}=
 \exp\left[-i\begin{pmatrix}g&-g\\-g&g+x\end{pmatrix}\right],
 \qquad z=e^{-i\lambda x}.
$$

The last AC turn mixes the two wing returns. For left and right
amplitudes $f_n,h_n$ and input sign $s=\pm1$, its two outputs
are $(f_n-s h_n,i(f_n+s h_n))/2$ up to common phase. Thus the X
analyser gives $X_n=-s\,\mathrm{Im}(\bar f_n h_n)$, scoring every
earlier hit and every miss at $n$ as zero. Exchange the wing settings
or reverse the sign to negate X. A sharp AC read before analysis
would destroy this comparison. Each stop uses separate copies.

First returns at one and two have amplitudes $r,t^2a$. At four
the two intervening misses allow zero, one or two idle exposures,

$$
 h_4=t^2(r^2a^3+2rab^2z+cb^2z^2).
$$

At $d=2$ with left wing balanced, $s=1$, predicted $X_4$ is
−.056659 at $\lambda=1$ and −.029537 at zero. After the two sign
corrections, the three [banks](two_port.json) give signed sums
−58840, −59394 and −59141 on $2^{20}$ attempts each. The pooled
reading −.056386 implies **$.92<\lambda<1.06$ on $[0,2]$** with
.0016 error. The [interval test](test_reciprocal_port.py) verifies
strict decrease on eight covering intervals. The triangle bound on
$h_4$ gives $\mathrm{Var}(X\text{ score})\le(|f_4|^2+|h_4|^2)/2<.20$.
For $N$ independent draws Bernstein gives a failure bound
$2\exp[-N\epsilon^2/(2(.20+2\epsilon/3))]<10^{-7}$, allowing an
extra $10^{-10}$ on the mean for bin rounding. This is a retrospective
check on simulated frequencies with calibrated gates and X analyser.
All integer $d$ leave the exact alias $\lambda\mapsto\lambda+27\pi$.

## What the full signed delay would measure

At equal fields the derivative with respect to **right detuning**
of $\sum X_n$ is $s(1+\lambda)$. At zero common detuning,

$$
 \partial_x\sum n X_n=s(8+9\lambda+4/\pi).
$$

For the registered turn the slopes are $2s$ and $s(17+4/\pi)$.
These slopes refer to an analytic continuation. The integer field
has no infinitesimal steps. The signed moment
weights the measured X contrast by the return appointment. The
unweighted clock alone cannot supply it.

To verify, put $Q=\mathrm{diag}(0,1,1)$, $K=QU$, $v_k=K^k e_C$.
At a common setting with $b\ne0$, $K$ has spectral radius below one.
A lossless eigenvector must have zero C component, then zero H by
transmission to C and zero J by transmission to H. Hence the sums
and their derivatives converge locally. The return is $e_C^*Uv_k$
at $n=k+1$. Since $I-KK^*=e_Ce_C^*$, $\sum v_kv_k^*=I$.
Writing a dot for the right derivative, unitarity gives

$$
 \bar h_{k+1}\dot h_{k+1}
 =v_k^* U^*\dot U v_k+v_k^*\dot v_k-v_{k+1}^*\dot v_{k+1}.
$$

The sum is $\mathrm{tr}(U^*\dot U)=-i(1+\lambda)$ by the determinant.
The weighted sum is $\mathrm{tr}(S U^*\dot U+G)$, with
$S=\sum(k+1)v_kv_k^*$ and $G=\sum\dot v_kv_k^*$.
At zero detuning, differentiating the active block gives
$\dot a=-ir/2+t/(2g)$, $\dot b=-it/2$ and $\dot c=-ir/2-t/(2g)$.
The [exact check](test_reciprocal_port.py) substitutes these and
$\dot z=-i\lambda$ in $S=I+KSK^*$ and $G=Q\dot U U^* Q+KGK^*$,
then evaluates the trace. At equal fields $f=h$, giving the signed
identities above.

**2b · Limit.** This identifies a relative phase per idle write under
the fixed active calibration. The angular sign is a coherent contact
reading. A physical light bearing, proper duration and a common
gravitating source still require independent evidence.
