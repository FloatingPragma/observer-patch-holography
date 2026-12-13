# Two launches, one clock and the area of a noise ellipse

**Two outside pairs resolve both launches. Their first response has the same determinant on every active source preparation. Their noise ellipse shrinks when the work contact alone gets noisier.** Its area change determines the field work slope without source labels. The first returning determinant also changes, by exactly the amount predicted by one local clock.

[Choices](DESIGN.md) · [Replay](read.py) · [Records](readings.json) · [Checks](test_area.py) · [Finite algebra](Area.lean) · [One-contact capacity](../../../../../row_26/catalogue_source/stress/capacity/NOTE.md) · [Pilot and exchange clock](../NOTE.md)

## Resolve two pilots

Use the same matched voltage triple, ordinary opening and c5 blank as the [clock comparison](../NOTE.md). The contacts come from **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are simulated follow-ups. Keep the [writer's stationary support](../../../../../row_26/catalogue_source/stress/capacity/channel.py) on every copy. Its gradient is zero on the opening, clock and both outputs. Subtract matched static references for the pilot means. Keep the full standing voltages for the noise comparison.

Add 1360240000 to the addresses. On active copies send either sign of P on face 77348, W on 77341, or a counted combination. P uses the 1234–1569 side of its circuit, W uses 1229–1226. Each trip restores its six stocks. The disjoint circuits cost $(m^2+n^2)/6$ in field units for $m,n$ signed trips. Use separate flight copies for the two inputs and reverse each independently. Both signs include every opening exit. The pair calibration uses active copies since P uses the prepared colour. Neither sign nor the opening outcome is selected from the receivers' records.

At one, take the pilot-odd electric differences $x,y$ at 1594 → 1595 and 1243 → 1240, taps 10 and 23. The other ends read opposite signs. Each local hand marks the first paired free comparison. Neither contact saw the launch directly at zero. The incident matrix and [inverse](Area.lean) are

$$
 \binom{x}{y}=D\binom m n,\qquad
 D=\frac1{171}\begin{pmatrix}-5&1\\-14&-1\end{pmatrix},
 \qquad \det D=1/1539,\qquad
 (m,n)=(-9(x+y),9(14x-5y)).
$$

The two columns are independent on every preparation. Taking tap 7 instead of 23 gives zero determinant. Halving the common step divides the determinant by sixteen. A pulse with $(m,n)=(1,5)$ misses the clock completely while the second receiver records $-1/9$. The equal-work $(1,-5)$ gives $(-10/171,-1/19)$. The monitor takes half the difference of the two phase arguments under [pilot reversal](../NOTE.md). It measures $x/54$ in radians, retaining the two values $-5/9234$ and $1/9234$ on every mixture for P and W.

## A second work measurement from the scatter of individual readings

On copies without pilots measure the two contacts **together** at one, before any clock exposure. Use unwrapped signed electric readings. For comparison use both the active sample and the full mixture with active fraction $\epsilon=1/1024$. For the active-only calculation put $\epsilon=1$. The c5 fluctuations are common in law. The mean pairs for parked inputs are
$$
 (z,4-6z),\qquad z=(107,102,97)/204.
$$
A transfer adds $(-1,-1)/3$. Non-transfer and parking keep the original pair. The neutral blank gives zero mean. The [replay](read.py) obtains both entries from the gradient with both boundary completions. Each voltage has service probability $1/6+t x_i$ and park probability $1/6-t x_i$ within the active fraction. Here $x_i$ is a preparation weight, separate from the electric reading $x$.

Write $\Sigma=\left(\begin{smallmatrix}a&c\\ c&b\end{smallmatrix}\right)$ for the covariance at reference. On $x_i=(-1,0,1)$ both marginal means stay fixed. Summing the two outcomes and subtracting the parked comparison gives
$$
 \Sigma(t)=\Sigma+t\epsilon W'
  \begin{pmatrix}4/5&-2\\-2&-24/5\end{pmatrix},
 \qquad W'=25/1224 .
$$
The field-null direction $(1,-2,1)$ gives zero matrix. These formulas hold exactly throughout the permitted interval $|t|<1/18$. In particular the [two-sided measurement](Area.lean) gives a work estimate from the outside pairs alone,
$$
 W'=\frac{5}{4(b-6a+5c)}
 \frac{\det\Sigma(t)-\det\Sigma(-t)}{2t\epsilon}.
$$

### Why the sign is fixed even with unknown exterior faces

For the oriented face update put $K=C A^{-1} C^\top$. Its two-contact principal block is $\left(\begin{smallmatrix}20&-1\\-1&20\end{smallmatrix}\right)/19$. On the [c5 spectrum](../../../broadcast/NOTE.md), $0\le\lambda\le9$, the blank covariance function obeys
$$
 2\sqrt3\,\lambda\le 9\sqrt{\lambda/(1-\lambda/36)}
 \le 6\sqrt{3\lambda}.
$$
The lower bound gives a positive definite covariance, $a>3$ and $a+b-2c>7$, even before the positive semidefinite covariance of the means is added. For the upper bound, a unit contact with squared transverse norm at most $N$ has variance at most $6\sqrt{3N(20/19)}$ by Cauchy–Schwarz. For tap 10 both endpoints have degree two, giving $N\le1/3$ by [gradient subtraction](../../../../../row_26/catalogue_source/stress/budget/ONE.md). For 23, owner 1240 has [two enrolled contacts](../../../../../row_28/record_ball/capacitor/echo/direction/README.md) and 1243 has at most three. Subtract the gradient with potentials $1/5$ at 1243 and $-2/5$ at 1240. The remaining squared norm is at most $(2/5)^2+2(1/5)^2+(2/5)^2=2/5$. Hence each blank variance is below seven. The means lie between zero and $6/5$, adding at most $9/25$. Thus $a,b<15/2$. Writing $b-6a+5c=7(b-a)/2-5(a+b-2c)/2$ gives **$b-6a+5c<-7/4$**. At $t=1/20$ the two determinant readings on the diluted pair differ by more than $2.79\times10^{-6}$. Absolute errors below $4\times10^{-8}$ on each covariance entry suffice to resolve the sign since each determinant error is at most $30e+2e^2$ for entry error $e$. No such trial bank is claimed.

An operational area in **squared circuit counts** is the area of the unit covariance ellipse transformed back to the launch coordinates, $\pi\sqrt{\det\Sigma}/|\det D|$. It is invariant under any invertible linear change of the two recorded outputs if the same change calibrates $D$. For positive work slope this area decreases, even though the first variance increases and the capacity of the first contact drops. This is a second-moment resolution measure. The mixture need not be Gaussian. The area assigns neither an exact success probability nor a count of independent spatial cells.

## Separate a clock return from a change of area

On active flight copies apply the same exchange clock on 1573 → 1594 at counts one and two. Its second write first reaches these receivers at three with vector
$$
 u=(-20,1)/171=D(1,-15)^\top .
$$
Let $j,k$ be the changes of the pilot-odd clock write per unit mixture variation for the two launches. In the sine setting of the [clock survey](../NOTE.md) on the work direction, they are $-V\sin(\delta)\sin(1/324)\sin(5/11016)$ for the two phase differences $\delta$ above. Take determinants of the two received histories using convolution and divide the changed determinant by the reference determinant. After removing the common leading delay its first changed coefficient at lag two is $j-15k$ per unit variation, **$3.028$ to $3.033$ billionths**. This follows by replacing each column of $D$ once by $u$ times the corresponding write. Earlier coefficients agree between preparations. The [checks](test_area.py) include a planted path-specific change. Reversing the mixer reverses the effect. A distinguishing copy of the intermediate order erases both writes in this contrast.

**A held output needs no visibility or mixer calibration.** Take the first contact plus twenty times the second. The two direct values are $-5/3$ and $-1/9$. Its change at three is zero on either pilot because $u_1+20u_2=0$. This comparison retains a direct signal even as it removes the first return. A change on the second contact alone would survive with gain twenty.

The clock accounts for the entire signed change here. At every later free comparison the change is the same two write increments propagated from the one encounter. The first split was sign independent, and the second changes only the local mean electric write. Free propagation remains linear with either incident pilot. Subtract the independently calibrated reply column from each signed history and the determinant change is zero. The [single-return identity](Area.lean) holds for every finite truncation. This argument presumes no later material interactions.

**What the two directions mean.** The senders are separate, and both settings are distinguishable in the receiving plane. There is no measurement here of two launch angles at one origin or two transverse proper separations on a common screen. If fixed input and output calibrations identified $D$ with a light-ray Jacobi map, its first determinant ratio would be one. If the calibrations can vary, a change in that hypothetical map can be compensated by an inverse change of the output calibration. The contact data alone cannot decide. Neither a proper-volume survey nor a nonzero common lapse shift follows from the resolution area.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.survey.aperture
p=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -W error -m "$m.read" --verify --full
python3 -B -W error -m pytest -q -o consider_namespace_packages=true "$p"
(cd Lean && lake env lean "../$p/Area.lean")
~~~
