# Two timed probes on the powered faces

**A stock exchange and a closed circulation give the same three-station transmission test.** With the shared face treated as a separate measured input, the end-to-end interval is twice either shorter interval. With the shared face carrying the free signal, a calibrated part takes a shortcut. The distinction is resolvable on 36 waits. A five-setting check separates a changed local coupling from a common stretching of time on the first instrument.

[Replay](read.py) · [Readings](readings.json) · [Time series and perturbations](test_range.py) · [Lean identities](Transfer.lean) · [Pressure comparison](../NOTE.md) · [Supply](../../NOTE.md)

## Two launches and one held reading

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Add 1360240000 to contact names. This is a simulated follow-up. Use the four drives, middle stock placement and [two exterior hands](../../../../../../../../../row_27/catalogue_link/geometry/rates/interval/NOTE.md). Omit the later encounters. After delivery compare a fresh probe against the matched delivered copy without it. Keep every delivery sign and ticket. Subtract means before doing any calculation below. Free propagation is linear, so the same contrasts hold for every ticket and the undriven blank. This instrument is insensitive to a change of stored energy alone.

| Station | Face | Exchange | Sign applied to the reading |
|---|---:|---|---:|
| L | 77348 | 1234 to 1569 | −1 |
| M | 77352 | 1241 to 1243 | +1 |
| R | 77458 | 1573 to 1594 | −1 |

On separate copies substitute a positive stock-restoring turn on the sender's face from the power circuit list. These give different pulse patterns. An exchange moves a colour and can change the stationary gradient. A turn leaves every label in place. Launch before splitting the hands. No later operation occurs until terminal readout. The hands at 1374 and 1312 have the same respective action rates $-1/27,-1/36$ per matched c3 and c6 count on both signals. Their mean gradient contributions cancel. None of the exchanges touches their electrodes.

At wait $n$ take $-3$ times the magnetic reading on each station face, using the coefficient $B$ in $E'=E+CB'/3$. Use separate copies at each stop. Write $Y_n$ for the three-by-three matrix, senders in columns. Measure that same quantity on face **77339** as a row $b_n$. This receiver is shared. The model gives $Y_0=0$. In each launch family independently recover
$$
 Z=9(2Y_1-Y_2)(Y_1-\mathbf1 b_1)^{-1}
 =\begin{pmatrix}6&-1&0\\-1&6&-1\\0&-1&6\end{pmatrix}=H .
$$
No tridiagonal pattern is imposed in the inversion. With $b_1$ omitted it fails. From the first two waits predict
$$
 Y_3=2Y_2-Y_1-Z(Y_2-\mathbf1 b_2)/9 .
$$
For example from L to R the exchange gives $-1780/29241$, the turn $-17108/29241$. The replay checks all 18 predictions. Both matrices change again when the three magnetic gains are virtually set to $15/16$ or $17/16$. Each family recovers $Z=gH$ at gain $g$. These are controls on the detector.

The recovered matrix also predicts the [pressure ticket](../NOTE.md) on separate copies. The signed difference of the end faces is an eigenvector of $Z$ with eigenvalue $6g$. It has zero projection on the shared face. Consequently the ticket starting with zero electric displacement gives $X_2/X_1=2-6g/9$. The replay checks $4/3,11/8,31/24$ respectively at the ordinary, lower and higher gain against the independent electric update. The middle gain has no effect on this ticket. This is a held prediction of a local response. Converting its derivative to pressure still requires a physical strain.

The recurrence follows by eliminating $E$ in the registered update. All neighbours of the three interior faces outside this list are the one measured face. Every face touching it is also known, sufficient for the three waits. The two probe families are physically different preparations but linearly related on this channel. If $J$ has columns $e_i-e_{77339}$ for the station faces $i$, applying $C^\top$ to the signed exchange columns gives $J$, to the turn columns $JH$. Thus the turns predict the exchanges by right multiplication by $H^{-1}$ even in the later free signal.

## Which timing ratio survives?

Weight wait $n$ by $r^n$, $r=e^{-p}$, $p>0$, and let $s=9(r^{-1}-2+r)$. Treat $b$ as a measured input. For $U=\sum r^nY_n/9$ the recurrence gives
$$
 (sI+Z) U=Y_1+Z\mathbf1\sum r^n b_n/9.
$$
Thus $T=(sI+Z)^{-1}$ describes the response with the side drive subtracted. This is a calculated separation. The experiment never clamps the shared face. Normalize the reciprocal transmission by both returns
$$
 \rho_{ij}^2=\frac{T_{ij}T_{ji}}{T_{ii}T_{jj}},\qquad
 \tau_{ij}=-\partial_p \log\rho_{ij}.
$$
The derivative measures a weighted time moment in local counts. Differentiating a sum weights each term by $-n$. The means are signed, so $\tau$ need not be a flight time. For the recovered $Z=gH$,
$$
 \rho_{LM}^2=\rho_{MR}^2=((6+s/g)^2-1)^{-1},\qquad
 \rho_{LR}=\rho_{LM}\rho_{MR}.
$$
Consequently the logarithmic attenuations and their time moments have ratio **1 to 1 to 2** at every setting. At $r=2/3$ and ordinary gain, the short interval is $225/221$ counts. At $r=4/9$ it is $637/477$. The timing standard is dispersive.

Now let the shared face carry its part. At the three sending contacts read signed electric increments from each probe minus blank. Negate their weighted sum, restoring the receiver orientation used to normalize the exchange. At ordinary gain this gives
$$
 R=J^\top (sA+C^\top C)^{-1}J=T+\beta v v^\top,\qquad v=sT\mathbf1 .
$$
Indeed the magnetic impulse starts at $-A^{-1}J/3$. The weighted magnetic sum is $-3(sA+C^\top C)^{-1}J$. Each increment is $CB_n/3$. To get the last form eliminate the interior block $sI+H$. Its outside coupling is $-H\mathbf1$ on the shared column only. Here $\beta$ is the shared diagonal entry of the full inverse. Schur complementation and $C^\top C\ge0$ give $1/[19(s+6)]\le\beta\le1/(19s)$ on every completion.

Write $a=6+s$. Since $T_{LM}/T_{MM}=1/a$ and $v_L-v_M/a=s/a$, the [minor identity](Transfer.lean) gives
$$
 R_{LR}-R_{LM}R_{MR}/R_{MM}
 =\frac{\beta(s/a)^2}{1+\beta v_M^2/T_{MM}}>0 .
$$
At $r=2/3$ this lies between $217/775770$ and $217/157320$. Hence the **free** normalized end signal exceeds the product of the two shorter transmissions. The same 1 to 1 to 2 interpretation of attenuation fails.

For a finite check retain 36 waits. For a unit exchange the conserved quadratic after completing the square bounds $\|E_n\|^2\le3/2$ since $CA^{-1}C^\top\le12I$. Each increment is below $5/2$ in magnitude. With absolute error $1/50000$ per subtracted mean increment, the total entry error is below $2/50000+(15/2)(2/3)^{37}$. The residual costs at most four times this error. Indeed along that error interval the middle diagonal exceeds $0.13$ and each mixed entry is below $0.054$ in magnitude by the displayed bounds, so all four partial derivatives have magnitude at most one. The result still separates the shortcut from zero. This is an accuracy requirement. No shot precision is assumed for the archive.

## Recover the separated ratio from free electric signals

The interior magnetic receivers can be left out altogether. Keep just the electrical increments and the shared magnetic face. For exchanges write $w=\sum r^n b_n/9$. For turns first multiply both free arrays on the right by $H^{-1}$ using the calibrated first magnetic response on separate trials. Block elimination as above gives $w=-\beta v^\top$. Since $v=sT\mathbf1$,
$$
 v=\frac{sR\mathbf1}{1-sw\mathbf1},\qquad
 T=R+v w .
$$
The denominator is at least one. The recovery uses no fitted path length, value of $\beta$ or exterior rates. It requires one shared side channel and matching calibrated units. The [independent test](test_range.py) compares these two recoveries with the matrix from the short magnetic experiment on two artificial extensions, summing 36 free waits at $r=2/3$.

On the exchange copies, take the same per-increment precision for $b_n/9$ as above. Completing the other square gives $B_n^\top A B_n\le3/2$ and hence $|b_n/9|<1/10$. The same entry error bound $\epsilon<0.000043$ works for both arrays. At $s=3/2$ each $v_i$ is between zero and one and $|w_i|<0.036$. The error in each $v_i$ is at most $6s\epsilon/(1-3s\epsilon)<10\epsilon$. Each entry of the recovered $T$ is then within $2.4\epsilon$ of its exact value. This provides a second, finite electrical check on the predicted attenuation at one setting. The time derivative uses the calibrated recurrence.

## Does the separated signal exhibit a scale change?

Test the explicit hypothesis that all times of the normalized response stretch by the same factor at fixed hand calibration. Then $\rho(p)$ changes to $\rho(\lambda p)$. This is stronger than stretching one selected moment. Consider **any** differentiable change of the nine entries of $Z$ through $H$, even without symmetry, preserving the three-face recurrence and the side subtraction. Set $P=1/\rho_{LM}^2$. At the reference $P=a^2-1$. For any such change $a\,\delta P$ is a polynomial of degree at most three in $s$.

To see this, use the adjugate of $sI+Z$ in the normalized ratio. At $H$ its LL, MM, LM and ML entries are $a^2-1,a^2,a,a$. Each variation is affine in $a$, and the MM variation is divisible by $a$ because both LR entries vanish. Differentiating the ratio and multiplying by $a$ proves the claim. The tests check all nine variations.

In contrast a uniform stretch at $p_i=i\log(3/2)$ would give
$$
 a_i\,\delta P_i=2i a_i^2\,9(r_i^{-1}-r_i)\log(3/2)\,\delta\lambda.
$$
The fourth divided difference on $i=1,\ldots,5$, in the variable $s_i$, is between 0.038 and 0.039 times $\log(3/2)\,\delta\lambda$. [Lean](Transfer.lean) checks that agreement with a cubic at these five settings forces zero stretch.

This excludes pure time stretching of the separated transmission by these local coefficient changes. It leaves open a changed clock, a change of propagation speed or dispersion, added channels, or a different relation between spatial lengths and response. Converting the measured intervals into proper lengths still needs an independent speed and spatial attachment. Neither the free nor the separated instrument supplies a nonzero proper dilation for the pressure measurement.

Run from RER with the adjacent Collider and mounted archive.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.strain.range
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Transfer.lean")
~~~
