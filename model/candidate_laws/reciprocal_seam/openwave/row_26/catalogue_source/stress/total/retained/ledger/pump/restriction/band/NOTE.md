# Does keeping the next flux reading supply the missing entropy?

**The regional response more than doubles. Its growth still disagrees with the geometric kernel for these clocks.** The observers use only the flux of face 77348, with two, three or four consecutive appointments. In this order the responses per unit excess occupation lie in **2.709–2.719, 4.284–4.351 and 5.939–6.293 nats**. The last exceeds twice the first on every permitted exterior completion. No common change in the clock zero or fixed end delay brings all three within 0.01 of the proposed bulk law. Even a signed spatial second moment cannot cure the discrepancy.

[Calculation](read.py) · [Bounds](readings.json) · [Independent checks](test_band.py) · [Finite identities](Band.lean) · [Local contacts](contacts.json) · [Reconstruction](chart.py) · [Small source](../weak/NOTE.md) · [One rim](../NOTE.md)

## Which observers, measurements and controls?

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are calculated follow-ups on the archive. The acquisition reads 861 owners' local keys, neighbours, reverse ports, guards and offers, verifying their core and certification flags. Starting at 1360241572 on the known home component, follow native successors, merge rejected seams, check reciprocity and verify that every visited owner is reached along accepted links. All 166 registered contacts agree with the [earlier chart](../../read.py). Four adjacency rings around 77348 give 108 faces. The fourth-ring bound leaves overlap in the clock test. The fifth brings the check to 163 faces with 184 outward contacts. The extra records certify the **blank calibration**. They do not enter the source detector.

Use the [signed eight-wait preparation](../weak/NOTE.md), paid by the inner controllers, with field work $W=1/19683$ and $K=W/\sqrt5$. Keep the sign and the private delay hidden. The observers on face 77348 count paired free advances on their continuing local records. Wait until all intended measurements are after delivery. Label the appointments on fresh copies as $(0,1)$, $(-1,0,1)$ and $(-1,0,1,2)$. Their lengths are one, two and three gaps. Late free waiting preserves the second moments. This experiment enlarges access in time. It does not assume access to the outside voltage of the earlier regression.

The readings in a window generate a measurement algebra. Adjacent sharp fluxes do not commute. Estimate symmetrized correlations on separately prepared copies with the [calibrated two-time probe](../../modular/history/NOTE.md). The meter's first imprecision has zero cross correlation with the disturbance of the later reading in the symmetrized product. A sharp four-value log on one copy is unavailable. The numbers are predictions at exact calibration, with no shot precision claimed.

## From one contact to a regional modular cost

Use the normalized incidence $D=C A^{-1/2}$, $L=D^TD$, and face variables $b=A^{1/2}B$, $p=D^TE$, $q=b-p/6$. The free rule gives
$$
 b_{j+1}=b_j-p_j/3,\qquad b_{j-1}+b_{j+1}=(2-L/9)b_j.
$$
Let $v$ select face 77348 and $V=(v,(L-6)v)$. The first two fluxes recover the pair $v^Tp,v^Tq$. Adding the earlier stamp gives the second component of $V^Tb$, since $(L-6)b_0=12b_0-9(b_{-1}+b_1)$. Adding the last stamp gives both components of $V^Tp,V^Tq$. [Lean](Band.lean) checks the scalar identities. In this order the blank covariances divided by nine and the bracket divided by $18i$ are
$$
 H=V^TLf(L)V,\quad J=V^T(1-L/36)f(L)V,\quad
 F=V^TLV=\begin{pmatrix}6&44/19\\44/19&2956/361\end{pmatrix},\quad
 f(s)=\sqrt{s/(1-s/36)}.
$$
The symmetrized $p,q$ cross covariance vanishes by the [c5 calibration](../NOTE.md). The local blank lag products divided by nine are the integrals of $f(s)T_j(1-s/18)$ against the spectral weights of $v$, by the free recurrence and stationarity. The four Chebyshev polynomials $T_0,\dots,T_3$ span all needed cubics. The [tests](test_band.py) reconstruct the matrices from the lags alone.

The confined displacement has eigenvalue six. Its added covariance divided by $9K$ is $P=\mathrm{diag}(36/\sqrt5,0,\sqrt5,0)$ from the ticket averages. For a window with projection matrix $R$ on $(V^Tp,V^Tq)$ write
$$
 M(u)=\begin{pmatrix} H & i u F\\ -i u F & J\end{pmatrix},
 \qquad S/K=\frac14\int_{-1}^1
 \mathrm{tr}\bigl[(R M(u) R^T)^{-1} R P R^T\bigr]\,du .
$$
Here $S$ is the delivery-fraction derivative at zero. To see this, transform the Gaussian blank to independent canonical thermal pairs. For a pair with normalized variance $\nu$, the diagonal integral is $\log((\nu+1)/(\nu-1))$, exactly the number price in the single-rim calculation. For a commuting Gaussian variable the integral gives twice the inverse variance. Congruence leaves the trace unchanged. The same first variation holds for entropy on this algebra. The mixtures are finite displacements with common covariance. In independent thermal coordinates each has finite weighted square by the [Gaussian kernel bound](../weak/NOTE.md), and each commuting translation gives a finite Gaussian likelihood second moment. Their products give a finite bound for the mixture, so the entropy remainder is quadratic near zero by the same resolvent estimate. This does not assert a finite-fraction error of 0.51% for the larger detector.

For the middle window the additional variable can be taken as $Z=b_1^V-(F_{01}/6)b_0^V$ where the subscripts here denote the two columns of $V$. This combination commutes with the initial pair. Regress the pair on $Z$ under the blank and add the central Gaussian entropy derivative at fixed resolution in the fine-bin limit. Its contribution is 0.0498–0.0503 per $K$. Removing it only strengthens the exclusion below. A different boundary weight requires its own comparison. For the full window Schur inversion gives two poles at the eigenvalues of $F^{-1}JF^{-1}H$. Both exceed one even at the lower matrix bound. The [partial fractions](Band.lean) reduce the integral to two logarithms. The [control](test_band.py) instead integrates directly in the timestamp basis on three auxiliary completions.

## Certifying all exterior completions

Cut the outgoing contacts. For the lower operator $L_-$ delete their difference energies. For $L_+$ replace each difference square by twice the sum of the two squares. These bounds separate inside from outside and keep the spectrum in $[0,12]$. The map $f(L)$ preserves order since $f(L)^2=36(36(36-L)^{-1}-1)$ and the positive square root preserves order by its resolvent integral. Only its compression to the three known columns $(V,L(L-6)v)$ is needed.

For reproducibility an eigensolver only proposes a Gram factor. The [checker](read.py) squares the proposed positive matrix $Y$ and bounds the Frobenius norm of $(Y^2-f(L_\pm)^2)(1-L_\pm/36)$ by $10^{-9}/90$. It clears the face masses and denominators with integer arithmetic. The unnormalized residual with the square root of the mass on each side bounds the normalized one because all masses here are at least one. The lower proposal kills the known constant mode exactly. To bound the remaining gap, join any two vertices by a path of at most eight edges. For the lower operator choose a vertex of opposite sign to the largest magnitude, using weighted mean zero. For the upper operator use a vertex with an outgoing contact and one further step to ground. Cauchy–Schwarz gives a spectral gap at least $1/(9\cdot300)$ since the sum of masses is below 300. Thus $f$ on this subspace has minimum greater than $1/60$. Inverting the Sylvester map $Z\mapsto YZ+Z f$ by integrating $e^{-tY}(\cdot)e^{-tf}$ costs at most 60. Together with $\|(1-L_\pm/36)^{-1}\|\le3/2$ this gives error below $10^{-9}$ in each proposed root.

Let $U\pm G$ enclose the compression of $f$, with the root errors included. For a test vector $x$ in $V$ and $y=Lx$ or $(1-L/36)x$, the error in $x^TUy$ is at most $(r x^TGx+y^TGy/r)/2$ by polarization. Take $r=1/4$ or $1$, respectively. This gives lower and upper matrix bounds on $H,J$. A larger positive covariance decreases the inverse in the integral. The resulting outward intervals include every allowed completion, without treating either artificial cut as the actual outside. The operator argument is analytic. [Lean](Band.lean) verifies the scalar reconstruction and clock implication.

## Hold out the third duration

Test the compact stationary [ball kernel](../../modular/history/NOTE.md), using the same additive energy $\theta K$ per measured wait, $\cos\theta=2/3$. For equal increments of proper duration, a common conversion to seconds cancels against the clock energy. Allow *any* fixed end correction. In units of $K$ the three required bulk scores must be
$$
 x=a t+b/t,\quad y=a(t+1)+b/(t+1),\quad z=a(t+2)+b/(t+2),
 \qquad a=\pi\theta/2,\quad t>0 .
$$
The same signed second moment $b$ is allowed throughout. This requires a common compact source fully enclosed in all three regions. The second and third windows need not have the same midpoint in time since the price here depends only on stationary moments.

Even with error 0.01 per score the data give $x\ge2.69$, $y\le4.37$, $z\ge5.92$. The first two require $t(x-y+2a)=y-a$ and hence $t<3.2$. The three together require $t(x-2y+z)=2a-2(z-y)$. The left side is greater than $-0.416$ and the right side is at most $-0.456$. [Lean](Band.lean) checks the contradiction with $1.32\le a\le1.322$. The same calculation recovers the correct duration on synthetic diamonds with either sign of the spatial moment.

Thus this detector supplies additional modular charge but fails the bulk calibration with a fixed endpoint correction. This does not exclude a spatially enlarged algebra, measured collar or support contributions, or another proper clock correspondence. The calibrated three-window response gives a target for such a comparison. The independent [three-face contrast](../../../../../../../transfer/NOTE.md) tests different records and cannot donate its boundary variation to this source.

Run from RER with My Passport mounted for the full check.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.restriction.band
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Band.lean")
~~~
