# A change in noise survives subtracting the mean

**Two slots at one station suffice to distinguish the two places.** At the first changed arrival, the middle slot misses the last exchange completely. Yet its covariance with the first slot carries a signed response. At 1374 the response is exactly **3/2** of the one at 1312. The same experiment recovers two earlier propagation coefficients without knowing the fluctuations of the incoming field.

There is a stronger correction. Read the **final order bit on each copy** and add its predicted contribution back to that copy's field reading. For the three encounters this removes the last exchange from the entire corrected distribution. After centering on the direct pilot, even ordered products of future phase readings give no residual dependence on the pilot sign. The covariance supplies a test of the local mechanism. It gives no independent change of light propagation.

[Plan](DESIGN.md) · [Prediction](read.py) · [Transfers and bounds](readings.json) · [Independent packet calculation](test_residual.py) · [Finite identities](Correct.lean)

## How far the single-face result extends

Use the [same 15-owner enclosure](../contact/port/NOTE.md) and [powered three encounters](../contact/NOTE.md), release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Add 1360240000 to short names. The predictions concern commissioned experiments on these contacts.

Keep the exterior linear and free. On any finite horizon write an exterior electric history as $Y_i=W_i+H_i*U$. Here $W_i$ propagates the initial exterior data, including the shared face flux, $H_i$ is the response of that slot to a unit drive through the one shared face, and $U$ denotes the internal drive. The [finite factorization](../contact/port/Port.lean) applies after subtracting $W$. It uses linearity in the drive, without any requirement that the drive depend linearly on its own inputs.

This calculation also holds for **operator histories**. The scalar delay coefficients commute with every reading. Therefore
$$
 H_j*Y_i-H_i*Y_j=H_j*W_i-H_i*W_j .
$$
An ordered product made entirely of these combinations is independent of the internal drive, given the same initial exterior statistics for that product. This does not constrain every covariance. If one factor retains a driven term, its correlation with the other factor can change. A convolution of ordinary means uses independent copies and cannot test that correlation.

## An exact correction on the original three encounters

On fresh copies take the original three $\pi/6$ exposures at 1573 toward 1594. Mark the exterior with either sign of the 77347 circulation at zero. Use c3 correspondence and continuing c6 records. Take **no intermediate order record**. After the third exposure at count two park all stock orders for the free-flight comparison. Obtain the terminal bit $Q$, one for the exchanged order, zero otherwise. For an exterior slot read at count $2+n$, let $R$ be the signed free response there to a **positive** unit write on contact 7 after $n$ advances. Write $F$ for the reading.

* The transported reader $F$ pulled back to just after the last exchange is linear in the electric and magnetic readings. Entering the exchanged order writes **minus** one, changing this reader by $-R$. The reverse changes it by $+R$. Therefore $F+RQ$ commutes with the dressed swap, and with its partial exposure and any order phase. One may omit the last operation when predicting this corrected reading. In the omitted experiment use the bit of the remaining order.
* The pilot is a pure exterior translation with zero initial component on contact 7. It commutes with the first exposure. The second exposure, pulled back one free step, has only the additional electric phase on that same tap, so it too commutes with the initial translation. Thus in the omitted experiment the only remaining change to $F+RQ$ is the freely propagated mark.
* If $D$ denotes that direct response for a positive mark, **$F+RQ-\epsilon D$ has the same law for both signs $\epsilon$**, on each otherwise matched preparation. The result compares signs within each arm. Storage can still change sign-independent noise.

The terminal bit commutes with the field readout and can be shared after the fact. This argument uses no distribution for the initial fluctuations. For each chosen future slot and time, the corresponding corrected phase operator commutes through the last gate. Hence any fixed ordered product of such phase operators has the same cancellation, even when the factors do not commute with one another. The ordering matters. Incompatible readings cannot be treated as simultaneous samples. Directly testing phase at several times needs a matching coherent instrument. The claim excludes postselection on $Q$, arbitrary later drives, and earlier pilot interactions with a nonzero order phase. In particular copying an earlier order changes the experiment.

## Detecting the residual in two simultaneous exterior slots

Use the same powered source at age zero. On calibration copies change **only** the first exposure to either parking ($a=0$) or full exchange ($a=1$). Keep the other two exposures. Just before the third apply a calibrated phase $e^{i\theta}$ on the exchanged order, using $\theta=0,\pi/2,\pi,3\pi/2$ on separate copies. No path is read. At count three each station measures first and middle electric slots $F,Y$ together. These equal-count readings commute. Keep both pilot signs and every terminal outcome.

For any statistic $f$ write $[f]=(f_0-i f_1-f_2+i f_3)/4$, its positive phase harmonic in that setting order. In each bank define
$$
 B_a=[\langle Q\rangle],\quad L_a=[\langle QY\rangle],\quad
 \mu_a=\langle Y\rangle,\quad C_a=L_a-\mu_a B_a .
$$
The middle slot has $R=0$ and the first has $R=1/171$. The correction above removes all dependence on $\theta$ from $Y$ and $F+Q/171$, including their products. Thus the **exterior-only** harmonics are
$$
 [\langle F\rangle]=-B_a/171,\quad [\langle FY\rangle]=-L_a/171,
 \qquad [\operatorname{Cov}(F,Y)]=-C_a/171 .
$$
An order measurement is an independent check. Subtracting a fixed mean write in each phase bank cannot change the covariance.

### Why the unknown input drops out

Let $T_n$ be the middle-slot response to a unit contact write after $n$ advances. Put $\alpha=T_2-T_3$, $\beta=T_1-T_2=-T_2$. In the [free frame](../contact/NOTE.md) write $D_j=e^{iX_j}$ for the phase from interval $j$ in the exchanged order. Conjugating the final free middle reading $Y_0^{\rm free}$ by $D_0$ adds $\alpha$, and by $D_1$ adds $\beta$. Indeed occupation of one interval writes minus one at its beginning and plus one at its end. The replay checks the same differences by evolving the c4 bracket. Also $D_0^\dagger D_1D_0=e^{i\lambda}D_1$ with $\lambda=10/4617$.

Write $c=\cos(\pi/12)$, $s=\sin(\pi/12)$. The two alternatives ending exchanged have coefficients $(isc,isc)$ after parking or $(-s^2,c^2)$ after full exchange, apart from a common phase. The second alternative carries $e^{i\theta}D_1$. Both act on the earlier $D_0^a$. Thus with $k=-e^{i\lambda}$,
$$
 B_1=k B_0,\qquad L_1=k(L_0+\alpha B_0),\qquad
 \mu_1-\mu_0=\alpha+(c^2-s^2)\beta .
$$
The last identity uses the second-order occupations $s^2,c^2$ on the two preparations. It follows that
$$
 C_1-k C_0=\tfrac{\sqrt3}{2}T_2 B_1,\qquad
 L_1/B_1-L_0/B_0=T_2-T_3 .
$$
The first equality needs no division. To use the second, require both phase harmonics to be resolved. With resolved harmonics, the measured ratio of the first-slot harmonics gives $k$. The two equations then recover $T_2,T_3$ entirely from the exterior measurements. No Gaussian hypothesis enters this inversion.

### Size on the powered comparison

For the number below take half the difference under pilot reversal, then subtract the matching blank. Use the c5 preparation and source tickets from the original contact experiment. In that notation the resulting magnitude of $B_1$ is $(1-F_{01})V_{01}|\sin(2/4617)|/16$, between $5.769$ and $5.778$ times $10^{-6}$.

| Station | $T_2$ | $T_3$ | Magnitude of the exterior covariance combination after both differences |
|---|---:|---:|---:|
| 1374 | 1/2052 | 3979/2105352 | $1.424$ to $1.427$ times $10^{-11}$ |
| 1312 | 1/3078 | 83/77976 | $9.49$ to $9.51$ times $10^{-12}$ |

The ratio of the two complex signals is exactly $3/2$. At fixed sign before subtracting the blank the magnitudes exceed $1.21\times10^{-7}$ and $8.07\times10^{-8}$. For fixed exact $k$, an absolute error below $2\times10^{-12}$ per covariance harmonic on each sign, arm and first setting suffices to separate both final signals from zero. Estimating $k$ adds its error times the magnitude of the corresponding first-setting contrast. These are precision targets. No trial bank of this accuracy is claimed.

### Can both receiver clocks run during this reading?

Yes, with the [two clock cuts](../interval/NOTE.md) and their extra neutralized charges. Split the seven clock contacts just after the last encounter at two. Use the copies designated for electric readings and never select a clock order. At three the unread clock orders add an independent random translation of the paired slots. For each clock tap $i$ let $(f_i,y_i)$ be the single-write response. The added covariance is $\sum_i f_i y_i/4$. It is **509/24624** at 1374 and **−1/1368** at 1312. These offsets dwarf the sought effect but are identical on all four phase settings, so their harmonics vanish. The replay also enumerates all 128 clock orders. A phase-dependent clock booking or conditioning on a parity outcome would require a new test. Separate copies are still needed for clock parity.

The independent tests propagate all coherent packets on two finite continuations. They recover both coefficients even on an asymmetric mixture, erase the harmonics by copying the intermediate order, and distinguish opposite orders of two phase readers at counts three and four. Each fixed order passes the corrected test. Omitting or reversing the correction fails. [Lean](Correct.lean) checks the operator cancellations and the scalar covariance implication. The numerical continuations are controls. Only the measured local transfer domain and the stated free-step hypotheses enter the forecasts.

Run from RER with the adjacent Collider. Omit the full switch for saved inputs.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.residual
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -W error -m "$m.read" --verify --full
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Correct.lean")
~~~
