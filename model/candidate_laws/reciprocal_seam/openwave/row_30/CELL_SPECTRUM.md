# Free dispersion with all twelve ports open

The source is one electrically neutral, load-one weak upper on a vacant screen. Keep all twelve ports of each echosahedral cell, open every internal bond and connect three distinct external mouths. The resulting static material Hamiltonian has **seven pairs of bands with conical crossings and ten flat bands**, counting multiplicities. Near the lowest crossing, a family selected by a transverse phase has a massive longitudinal Klein–Gordon limit. Detectors on the physical ports can test this prediction without routing the stock between mouths during flight. [Exact spectrum and refinement](cell-spectrum.json) · [Physical-port measurements](CELL_READINGS.md)

The motif uses source owner 1431127786 in the Level 202 radius-7,904 release. Its three enrolled mouths are 0, 2 and 8. Repeat the measured internal graph and this triple on the regular two-owner tangent. An A cell at $(m,n)$ connects through mouths 0, 2 and 8 to the corresponding mouths on B at $(m,n),(m-1,n),(m,n-1)$. The repeated topology and the common time-independent exposure are apparatus settings. The actual sphere has its own mouth assignments and enrollment. Ordinary primary services alone are quiet on this stock. [Archive, passive-cell test and source manifest](PORT_TRANSFER.md) · [Actual sphere comparison](PORT_GRAPH.md) · [Screen geometry](../row_29/wave_clock.py)

## What survives the internal port dynamics?

Use twice the energy $x=2E$ and set $y=x-85$. For one neutral, each incident bond adds 17 to the diagonal of $2H$ and −1 for the hop. The 30 internal bonds and three external mouths fix the single-cell matrix. In $2H-xI$ eliminate the nine internal coordinates outside the mouths. The exact resulting three-mouth matrix is $aI+bJ$, where $J$ is the all-ones matrix. The program checks this equality on all nine response entries. For phases $u,v$ let $U=\operatorname{diag}(1,e^{-iu},e^{-iv})$. The opposite cell has the same local response, and the two off-diagonal blocks are $-U$ and $-U^\dagger$.

Removing the two rank-one parts $bJ$ leaves three gateway pairs. Each pair has determinant $d=a^2-1$. Putting both rank-one parts back by the determinant lemma gives the six-mouth determinant

$$d\left[(d+3ab)^2-b^2\rho^2\right],\qquad \rho=|1+e^{-iu}+e^{-iv}|.$$

Restoring both nine-port interior determinants cancels the denominators. With $F=(d+3ab)/b=P/Q$ in reduced form, the **full 24-port** characteristic polynomial is $L(y)[P(y)^2-\rho^2Q(y)^2]$. Polynomial identity extends this result across the energies at which the elimination was singular. In the shifted energy variable the factors are

$$
\begin{aligned}
P(y)&=y^7-31y^6+167y^5+1281y^4-1187y^3-6571y^2+2211y+7585,\\
Q(y)&=2y^4-2y^3-10y^2+10y,\\
L(y)&=(y-1)^4(y^3-19y^2+13y+41)(y^3-17y^2+11y+37).
\end{aligned}
$$

The Bloch symbol has two valleys at $(u,v)=\pm(4\pi/3,2\pi/3)$ modulo full turns. An untwisted $N$-period array contains both exactly when $3$ divides $N$. At either valley, $\rho=0$. All seven roots of $P$ are real and simple, and none coincides with a root of $Q$ or $L$. As a result each pair has nonzero first-order splitting in every direction away from the valley. The ten eigenvalues of $L$, including four at $E=43$, stay fixed throughout the zone. On the lowest pair the valley energy lies in $[40.6046176983,40.6046176984]$. Each of its two slopes has magnitude $s=1/(2|F'(y_*)|)\simeq0.0028113373$ per unit of $\rho$. Other pairs have different slopes, reaching about 0.023811 at the sixth valley line. The proof predicts all seven crossings. The physical receiver experiment addresses the lowest one. [Exact derivation](cell_spectrum.py) · [Independent full matrices](test_cell_spectrum.py)

## A bound for the massive longitudinal reading

On $81.19\le x\le81.23$, exact rational root counts give $176<F'<180$ and $|F''|<51$, with derivatives in $y=x-85$. The endpoint values bracket $[-3,3]$. Thus the lowest two branches are the unique inverse images $F(y)=\pm\rho$ on that interval throughout the zone. Relative to the valley reference, the departure of either signed energy from $\pm s\rho$ is at most $C\rho^2$, with $C=51/(4\cdot176^3)$. This is Taylor's bound for the inverse function, including the factor of two from $x=2E$.

Choose $v=2\pi/3+a\eta$, $u=\pi+v/2+ak$, and the clock $\tau=at$ for a refinement with $a=2\pi/N$. The two primitive translations determine $u,v$. On the untwisted refinement with $3\mid N$, the two winding indices are $N/3+\eta$ and $2N/3+k+\eta/2$. Thus $\eta$ and $k+\eta/2$ must be integers. Define $r=\sqrt{k^2+3\eta^2/4}$ and $B=k^2/2+\eta^2/4$. The identity $\rho=|2\cos(v/2)-e^{-iak}|$ and Taylor remainders for the two terms give $|\rho-ar|\le a^2 B$. Hence on the declared mode family

$$
\left|\frac{|E_\pm-E_*|}{a}-s r\right|
\le a\left(\frac{B}{352}+C(r+aB)^2\right).
$$

The limiting signed frequencies obey $\omega^2=s^2 k^2+3s^2\eta^2/4$. The speed is common across the transverse sectors of this doublet. The mass-frequency term arises from the independently selected transverse mode. The full two-dimensional cone has zero gap. For $k=3,\eta=2$, the two positive magnitudes at periods 48 and 384 are respectively $(0.0088932,0.0088990)$ and $(0.0096446,0.0096455)$, against the limiting 0.0097388. The frequencies and scaling refer to the material clock and translations of the repeated screen. Assigning the gap to a physical particle in three spatial dimensions would require a separately identified source and ruler.
