# What a delayed charge return tells observers 10 and 13

On the registered Level 1 sphere the **computed amplitude for one full exchange to leave the receiving sector in its radiative vacuum is 0.9811701431**. The squared modulus gives the probability. The [return records](../closed_field_work/readings.json) suffice to reconstruct that amplitude under the displacement and vacuum premises below. They also predict a phase difference of **0.05899564143 rad** in a coherent transfer experiment with the field unread.

## Preparation and evidence

Observer 10 holds the negative lower weak single from the 10–11 birth. Observer 11 keeps the neutral upper single. On matched replicas observers 10 and 13 exchange the lower single with a vacancy and reverse that exchange after $n$ records on 10's continuing comparison clock. Observer 13 compares the same count under c3. The first exchange writes $d=+3$ in thirds at 10 toward 13. The inverse writes $-3$. The reference stocks at 75, 76 and 77, a static field with the specified divergences, a radiative vacuum, booked exchanges, parked spectators and joint mode analyzers are supplied. [Work experiment and controls](../closed_field_work/README.md) · [Registered field step and clock](../../../SPEC.md#electric-seams)

The release is `20261203-electric-seams-v1`, Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Its journal authenticates the birth and contact. The [calorimeter program](../closed_field_work/measure.py) draws from a computed law with seeds 220261210 for the work and count banks and 220261211 for the sine hands. The intervals test what a finite reader could resolve under that sampling model. The delayed banks are held out of the inverse, with their outcomes known at design time. They provide no independent observation of a charged particle.

## From return counts to one crossing

Each mode $j$ has a supplied zero versus one quantum reference. One clock record gives a binary reading with mean $(1+\sin\theta_j)/2$. The field step rotates a coherent displacement $\alpha_j$ to $e^{-i\theta_j}\alpha_j$. The step angle is single valued on the c2 branch. For the area-weighted stiffness $\lambda_j$, $0<\lambda_j\le9$ on the radiative modes and $h=1/3$, so
$$
0<\theta_j=2\arcsin(h\sqrt{\lambda_j}/2)\le\pi/3,
\qquad \Omega_j=\sin\theta_j/h.
$$
The second quantity is the spacing of the conserved quadratic energy. Integer-delay records alone cannot distinguish additions of $2\pi$ to a turn. A continuous interaction between records requires a choice of interpolation.

A forward crossing followed by its inverse leaves displacement $\alpha_j(e^{-in\theta_j}-1)$. The return occupation is Poisson with mean $\mu_{nj}$. Write $q_j=|\alpha_j|^2$. Then
$$
\mu_{nj}=4q_j\sin^2(n\theta_j/2),
\qquad q_j=\frac{\mu_{2j}}{4\sin^2\theta_j},
\qquad F=|\langle0|D(\alpha)|0\rangle|=\exp(-\tfrac12\sum_j q_j).
$$
The first two-record count bank and the clock hands determine the magnitude. The return occupations cannot determine a kick's sign, the relative directions of kicks on other contacts, or the longitudinal phase. A circulating field driver with the charge parked reproduces the return counts. Intermediate charge checks at 13 on separate replicas distinguish that driver from the booked exchange.

**Source audit.** For $M=CA^{-1/2}$ with boundary matrix $C$ and areas $A$, take an orthonormal eigenvector $U_j$ of $M^TM$ at $\lambda_j>0$ and write $u_j=(MU_j)_{10,13}$. In the mode coordinates $E_T=MUQ$, $P=U^TA^{1/2}B$, the step sends $P$ to $P-h\lambda Q$, then adds $hP'$ to $Q$. The conserved form in each mode is $[(P-h\lambda Q/2)^2+\Omega^2 Q^2]/(2\kappa)$ with $\kappa=18$. A sharp electric write shifts $Q_j$ by $d u_j/\lambda_j$ and leaves $P_j$ unchanged. Its quadratic increase from the vacuum divided by $\Omega_j$ gives
$$
q_j=\frac{d^2}{\kappa}\frac{u_j^2}{2\lambda_j\Omega_j}.
$$
Rebuilding the [chart from the journal](../../row_31/loop_phase/loop_phase.py) gives $\sum q_j=0.03801879214$. The count inversion gives $[0.035138,0.041279]$ and $F\in[0.979572,0.982585]$. Neither the chart spectrum nor the local work estimate enters that inverse.

## Held comparisons

The reader uses all 26 mode counts at two records. It predicts each mode mean at four and seven records, then sums the means to predict the three terminal bins of zero, one and at least two quanta. All 52 held mode intervals and six terminal intervals intersect their forecasts. The table shows the vacuum bin. The last column changes the step to $h/2$ with the corresponding c5 vacuum on the same chart, charge and route.

| Records | Count forecast | Held count interval | Computed c4 | Half step |
|---:|---:|---:|---:|---:|
| 4 | 0.87186–0.89006 | 0.87980–0.88251 | 0.881512 | 0.944418 |
| 7 | 0.92455–0.93779 | 0.93040–0.93251 | 0.931458 | 0.893463 |

Reflecting all turns to $\pi-\theta$ preserves each sine hand and every even return. At seven records it misses 24 mode intervals and all three number bins. Modes 10 and 22 in zero-based order stay tied individually at this precision. Treating $h\Omega$ as the turn and refitting each $q$ to the same two-record panel misses nine modes at four and eighteen at seven. Both checks use the complete interval range of the delayed cosine, including its interior extrema.

There are 4,194,304 sine trials per mode and 1,048,576 trials per count bank. With $\epsilon=10^{-5}$, the reader takes two-sided Hoeffding bounds at failure probability $\epsilon$ for each of the 26 binary means, equal-tail Garwood intervals at $\epsilon$ per tail for 78 Poisson means, and Clopper–Pearson intervals at $\epsilon$ per tail for six bin frequencies. The union bound gives simultaneous coverage of at least $1-194\epsilon=99.806\%$ for this fixed set of statistics under the supplied counting model. This covers sampling uncertainty alone.

## A charge reading that cancels a static bias

On fresh replicas let two coherent, equal split pulses offer the alternatives of crossing early or late. A pulse has the form $(I-iS)/\sqrt2$ with $S$ the exchange dressed by the kick and its inverse. Give the late forward amplitude a controllable phase $\chi$ and its inverse the conjugate phase. Observer 13 checks arrival with both complementary outcomes retained. With no intermediate copy of the crossing and a common phase reference fixed at zero delay, the two paths ending at 13 give
$$
 p_{13}(\chi)=\tfrac12[1+\mathrm{Re}(e^{-i\chi} C_n)],\qquad
 C_n=\langle\mathrm{late}|\mathrm{early}\rangle
 =e^{-in\delta}\exp\left[\sum_j q_j (e^{-in\theta_j}-1)\right].
$$
The relative static phase $\delta$ per record includes the longitudinal bias. Two settings, $0$ and $\pi/2$, determine both components of $C_n$. Its modulus is the square root of the return vacuum probability, 0.938888 at four and 0.965121 at seven. A copied path record removes the interference. A constant bias cancels in the phase difference between four records and twice the phase at two records.
$$
\arg\!\left(C_4\overline{C_2}^{\,2}\right)
=\sum_j q_j(2\sin2\theta_j-\sin4\theta_j)
=\sum_j\mu_{2j}\sin2\theta_j \quad(\mathrm{mod}\ 2\pi).
$$
The count range $[0.055043,0.063554]$ radians excludes a wrap. An independent calculation of the phase by the rational seam and face steps on the same chart gives $96150797/1629794925$ radians. The coherent pulses and arrival comparison are a prediction. No such acquisition is in the return banks. A common shift of the energy of the single in both paths cancels, so these data do not determine the rest energy of the electron.

[Decoder](echo.py) · [Results and input digest](echo.json) · [Checks](test_echo.py)

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.echo --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_echo.py
```
