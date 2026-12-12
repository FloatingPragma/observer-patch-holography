# Can another site recover the injected charge?

On the 16-site arm at unit gain, **the coherent return score is at least 0.41672 at site 1 and at most 0.03428 at site 16, at every delay**. This compares the same added negative charge against the same stationary reference. A separate impulse requires less work with the extra charge in the arm. These results exclude treating the addition as a freely translated copy on an unchanged medium with a positive additive kinetic response. They leave open other readers and the electron mass.

[Calculation and integer checks](charge_travel.py) · [Independent dense and transport tests](test_charge_travel.py) · [Stationary thresholds](MEDIUM.md)

## Two observers compare a return

Use the [terminal apparatus](terminals.py) on **20261203-electric-seams-v1**, Level 4, seed 2026120113. The Level 4 manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [registered source](MEDIUM_SOURCE.md) is the double at 10 and vacancy at 11. Keep the lower at 10, of probability $1/2$ over both collars, and use the terminal loader. Supply the selected branches, extra stocks, coherent controls, the simultaneous release and two independently prepared replicas. The journal identifies the birth and contacts. All the following scores are calculated.

Observer 10 is site 1. The last site is 1083, 1079 or 1227 on the 8-, 12- or 16-site arm. Observer 11 is the donor. Use the stationary neutral word superposition $g$ of setting 10 in the terminal notation, with the donor occupied and collector empty. A negative addition transfers the donor lower to an available arm site and keeps the collector empty. The resulting 00 sector has stationary lowest mode $h$.

Let $X_j$ interchange the donor and site $j$. Follow the path from the donor to $j$ and reverse all but the last exchange. This restores every intermediate label, writing three positive thirds along the path when the target is vacant. Use the phase-matched full-swap controls with field and material dwell suspended during the pulses. As on the [tree](MEDIUM.md#one-arm-with-two-suppliers), the labels determine the entire field. Define
$$
A_j=P_{00} X_j,\quad p_j=\|A_jg\|^2,\quad
u_j=A_jg/\sqrt{p_j},\qquad Z_j=|\langle h,u_j\rangle|^2.
$$
The herald checks the donor, with no intermediate label measurement. Each $Z_j$ is a separate trial's line fraction. The $u_j$ overlap and these fractions need not sum to one.

1. Launch $u_1$. Count $n$ records on 10's continuing comparison clock with the usual neutral calibration $\tau=n/3$. All internal exchanges remain active. Keep both terminals closed during the dwell.
2. On separate trials undo $X_j$ at the near or far end. Score zero unless the donor and collector have returned to setting 10. On success compare with an independent neutral $g$ by a controlled exchange of the **two entire replicas**, including the electric readings. Record $+1$ for the symmetric outcome and $-1$ for the antisymmetric outcome. This is the two-copy overlap test. Measuring individual material labels beforehand would erase coherence.
3. Average over launches that passed the initial herald, including all subsequent zeros and minus outcomes. Keep initial failures in the preparation yield. With $U$ the 00 dwell, the resulting mean is
$$
R_j=|\langle g,X_j^\dagger Uu_1\rangle|^2
=p_j|\langle u_j,Uu_1\rangle|^2 .
$$
A direct two-copy comparison of $u_j$ with independently filtered $h$ similarly reads $Z_j$. No preparation phase relative to a different total load is required.

## Why waiting longer cannot reverse the two scores

Split each $u_j$ along $h$ and its orthogonal complement. Unitary evolution preserves both subspaces. Put $a=Z_1>1/2$ and $b=Z_m<a$. The reverse triangle inequality on the first return and Cauchy–Schwarz on the second give
$$
R_1\ge p_1(2a-1)^2,\qquad
R_m\le p_m\big(\sqrt{ab}+\sqrt{(1-a)(1-b)}\big)^2.
$$
The upper bound increases as $a$ decreases towards $b$ or $b$ increases towards $a$. The calculation uses those adverse endpoints. An initial overlap between launch and receiver can give nonzero response even at zero delay. This score measures recovery of a specified coherent excitation. It cannot exclude charge motion detected by other instruments.

| Sites | Gain | $Z_1$ | $Z_m$ | Local lower bound | Far upper bound | Change in impulse coefficient |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 0.924929 | 0.019325 | 0.41792 | 0.06913 | −0.399626 |
| 12 | 1 | 0.924029 | 0.001432 | 0.41673 | 0.04089 | −0.406750 |
| 16 | 1 | 0.924031 | 0.000105 | 0.41672 | 0.03428 | −0.405473 |
| 8 | 1/2 | 0.951029 | 0.003524 | 0.49307 | 0.03063 | −0.225524 |
| 12 | 1/2 | 0.950526 | 0.000088 | 0.49276 | 0.02109 | −0.223297 |
| 16 | 1/2 | 0.950555 | 0.000002 | 0.49277 | 0.01970 | −0.223589 |

The two fractions and final column are rounded within $10^{-6}$. The return bounds round outwards. For one chosen delay per panel, 32,768 independent heralds per end would put all twelve sample means within $\sqrt{2\log(2400)/32768}<0.022$ of their expectations with at least 99% probability. A reproducible reversal outside the stated allowances would contradict the forecast.

**Simulated readout.** Release for 54 records on eight sites at unit gain. The [pilot](charge_travel.py) computes $r$, the probability of donor return, and samples the minus, failure and plus bins with probabilities $((r-R_j)/2,1-r,(r+R_j)/2)$ using seed 1083. The near counts are 7570, 443, 24755 and the far counts 10022, 12608, 10138. They give 0.52444 and 0.00354 against forecasts 0.52168 and 0.00741. Turning off electric energy gives simulated means 0.30823 and 0.23267 against 0.30868 and 0.23116. In particular the far control exceeds the all-delay bound for the electric release. These samples test the ideal reader with computed probabilities.

## What changes under a phase impulse?

On fresh copies of $g$ and $h$ apply the same phase $e^{ikX}$ with $X=\sum_j j n_j$, where $n_j$ indicates a lower. The field and every diagonal term commute with $X$. Since the two ground vectors are real, the work above each initial line and the signed current immediately after the pulse are
$$
W(k)=D(1-\cos k),\qquad
\langle i[H,X]\rangle_k=D\sin k,\qquad
D=\sum_j D_j,\quad D_j=\tfrac J2\langle S_j\mathbf1_{n_j\ne n_{j+1}}\rangle.
$$
Each unlike exchange changes $X$ by one in magnitude. A phase step of $\pi$ across just one bond changes its mean exchange work by $2D_j$. Measure this by comparing odd-exchange frequencies before and after the step and multiplying their difference by $J$.

The table reports $D(h)-D(g)$. At 16 sites and unit gain the first bond contributes $-0.34849$ and the third contributes $+0.02506$. The response depends on which sites the pulse addresses. The sign of the sum rules out an independent positive additive response to this same impulse. The phase pulse acts on every lower, and $X$ counts seats. A physical ruler, conserved momentum and common mass shell are absent. A negative difference of two positive work readings gives no negative particle mass.

The stationary comparison requires independent preparation of each line. Immediately after a sharp insertion, $u_1$ has precisely the same impulse coefficient as the neutral copy conditioned on site 1 being vacant. In both words site 1 is sharp, killing the exchange expectation on the first bond. The other bonds see identical amplitudes. The table therefore cannot be interpreted as the instantaneous work of the inserted stock. [Current and momentum test](MOMENTUM.md) · [Energy offsets at fixed load](../native_mass_identifiability/README.md)

**Controls.** Keep the same swaps, cuts and symmetry but switch off the electric energy. The uniform words are then exact ground vectors. Counting occupied positions gives $p_j=1/2$, $Z_j=(m/2+1)/m$ everywhere and $D(h)-D(g)=-J/m$. The exchange-only exclusion effect is smaller and the stationary line no longer distinguishes the sites. With the [eight-unit neighbour load cost](terminals.py) restored instead, the eight-seat vacancy arm at unit gain gives $-0.000315$ for the difference. This last result is a stationary calculation without a filter claim. Replacing every vacancy in the binary arm by an upper leaves the electric phase response unchanged. A phase on total local load is then constant at each site and gives zero work. The tests distinguish these two settings.

## Finite preparation and integer bounds

Use the same [arm matrix](medium_bounds.py) in each sector. Omit only constants common to every word in that sector. Write $x>0$ for an unnormalized integer trial vector, $r_i=(Hx)_i/x_i$ and $\delta$ for an enclosing width of those ratios. The numerical eigensolver and relaxation only propose $x$. The positive ground vector puts the true lowest energy between the extremal ratios.

**A vector bound.** The auxiliary operator $K=H-\operatorname{diag}(r)$ annihilates $x$. For $v_i=x_i f_i$ its form is
$$
\langle v,Kv\rangle=\tfrac J2\sum_{i\sim j}x_i x_j |f_i-f_j|^2
$$
over unordered word exchanges. Build a spanning tree of maximum depth $d$. For every child $i$ with parent $p$ bound the squared mass in its subtree by $L x_i x_p$. Subtract the root value of $f$, telescope on each root path and apply Cauchy–Schwarz. This gives
$$
\min_z\sum_i x_i^2|f_i-z|^2\le dL\sum_{i\sim j} x_i x_j|f_i-f_j|^2.
$$
Hence $K$ has gap at least $\gamma=J/(2dL)$ and $H$ has gap at least $\gamma-\delta$. For the exact ground vector $g$, $\|Kg\|\le\delta$, so $\|g-x/\|x\|\|\le2\delta/\gamma$. The replay checks this last bound at $\epsilon=10^{-8}$ by integer arithmetic in both sectors. It allows $2\epsilon$ for $p_j$. Trial herald probabilities are at least $1/4$, so normalizing the projected input costs at most $4\epsilon$ in vector norm. Thus $Z_j$ has error at most $10\epsilon$. The error in the coefficient difference is at most $2J(m-1)\epsilon$.

**A finite clock filter.** Prepare the same sharp word as the [terminal loader](terminals.py), with one extra donor switch for the negative starting word. Independently for each reference use twelve coherent duration registers of length $D=2^{16},2^{19},2^{23}$ at 8, 12 and 16 sites respectively. As in the [stationary reader](MEDIUM.md), park the known sharp input first, release for the sum of the durations and end all branches at the same clock reading. Correct the known parked phase and tune to a ratio-interval midpoint $\omega$ in the same internal energy convention. Project the registers back onto the uniform states. A line of energy $E$ has survival amplitude in magnitude
$$
\left|\frac{\sin(D(E-\omega)/6)}{D\sin((E-\omega)/6)}\right|^{12}.
$$
The replay verifies $\delta<10^{-12}$, $D\gamma\ge100$ and initial ground probability at least 0.001. The ground amplitude factor exceeds 0.99 by the small-angle sine bound. Every other line below 18 has denominator in magnitude at least $100/13$, using $E-\omega\ge\gamma-\delta$ and $0<(E-\omega)/6\le3$. The amplitude factor is below $(13/100)^{12}$.

For the possible aliases above or at 18, first use the absolute row sums if they suffice. Otherwise put $B=7\cdot3600$ and $P_k(E)=B^k T_k(E/7-1)$ for the Chebyshev polynomial $T_k$. Its magnitude increases on $[18,\infty)$. Thus the entire high-energy input probability is at most $\|P_{30}(H)w\|^2/P_{30}(18)^2$ for the sharp input $w$. The integer recurrence checks a bound below $10^{-20}$. Even allowing unit transmission there, conditioning gives trace distance below $10^{-8}$ from the chosen ground mode and success probability above 0.00098 per sharp start. Launch conditioning and the independent reference allow less than $10^{-6}$ extra on each return score. The longest filter uses up to $12(2^{23}-1)$ records per attempt. These are finite resource estimates on the supplied apparatus. The preparation does not imply spontaneous cooling.

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.charge_travel
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_charge_travel.py
```
