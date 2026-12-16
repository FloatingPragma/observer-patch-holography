# Two sharp hits predict the price of a longer charged flight

**Seven short comparisons recover the electric coefficients of seven links, allowing each to be different.** They predict five held comparisons, including a joint hit after an exchange on the fourth write. All seven coefficients are \(1/108\). The twenty-fivefold increase in phase contrast on the longest flight comes entirely from overlap. A control changing just the fourth write escapes all seven calibrations and fails the held prediction.

[Active contact test](front_tariff.md) · [Terminal frequencies](crossed_flight.json) · [Replay](crossed_flight.py) · [Path counts and independent calculation](test_crossed_flight.py) · [One-write interleaving](../threshold_readout/interleaved.md)

## 2a · What to compare

Use the Level 4 path, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups. Number the holders from zero.

    (2967,2964) (2996,2984) (3028,3031) (3030,2985) (2990,2991) (2989,2986)

X is colour 1. Y is either [colour 2](double_front.md) or a [lower](price_distance.md), with charge \(q=1,-3\) respectively in thirds. Keep ten vacancies, the matching electric writes for every launch component and the respective parked exterior. For positions x,y the rightward field on link e is
\[
 f_e=b+1[x\le e]+q\,1[y\le e],\qquad b=-1,\ 3
\]
respectively. The two inventories require different exteriors. The comparison assumes the same charge unit and exchange law across them. The individual phases give a check on that assumption.

Choose an even s, terminal write n and half receiver separation j from the table. At \(x_0=s,\ x_1=s+2n-1\) prepare X with amplitudes \((1,z)/\sqrt2\). On separate copies put Y sharply at \(y_d=x_d+2j\) for \(d=0,1\). Alternate A inside parentheses then B between cells. Count continuing records from release, including waits. At n keep the frequency \(p_d(z)\) of **X at \(s+n\) and Y at \(s+n+2j\)** over all attempts. No tapping during flight, bypass or coherent terminal analysis is used. Supply the launch coherence including the writes, a common phase convention across both Y positions, calibrated labels and a common release schedule.

\[
 Z_d=[p_d(1)-p_d(-1)+i(p_d(i)-p_d(-i))]/2,
 \quad \Phi_q=\arg(Z_0\overline{Z_1}),\qquad
 A=\tfrac14\arg\exp[i(\Phi_{-3}-\Phi_{1})].
\]
The last reading is modulo \(\pi/2\). Use the branch \(|A|<\pi/4\), satisfied for all trials here. A positive detector gain and background can differ by setting d and inventory if stable across z. A common offset in launch phase cancels between the two Y positions. An offset conditional on Y could fake the result. With independent propagation of distinguishable tags, \(Z_0\overline{Z_1}\) is real nonnegative. Loss of X coherence makes the phase unreadable.

| s | n | j | Measured A in units of 1/108 | Role |
|---|---:|---:|---:|---|
| 0,2,4,6 | 2 | 1 | 1 each | four single links |
| 0,2,4 | 3 | 1 | 5 each | three intervening links |
| 0,2 | 4 | 1 | 13 each | held |
| 0 | 5 | 1 | 25 | held |
| 0 | 3 | 2 | 1 | wider receiver spacing |
| 0 | 3 | 3 | 0 | disjoint |

## 1 · Why the flight isolates the interaction

Let \(U_{ld}\) be the terminal amplitude for the sharp start \(x_l,y_d\). Then \(Z_d=U_{0d}\overline{U_{1d}}\). For each tag the left start needs n transfers. The right start needs \(n-1\) transfers followed by a stay. An earlier stay would turn the next active link the wrong way. Thus the coincidence selects one path per start. For \(m=n-j>0\), only \(U_{10}\) includes a direct X–Y exchange, at write m on link \(c=s+n+j-1\).

For the [local generator](../../SPEC.md#the-local-comparison), a transfer on a bond with price difference Δ contributes \(i\exp(-ig)g\sin(h)/h\) times the phase of the mean endpoint price, where \(h^2=g^2+\Delta^2/4,\ g=\pi/4\). All sine factors are positive here. Disjoint active bonds factor because a hop changes only its own electric link. Every final stay contributes the same local factor for a given tag and start regardless of the other start, since the two terminal cells are disjoint with X on the left. The four-path phase therefore cancels these factors, all additive site prices and every transfer phase except for counting the shared exchange once instead of twice. This leaves \(\pi/2-g\) when the tags meet, common to both inventories.

For a stationary electric price \(\sum_e\chi_e f_e^2\), only the mixed term \(2q\,1[x\le e]1[y\le e]\) survives the alternating sum over starts. Before write 1 the overlapping intervals span \(2m-1\) links centred at c. They shrink by one at each end per write. Each transfer charges the mean of its endpoints, so the initial overlap counts once and each intermediate overlap twice. Thus, modulo full turns,
\[
 \Phi_q=\mathbf1_{\{m>0\}}(\pi/2-g)-q A,\qquad
 A=\sum_e (2m-1-2|e-c|)_+\,\chi_e .
\]
The formula also covers the disjoint control. At \(m=1\) read \(\chi_c\) directly. At \(m=2\) subtract the two already calibrated neighbours and divide by three. No uniform price or choice of long-flight amplitude enters the remaining predictions.

## Controls and resolution

* The same charges with extra site prices \(0.17\sin x+0.13\cos y\) change a joint rate by more than .02 and preserve every phase comparison.
* Raise the electric price of 2996–2984 alone by half. The inferred price on that link rises to 1/72. The longest reading becomes 25.5 in the table units, predicted by the short flights. Instead raise only 3031–3030 on write four by half. The longest reading again becomes 25.5, while the prediction stays 25. These are changed-generator controls. Either explanation fits the long reading alone.
* All simulated \(|Z_d|>.00096\). With absolute error \(10^{-7}\) per raw probability, each A costs at most \(\arcsin(\sqrt2\,10^{-7}/.00096)\) radians. The largest sum of absolute prediction coefficients after substitution is \(23/3\). The combined error is below .00128, less than half the late discrepancy \(1/216\). Additional phase, charge and timing calibration errors need their own allowances. No achieved sampling precision is claimed.

This tests a connected price during actual exchange and supplies a common interaction check for the two charged sectors. Wait counts and overlap lengths are measured path scales. The fourth-write control detects a dependence on exposure time or schedule. It does not identify physical momentum transfer, a rest energy, or a lightest charged threshold. **No intrinsic running is inferred.**

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.crossed_flight"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_crossed_flight"
~~~
