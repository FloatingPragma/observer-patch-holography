# Two local clocks and a held return

**2a · Result.** On each of the [three balanced transports](../scatter/RADII.md) the AC and XZ pilots separately read **one full modular step**. Their relative phase predicts how often an independent, uninterrupted signal returns to DB or AC. After exposing just DB and AC that frequency drops from one half to one quarter. Exposing XZ and UT as well restores one half. The complete transfer synchronizes the two readings. Adding their advances would give twice the measured modular time.

**2b · Consequence.** This gives a consistent comparison at the endpoints. The intermediate stop fails as a point of stationary modular evolution on the original joint reader. Combining the local gaps with the independently counted [tally clock rates](../scatter/REDISTRIBUTION.md) also excludes a single fixed **proper** energy gap across the two radii if the tallies measure static lapse and both preparations are thermal. The overall conversion to central proper time remains free.

[Reader](read.py) · [Receipt](receipt.json) · [Tests](test_read.py)

## Same preparation, disjoint readers

Use v5 World fork 204, Level 202 job 20261216-v5-r13952-02, shot 0, seed 2026120202. [Manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. Add 1600534000 to D,B,A,C,X,Z,U,T = 782,777,730,731,728,776,729,550. The archive records D. These are fresh simulated preparations. Use the [three-alternative code](../scatter/ECHO.md) and the 54-visit centre, plus and minus programs. The [generators](../scatter/phase.py) include the field term on every exposure. Its common phase cancels. The paired programs, sharp launches, timing of the controls and matching of copies are apparatus.

Let $V$ have the three transported columns DB difference, AC difference and XZ sum. Let $Q_L,Q_R$ project onto the first and last four seats. In each program
$$
 V^\dagger Q_jV=I_3/2.
$$
Indeed the two active columns project onto orthogonal odd halves of squared norm $1/2$ by the paired turns. The blank is even and splits equally because its XZ sum mixes with AC once and any further mixing stays within a bank. The tests multiply the actual release matrices and independently check the short paired words. More generally $V^\dagger Q_j V=c_jI$ is necessary and sufficient for admission independent of every coherent input, by polarization. Skipping transport gives $\mathrm{diag}(1,1,0)$ on the left and loses this property.

Consequently $J_j=\sqrt2 Q_j V$ is an isometry. These are orthogonal alternatives for one neutral. Condition on presence on a specified side. The report weights there are the original $(1/4,1/4,1/2)$ and the gap relative to blank is $\lambda=\ln2$. Compare the sealed sharp launch labels only after recording the side. The receipt retains counts for both sides. On the three labels write $N=\mathrm{diag}(1,1,0)$. The local shutter generator relative to the common offset satisfies $H_j J_j=J_j(2kN)$ for $k=\pi/4$, and $H_j J_{-j}=0$. Thus each bank's own occupied code realizes a modular step $s=2k/\lambda$. No additive duration for disjoint operations follows.

## Measure their phase difference before predicting closure

On fresh copies prepare the blank minus $i$ times the B alternative, normalized by $\sqrt2$, using the three routed visits in [the coherent test](../scatter/echo.py). Transport this signal. Ask A minus C and X minus Z for their occupation differences. On a second copy do the same after **one additional turn on each of these two pairs**. Other seats contribute zero. For even and odd amplitudes $e,d$ on a pair the first reading is $2\Re(d\bar e)$. The extra turn multiplies $d$ by $-i$, so the second is $2\Im(d\bar e)$. The complex reading $z$ has initial magnitude at least $1/4$ in every case. Hence $-\arg(z_{\rm stop}/z_{\rm start})$ measures the signed shutter angle modulo $2\pi$. The calibrated generator identifies the branch. A classical mixture in place of the coherent pilot erases this contrast.

On held copies, keep the original three-alternative mixture. Undo the route only after the chosen stop and read all eight final seats. The active return amplitude in the original active subspace is $(e^{-i\theta_L}+e^{-i\theta_R})/2$ times identity, from the two isometries. The blank returns to XZ. This gives the held probability per offer
$$
 \Pr(DB\text{ or }AC)=\frac{1+\cos(\theta_L-\theta_R)}4 .
$$

| Program | AC modular step | XZ modular step | Held after left alone | Held after both |
|---|---:|---:|---:|---:|
| Centre | 2.26449 | 2.26740 | .250058 | .500105 |
| Plus | 2.26610 | 2.26902 | .249888 | .499915 |
| Minus | 2.25964 | 2.26295 | .250144 | .500038 |

Exposing all four pairs together gives the same relative phase and closure as the two complementary banks. Two left exposures give zero return. The original active subspace loses half its probability at the left-only stop, despite no which-side reading before undo. Any stationary KMS evolution of that same fixed reference would preserve every one-time expectation. This excludes treating that stop as an intermediate time on the same stationary joint algebra. A controller can instead close the joint clock only when both local advances match. The local detector times do not determine which bank acted first.

Each bank uses $2^{22}$ simulated trials. The receipt retains the stock retries, preparation misses, two eight-seat quadrature tapes and independent sharp returns. Hoeffding over fewer than 1000 proportions gives simultaneous tolerance $\epsilon=.001598$ at failure probability $10^{-6}$. Each complex reading has error at most $2\sqrt2\epsilon$. The resulting angle error is at most .03616 radians. The gap estimate uses twice the blank count over total active counts on that side, taking the logarithm. Its error is at most $\ln[(1+4\epsilon)/(1-8\epsilon)]<.01924$. Allow .119 modular units for each step.

## What a second clock can fix

Suppose the two independently measured [tally rates](../scatter/redistribution.json) give a proper clock ratio $n$ for plus versus centre. Their intervals imply $.70471\le n\le .70962$. In static thermal equilibrium the local inverse temperatures have this ratio. Thus local proper energy splittings $\omega$ satisfying the thermal weights must obey
$$
 \frac{\omega_+}{\omega_0}=\frac{\lambda_+}{n\,\lambda_0}.
$$
The two independent bank comparisons each place this between **1.332 and 1.500**, allowing also the tally error probability below $2.1\times10^{-8}$. Equal proper gaps would predict active probability .55058 at the displaced radius in the ideal calibration, whereas the preparation fixes .5. This is a consistency test of a proposed thermal interpretation of controlled records. It does not measure equilibration. At common action the required proper durations have ratio .6668 to .7507.

There is an exact scale ambiguity. For every $B>0$ set $\beta_j=BaN_j$ with $N_0=1,N_+=n$, $\omega_j=\lambda_j/\beta_j$ and $\Delta\tau_j=\beta_j s_j$. All observed weights, phases, closures and rate ratios agree for every $B$. The static de Sitter vacuum normalization $B=2\pi$ would give $\Delta\tau_0/a=\pi^2/\ln2=14.23883$. **An independent test** would time a genuine radial round trip from the central clock to the plus station at $r=1/\sqrt2$ on the same clock. In the static light metric the time is $2a\operatorname{atanh}(1/\sqrt2)$, predicting 8.07764 such intervals per completed shutter step, or a central phase .19446 radians per echo. This requires identifiable emission and return on a running clock. Neither the [log ratio of hits](../skyflight/SHARED.md) nor the [closed angular transfer](../skyframe/TRANSFER.md) supplies that comparison.

From RER run
~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.clockmatch
.venv/bin/python -B -Werror -m "$m.read"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_read"
~~~
