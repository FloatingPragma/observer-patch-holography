# OpenWave row 28 · Does OPH predict the observed cosmic acceleration?

**Local research packet. Filing on HOLD.** The proposed OPH horizon capacity fixes a vacuum amplitude that is compatible with the DESI DR2 distance measurements when the total matter density is calibrated. The apparent conflict between a high-redshift forecast and a thirteen-point fit is explained quantitatively by the uncertainty of the single distance used for calibration. The native model still needs to select a physical horizon and count its correctable records. OpenWave asks for Λ from the model's own mechanism, never fitted, with the gaps and a falsification identified. Its M10 cell is 🚧 not yet tested. [Official criterion and M10 status][ow] · [M10.4 specification][pin]

## What was calibrated?

The proposed OPH repair-cost law uses the larger root of $X(b-X)=6\pi$, where $b=6\pi/(P\alpha_U)$ and $N=\pi e^X$. The archived pricing inputs give $N=3.30294\times10^{122}$ nats. If observers identify this with the entropy of the same four-dimensional de Sitter horizon whose area they measure, $A_{\rm hor}=4\ell_\star^2 N=12\pi/\Lambda$ and $\Lambda\ell_\star^2=2.85345\times10^{-122}$. This conversion assumes the horizon identification. It also requires a physical length standard. Here $\ell_\star=1.616255(18)\times10^{-35}$ m, the CODATA Planck length. We adopt the Planck base-model drag ruler $r_d=147.09\pm0.26$ Mpc. The radius of an observed cosmic horizon enters none of these numerical inputs. The pricing alternatives, approximate astronomical scale and DESI data were already known. [Pricing certificate][price] · [Planck drag ruler, Tables 1–2][planck] · [CODATA length][codata]

For spatially flat homogeneous expansion with comoving pressureless matter and a constant vacuum term, set
\[
   (Hr_d/c)^2=A(1+z)^3+B,\qquad B=\Lambda r_d^2/3=0.00075006137.
\]
Here $A$ measures **all** pressureless matter. The model supplies $B$ conditional on the above assumptions. The test infers $A$ from data. DESI reports $D_H/r_d=c/(Hr_d)$, $D_M/r_d=\int_0^z(D_H/r_d)\,dz'$ and $D_V/r_d=[z(D_M/r_d)^2(D_H/r_d)]^{1/3}$. The file contains thirteen such distance coordinates in seven redshift groups, with the full $13\times13$ covariance. The local copies of both files match the pinned release byte for byte. [DESI DR2 measurements and definitions][desi] · [Original Gaussian data and covariance][data]

## Why the two chi-squared values differ

The radial datum at $z=2.33$ is $D_H/r_d=8.63155\pm0.10106$. Solving its equation with fixed $B$ sets $A=0.000343176$. This central forecast has **$\chi^2=31.3404$** on the published covariance. Fitting $A$ to all thirteen measurements gives $0.000354253$, 3.23% higher, and **$\chi^2=17.2707$** for nominally twelve degrees of freedom ($p=0.140$). At that fit $\Omega_m=0.32079$ and $H_0=67.73$ km/s/Mpc. The first number describes a noisy one-point calibration, and the second quantifies the fit after the other measurements have also determined the density. The difference 14.07 is not a parameter-free measure of inconsistency between the data sets. [Both forecasts with every coordinate][results]

The high-redshift radial measurement alone gives a 99% Gaussian-inversion interval $0.000322204\le A\le0.000366134$. Its transverse partner in the same redshift group has correlation $-0.43064$ with the radial measurement. The replay retains this covariance. If an experiment repeats the radial calibration, the calibrated density and all twelve forecasts fluctuate together. Conditional on a given mock anchor, their whitened errors have a noncentral chi-squared distribution. Integrating its tail for the observed threshold 31.3404 over the single Gaussian anchor gives **0.13995** for a universe with the full-fit $A$. At five specified densities spanning the 99% anchor interval the tails range from 0.12791 to 0.14420. These numbers condition on the displayed true densities. Using a bare twelve-degree-of-freedom tail of 0.00175 would treat the density as known precisely while repeating the measurement that sets it. An independent simulation repeated the complete thirteen-coordinate Gaussian observation and recalibrated every anchor. **9,305 of 65,536** draws exceeded the observed score, a fraction of $0.14198$ with Monte Carlo standard error $0.00136$. [Nonlinear tail integral][replay] · [Independent analytic distance calculation and simulation][verify]

A separate check allows the true density to range freely. A Gaussian training interval covers $A$ with 99% probability. For each admitted $A$, we condition the held coordinates on the observed training vector with the released covariance, enclose the smallest held statistic over the interval, and add the 1% training failure allowance to its largest tail. The resulting conservative predictive $p$-value is 0.238 for the high-redshift forecast of the other twelve. The conventional local-linear predictive covariance gives $\chi^2=17.338$ on twelve coordinates ($p=0.137$). Reversing the split, the other twelve predict the high-redshift radial reading with conditional residual $+0.18766$ and predictive error $0.10362$ drag radii, about 1.81 standard deviations. [Every training interval and residual][results]

## Which distances drive the residual?

Each row below calibrates $A$ using the *other six redshift groups*. The held statistic uses both distance coordinates when a group has two. It includes the uncertainty of the training calibration using the local derivative of the forecast. The last column gives the conservative test allowing the density to range throughout the 99% training interval. The seven held forecasts share training observations.

| Held $z$ | Held coordinates | Predictive $\chi^2$ | Local-linear $p$ | Conservative $p$ |
| ---: | ---: | ---: | ---: | ---: |
| 0.295 | 1 | 0.631 | 0.427 | 0.836 |
| 0.510 | 2 | 2.644 | 0.267 | 0.298 |
| 0.706 | 2 | 6.918 | 0.0315 | 0.246 |
| 0.934 | 2 | 2.884 | 0.236 | 0.254 |
| 1.321 | 2 | 1.663 | 0.435 | 0.521 |
| 1.484 | 2 | 0.850 | 0.654 | 0.874 |
| 2.330 | 2 | 3.654 | 0.161 | 0.807 |

The largest held discrepancy is at $z=0.706$. Its transverse and radial residuals are $-0.24893$ and $-0.56763$ drag radii, with individual predictive standard errors $0.18452$ and $0.33982$. Both residuals are negative and the measurements are anticorrelated. This makes their joint discrepancy larger than either coordinate suggests. Screening seven groups gives a Bonferroni-adjusted local-linear $p=0.220$. The data retain all seven groups in every full-data result.

## Do pre-existing corrections account for it?

The following alternatives change only the stated physical inputs before recalibration. Each receives the **same** high-redshift calibration, full-data density fit and seven held-group tests. The low/high ruler cases use opposite one-error endpoints of the Planck ruler and length. The radiation case adds $C(1+z)^4$ with $C=\Omega_r h^2(100r_d/c)^2$. The two other archived capacity laws use a finite one-step presence factor and a Poisson-limit factor on their common baseline. [Unselected source branches][alternatives]

| Fixed alternative | $\chi^2$ at its high-$z$ anchor | $\chi^2$ after density fit | $p$ for repeating the anchor at its fitted density |
| --- | ---: | ---: | ---: |
| RC-LOAD | 31.340 | 17.271 | 0.140 |
| Low external $B$ endpoint | 33.510 | 17.956 | 0.120 |
| High external $B$ endpoint | 29.279 | 16.617 | 0.163 |
| RC-LOAD and $\Omega_r h^2=4.18\times10^{-5}$ | 31.796 | 17.381 | 0.135 |
| Finite presence | 29.430 | 16.665 | 0.161 |
| Poisson limit | 30.827 | 17.108 | 0.145 |
| Pure dust, $\Lambda=0$ | 12,262.968 | 1,420.183 | below numerical resolution |

The radiation correction moves the full score up by 0.110. Finite presence lowers it by 0.606 and leaves $z=0.706$ the largest held residual. These changes give little discriminating power among the tested positive amplitudes. Choosing the lowest score after seeing DESI would spend those data on selecting a branch. By contrast, pure flat dust has an independent, ruler-free prediction $D_M/D_H=2(1+z)(\sqrt{1+z}-1)$. The six linear contrasts of measured transverse and radial distances give $\chi^2=406.988$ for six degrees of freedom under the Gaussian release. A change in the amount of pressureless matter cannot repair that history. These measurements support expansion beyond homogeneous flat dust; predicting them with a free total dust density does not identify the dark-matter source.

## Can the native construction select this horizon?

In OPH's local Einstein argument, observers compare the entropy of material records and the area of regions matched to the same proper volume. On a common refinement with independent stress, optical geometry and calibrated area-to-entropy coefficient, null balance yields $R(k,k)=8\pi G\,T(k,k)$ for the physical null directions in units $c=1$. A term proportional to the metric leaves every such reading unchanged because $g(k,k)=0$. The tensor completion and stress conservation therefore allow $G_{ab}+\Lambda g_{ab}=8\pi G T_{ab}$ with constant $\Lambda$ on a connected component. This determines its role in the equations and leaves its value open. If the horizon identity supplies a positive $\Lambda$, a vacuum FLRW branch has $\ddot a/a=\Lambda c^2/3$; with matter the sign also depends on its density and pressure. [Finite Einstein derivation and hypotheses][einstein]

A finite OPH source would have to select the **same** horizon in two operations. Observers would identify its causal boundary with the allowed clocks and signals, then count the records its dynamics can write and its observers can distinguish after the allowed continuations. If that number of messages is $M_0$, the record entropy is $\log M_0$ nats. The direct closure equation sets $N=\log M_0(\mathfrak U_N)$. A finite packet with $M_0=D=24$ verifies equality at one size. Continuing the source with a preserved or an erased generation label gives different sets of closed dimensions; the existing measurements have yet to select a physical continuation with a unique macroscopic capacity. [Capacity source checks][closure] · [Physical horizon attachment][attachment]

A proposed native boundary can be falsified locally. In the 80-cell finite experiment, a reporter's component of 468 ports stops a particular material tag. The same native interaction still lets a second receiver read a message across each of its 25 boundary seams. The sender parks a load, the receiver splits and recombines its own load, and the two written energy sectors shift the return phases. For exposure $t=\pi/32$ and native coupling $\kappa=8$, the bit-one click probability is $(2-\cos(4\kappa t)-\cos[(4\kappa+1)t])/4=0.998796$; bit zero gives zero. The archived simulated launches gave 204,551 and zero clicks in 204,800 trials per bit. Keeping the apparatus and exchange but deleting the contrast coupling gave 242 and zero. Distinguishable local receipts cross this boundary for an allowed instrument, ruling it out as a common causal horizon on this setup. The measurement and its control concern this component, not every possible candidate horizon. [Bundled simulation records](data/cut_signal.json) · [Source protocol and implemented dynamics][cut]

**Filing condition.** An OPH experiment can close the open physical premise by identifying independent horizon area and correctable record capacity on the same construction, together with a dynamics that selects the corresponding scale. The finite de Sitter implication then fixes the sign and numerical amplitude. A message crossing the proposed causal horizon, incompatible area and capacity readouts, or held distance data outside the resulting prediction would each test a distinct part of that explanation. The current conditional likelihood result and the native crossing experiment warrant a local report on this question.

## Reproduce offline

With Python 3.12 and the packages in the requirements file, run from this directory. The first script reads only the bundled source and observational data and compares its calculations with the archived output. The second uses a hypergeometric antiderivative in place of Gaussian quadrature, a different optimizer, full Gaussian draws and exact dust-only contrasts. No external service is needed for the replays.

```sh
python replay.py
python verify.py
```

The principal integration uses 48-point Gauss–Legendre quadrature for transverse distances. The repeated-anchor tail agrees at 128 and 192 points over nine standard deviations on either side of the mean (omitted Gaussian mass below $2.3\times10^{-19}$). At a fixed true $A$, the correlated conditional covariance is $C_{hh}-C_{ht}C_{tt}^{-1}C_{th}$. For the local-linear test the replay adds $J\,{\rm Var}(\widehat A)J^\top$, differentiating the **conditional** mean. For the conservative test, the interval for $A$ comes from a monotone positive weighted sum of the training coordinates. The interval is subdivided and monotone distance bounds are propagated through the signed whitening matrix; this allows either sign of the published cross-correlations. The reported frequentist results assume the released Gaussian likelihood and the stated geometry and calibrations. [Replays, inputs and output](results.json)

[ow]: https://github.com/openwave-labs/openwave/blob/c9b5707ac03285eb4c885115245ac2cd5e90273d/MODELS.md#L464
[pin]: https://github.com/openwave-labs/openwave/blob/c9b5707ac03285eb4c885115245ac2cd5e90273d/openwave/xperiments/m10_oph/research/m10_theory_canonical.md
[desi]: https://arxiv.org/abs/2503.14738
[data]: https://github.com/CobayaSampler/bao_data/tree/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2
[planck]: https://arxiv.org/pdf/1807.06209#page=15
[codata]: https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf
[price]: https://github.com/FloatingPragma/observer-patch-holography/blob/374b2390801842d38de9b9c326e79a8ab29a6be5/code/closure_preflight/outputs/rc_load_source_only_certificate.json
[alternatives]: https://github.com/FloatingPragma/observer-patch-holography/blob/9ade2801a7d0b5ebe16a9fc01923b93926246833/code/capacity_readback/manifests/n_closure_branch_certificate.json
[cut]: https://github.com/FloatingPragma/observer-patch-holography/blob/9ade2801a7d0b5ebe16a9fc01923b93926246833/model/candidate_laws/interval_echo/openwave/row_28_acceleration/cut_signal.py
[closure]: https://github.com/FloatingPragma/observer-patch-holography/blob/9ade2801a7d0b5ebe16a9fc01923b93926246833/code/capacity_readback/runtime/direct_n_closure_verdict.json
[attachment]: https://github.com/FloatingPragma/observer-patch-holography/blob/9ade2801a7d0b5ebe16a9fc01923b93926246833/code/capacity_readback/runtime/horizon_record_attachment_verdict.json
[einstein]: https://github.com/FloatingPragma/observer-patch-holography/blob/9ade2801a7d0b5ebe16a9fc01923b93926246833/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf
[replay]: replay.py
[verify]: verify.py
[results]: results.json
