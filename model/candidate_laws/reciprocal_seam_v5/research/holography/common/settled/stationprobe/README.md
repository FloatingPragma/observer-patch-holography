# A local return changes under equal-action redistribution

[Plan](PLAN.md) · [Native calculation](probe.py) · [Counts](probe.json) · [Independent check](test_probe.py)

**2a · H and Y detect the change.** An independent neutral probe meets the delivered source through a single bridge. The station gets no source label, delivery program, angular sign or radius. Its two local phase comparisons distinguish moving the same total action from increasing the loading on both programs. For a transfer of $+1/16$ the phase comparison predicted **.433094** for the first H hit at its second check. Fresh monitored copies gave **.433124**. The reverse transfer gave **.435053** predicted and **.435069** observed.

**2b · The comparison measures a local delay in recorded checks.** It can discriminate these sources even without the program tape at the station. A source with the same radius on the opposite bearing reverses the sign of the delay response. This rules out dependence on shell weight and radius alone for this probe. The return includes direct exchange and disturbance of the source. There is no calibration to proper length or a common lapse.

## The station and the source

Use [the registered v5 World fork 204](../scatter/README.md#which-records-are-compared), job `20261216-v5-r13952-02`, Level 202 shot 0, seed 2026120202. The [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 is `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [111-home extract](../returns/sites.json) SHA-256 is `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. Those records fix the enrolled contacts, stock and fields. The probes and all trial counts are simulated follow-ups under the [release rule](../../../../../SPEC.md#release-and-detection).

Add 1600534000 to the suffixes. The eight source homes are D,B,A,C,X,Z,U,T = 782,777,730,731,728,776,729,550. H,Y = 556,559 are the station. Use the [second neutral at H](../scatter/LOAD.md) and vacate Y and the two analyzer helpers 557,549 before enrollment. Move positive singles into vacancies in the following order, with a sharp field check after each two-turn transfer.

```
558→553   Y→558   582→583   549→582   557→549   582→588   549→582
```

All positive-label choices give the same probabilities. Combined one-pass stock success is .99902754. The receipt counts discarded assemblies and pre-launch retries. All station settings are fixed before the source is read.

Use the [54-visit programs](../scatter/RADII.md) and [two complementary exposures](../scatter/ECHO.md). Select centre and plus equally. Their respective active probabilities are $1/2+u+t$ and $1/2+u-t$, with D and B equiprobable on activation and the even XZ blank otherwise. Thus $u$ is uniform loading and $t$ is the [equal-total transfer](../scatter/REDISTRIBUTION.md). The phase and the later H checks use independent copies.

1. **Probe.** Split the H neutral with one HY turn. In a second bank use three HY turns to reverse just the probe coherence at identical input populations. Do not ask which site is occupied.
2. **Release.** Use every edge of this ten-home tree. Native ascending priorities give four layers per period, $(UT,BA)$, $(CU,TH,BD)$, $(CX,HY)$, $(XZ,AC)$. H and Y have one HY comparison per period. The last layer acts away from H and commutes with its position check. The oriented fields on DB,BA,AC,CX,XZ,CU,UT,TH,HY are $(0,0,0,0,1,0,-1,-2,-1)$. There is no switch based on the source. Superpose all paths between observations.
3. **Phase.** Stop at the first or second HY appointment on different copies. Read the [local X or Y sign](../sky/sky.py) using H,Y,557,549. Report zero for an empty or doubly occupied station, retaining those counts. Write $C_n=E[X]+iE[Y]$. Use $Z_n$ equal to half the difference between the one-turn and three-turn launches. All contributions independent of the probe's starting coherence cancel, even if an incoming source also reaches H. No individual neutral has to be tracked after contact.
4. **Held check.** On fresh one-turn copies H writes the presence or absence of a neutral at each successive HY return. Stop at the first hit or the second check, recording both misses. No intervening occupation check occurs in the phase experiment. The station waits on its own appointments. A period number by itself has no meaning as proper duration.

## Prediction from the local comparisons

The exact answers on this two-parameter family are
$$
 Z_1=-7/16+u/8,\qquad
 Z_2=[-7-2u+6t-i(66+4u)]/256.
$$
Write $x_n=\Re Z_n$. H and Y can recover $u=8(x_1+7/16)$ and $t=(128x_2+7/2+u)/3$. Equivalently the two detector gains have determinant $3/1024$. The first-hit probabilities, including all trials in the denominator, are
$$
 f_1=9/64+u/32,\qquad f_2=889/2048+3u/256-t/64.
$$
The capped waiting statistic, scoring misses as three, is $3-2f_1-f_2$. Its transfer slope is $+1/64$ checks. Omitting the first question gives H occupation $83/128+3u/256-3t/256$ on the second return, a different experiment. The signed phase change $\arg(Z_2\overline Z_1)$ has reference slope $396/4405$ radians per unit $t$.

**Derivation.** Work with the 45 unordered placements of two neutral singles. Let $S_{ij}$ permute the endpoints of the corresponding edge, fixing equal occupancies. A single turn is $[(1-i)I+(1+i)S_{ij}]/2$ after removing the common electric phase. Let $W$ be the product over one period, $v$ the launch and $P$ the H occupancy projector. The two probabilities for this column are $\|PWv\|^2$ and $\|PW(I-P)Wv\|^2$. For either phase reading sum $2\overline{v_{aH}}v_{aY}$ over exterior placements $a$, using the column after the requested periods. The X and Y analyzers realize its real and imaginary parts. Average over the two programs and their three opening alternatives. The [independent test](test_probe.py) multiplies these exchanges directly as dyadic numbers, omitting a common $1/\sqrt2$ on each column. It checks every coefficient above exactly. [The station calculation](probe.py) separately exponentiates the registered generators, checks the result against the release engine and compiles the local analyzer.

| $16u$ | $16t$ | Recovered $u$ | Recovered $t$ | Phase in radians | Forecast $f_2$ | Held $f_2$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | −.00002 | .00020 | 1.46511 | .434079 | .434076 |
| 0 | 1 | .00006 | .06326 | 1.47086 | .433094 | .433124 |
| 0 | −1 | .00002 | −.06214 | 1.45958 | .435053 | .435069 |
| 1 | 0 | .06257 | −.00063 | 1.46359 | .434825 | .434792 |
| −1 | 0 | −.06246 | −.00003 | 1.46661 | .433351 | .433367 |
| 1 | −1 | .06241 | −.06253 | 1.45803 | .435791 | .435785 |

Each bank uses $N=2^{30}$ aggregate draws from the finite law. Each quadrature lists positive, negative, double and empty. The reference transfer uses no fitted output. Take $e=\sqrt{\ln(400/10^{-6})/(2N)}=.00009604$ rounded up. For fewer than 200 scalar means the simultaneous Hoeffding errors are at most $e$ for probabilities and $2e$ for signed means except with probability $10^{-6}$. This gives $16e$ for $u$, $91e$ for $t$, and $2.5e$ for the held $f_2$ difference by substituting $t$ into the prediction before bounding. On these inputs $|Z_1|>.42$ and $|Z_2|>.25$. Summing $\arcsin(2\sqrt2 e/|Z_n|)$ gives a phase error below .0018 radians.

## Controls and costs

* Isolate TH while retaining the other turns. Every transfer and loading derivative of the local probe and H hit readings vanishes. Ignoring the probe sign removes access to the signed difference. The pooled phase reading itself can contain direct source arrivals.
* Replace plus by minus, with [the same radius and costs](../scatter/RADII.md). Even after independent reference subtraction, the $t$ slope of $x_2$ changes from $3/128$ to $-1/128$, and that of $f_2$ from $-1/64$ to $1/1024$. A spherical interpretation would need a justified angular average and a separate calibration of how this station couples.
* In units $k=\pi/4$, prepared transport plus the two exposures costs $12+14u$ in mean excess exchange action. The two exposures alone give $1+2u$. Neither depends on $t$. The forward or reversed probe launch adds 1 or 3. During two unmarked forward periods, summing the instantaneous generators on the evolving inputs gives $6.38794+3.11914u-.43359t$ with an additional common electric phase of $8(7/108)$. The excess on the four source pairs after that interaction has transfer slope $-.234375$, compared with $-.21875$ for the disconnected control. Thus equal delivered price does not imply equal cost through interrogation. These figures exclude stock preparation, encoding and terminal analysis. The disturbance and these costs leave a signal through local exchange as an alternative to any gravitational inference.

## Reproduction

From the repository root, run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.stationprobe
.venv/bin/python -B -W error -m "$m.probe"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_probe"
```
