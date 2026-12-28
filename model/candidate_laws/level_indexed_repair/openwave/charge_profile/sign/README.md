# Can a receiver measure the sign of an electric response?

**Receiver 11 disproved an interference reading of its own counts.** Three independently funded sources each gave one click in four exposures. Opening the reference with either other source gave zero. If those two dark settings measured destructive interference, opening the two other sources together had to give four clicks in four. Receiver 11 counted zero. This held under both source orders and both intake priorities on the complete Level 0 sphere. [Planned comparison](PLAN.md) · [Counts and receiver clocks](readings.json) · [Bilateral books](books.json.gz)

**A separate mounted detector passed its held prediction.** On two bounded Level 202 collars, receiver 160 took fourteen paid clock readings in each exposure. Two reference pairs forecast a below-quarter power report for pulses on credits 7 and 14. Observer 1601 received the low report. Summing individual powers on the same drive history gave the high report. The phase pickup and its response to pulses were supplied. The signed electric transfer on an identified product remains open. [Pulse-pair records and controls](pulse_pair/README.md)

[Play the six observer comparisons in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=reference-sign) · [Portable replay](replay.json)

### What receiver 11 measured

Stations 3, 11 and 5 served respectively as reference R, standard E and test T. These names describe switch positions. No source was assigned an electric charge. Each enabled station issued one funded transfer. The four equally enrolled door preparations sent the three sources either toward station 0 or along three alternatives that bypassed it. Every enabled source paid in all four preparations. Station 0 had three opportunities to disburse what it received, followed by one fresh, independently funded payment. Station 11 counted payments from 0 **between** the opening credit from 14 and the closing credit from 18 on its own clock. Preparation, grants and requests were mounted laboratory apparatus. The counting window used only delivered tickets.

| Enabled sources | R | E | T | RE | RT | ET (held) | RET | Blank | Direct control |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Hits in four equally enrolled exposures | 1 | 1 | 1 | 0 | 0 | **0** | 0 | 0 | 4 |

On the through setting a lone R gave 11 opening, signal and closing credits 1, 2, 3. With E and T together, 11 had already received a transfer from 0 *before* its opening mark. Its marks were credits 2 and 3, with no intervening payment. The independently funded final payment always occurred. The mixer used the next door in its ordinary cyclic order, which sent that payment elsewhere. The direct control pointed its initial door toward 11 with the sources off. The reader verified all 672 bilateral tickets in 144 exposures, including 48 source admissions at 0. These are exact finite enrollment fractions. The four groups repeated the protocol on the same prepared sphere.

### A held prediction before assigning signs

Suppose each open source contributes a fixed elastic amplitude, all open amplitudes add before detection, and the yield is their summed squared norm across the same detected channels and incident population. Represent the reference, standard and test by real vectors $r,e,t$ after realifying complex amplitudes. Positive detector efficiencies can be absorbed in the vectors, as can common mixture weights by taking a direct sum. This requires the same efficiency, background and normalization under every shutter choice. Independently distinguishable source histories need their own output channels.

Then

$$
  \|e+t\|\;\ge\;2\|r\|-\|r+e\|-\|r+t\|.
$$

It follows by writing $2r=(r+e)+(r+t)-(e+t)$. At zero RE and RT yields, $e=t=-r$, forcing $Y_{ET}=4Y_R$ in any number of channels. For finite resolution, a lower bound on the R yield and upper bounds on RE and RT give a lower bound on the held yield by taking square roots in this inequality and squaring the positive part. For example, with $Y_R\ge1/4$ and each dark yield at most $1/144$, the held yield must be at least $25/36$. Positive detector gains or extra unresolved additive channels cannot reconcile the exact recorded yields. The count at this apparatus measures a change of destination after earlier payments. [Finite implications](Sign.lean)

### When can a common reference certify a sign?

With the common detector response independently established, measure the blank, reference-only, standard-only and test-only yields and the two reference pairs. Use blank-subtracted yields on a common incident exposure scale. Write $R=Y_R>0, E=Y_E, T=Y_T$, and set $c_j=(Y_{Rj}-R-Y_j)/2$ for $j=E,T$. Each $c_j$ is the real overlap of the reference with the corresponding vector. Projection parallel and perpendicular to the reference gives the sharp bounds

$$
    \operatorname{Re}\langle e,t\rangle
    \in \frac{c_Ec_T}{R}\;\pm\;
       \sqrt{(E-c_E^2/R)(T-c_T^2/R)}.
$$

The residuals must be nonnegative. Their product bounds the squared perpendicular overlap by Cauchy–Schwarz. Parallel or opposing perpendicular components attain the endpoints. For positive single yields a nonzero sign is forced when $c_E^2/(RE)+c_T^2/(RT)>1$. It is the sign of $c_Ec_T$. With measurement error, the whole permitted interval must stay on one side of zero.

The ambiguity below threshold is real. With unit reference $(1,0)$, take $e=(3/5,4/5)$ and $t=(3/5,\pm4/5)$. All three singles and both reference-pair readings agree for the two possibilities, yet the actual standard–test overlaps are +1 and −7/25. The held ET shutter distinguishes them.

**Remaining physical premise for the OW-14 charge profile and related OW-12 constituent comparisons.** A resolved sign belongs to the *detected overlap*. To interpret it as the sign of an electric form factor on a particular product, independently identify that product before and after the measurement, enroll the same momentum transfer and elastic channels, and calibrate the standard's known signed electric response in the same convention. Bound spin, magnetic and other channels that also overlap the standard. A positive common electric transfer factor, or a bounded contaminating overlap smaller than the resolved gap, would carry the sign to the charge comparison. The three real source payments establish the false-positive control. They supply neither this electric transfer calibration nor a neutral target's radial charge profile. The same held comparison is available to the [charge-profile test](../) and the [paired-rate experiment](../../paired_rates/).

### Allowing a coherent background

For a common additive receiver with a background amplitude $b$, let $R,E,T$ be the *observed single-pulse vectors*, including the background. The observed pair vectors are $R+E-b$, $R+T-b$ and $E+T-b$. Write $Y_A$ for the squared norm observed with shutters $A$, including $Y_0$ on the blank. A bright RT pair and a dark RE pair then give an upper bound on the held ET pair. Put $L=\max(0,\sqrt{Y_{RT}}-\sqrt{Y_0})$. The reverse triangle inequality gives $L\le\|R+T\|$. The parallelogram identity bounds $\|T-R\|^2$ by $2Y_R+2Y_T-L^2$. Since $E+T-b=(R+E-b)+(T-R)$,

$$
\sqrt{Y_{ET}}\;\le\;\sqrt{Y_{RE}}+\sqrt{2Y_R+2Y_T-L^2}.
$$

Upper-limit inputs take their upper bounds and the lower-limit bright input takes its lower bound. For $Y_R,Y_T\le1.01$, $Y_{RE}\le0.06$ and $Y_{RT}>3.99$, an exact zero background implies $Y_{ET}<0.22$. A measured blank of at most $10^{-6}$ implies $Y_{ET}<0.228$ even if the background is coherent. A blank of 0.05 would give only $Y_{ET}<1.417$. For example, in two real channels take $b=(-0.2,0)$, $R=(0.9,\sqrt{0.19})$, $T=(0.9,-\sqrt{0.19})$ and $E=(-1.1,-\sqrt{0.19})/\sqrt{1.4}$. All three singles give 1, the reference pairs give about 0.0336 and 4, and the blank gives 0.04. The held pair gives about 0.676, above ¼. Subtracting a blank *power* cannot correct a coherent *amplitude* offset.

Once the held shutter has been read, the comparison $Y_{ET}-Y_E-Y_T+Y_0$ equals twice the real overlap of the two pulse contributions above the background. Here the unknown background cancels exactly. A held result at most ¼ with both singles above 0.99 and the blank at most $10^{-6}$ certifies a strictly negative overlap below −0.86499. The [matched-credit optical experiment](pulse_pair/README.md) tests the forecast and the sign on the particle team's independently mounted receiver. [Finite bounds and four-shutter identity](Sign.lean)

### Reproduce

Run from this directory with the reference-law Python environment (NumPy and the native C compiler) for acquisition. The cold reader uses the Python standard library and the existing bilateral-ticket decoder. Both commands compare to the committed records. From RER's `Lean/` directory the last command checks the geometric implications.

```sh
python acquire.py
python3 -IBS read.py
lake env lean ../model/candidate_laws/level_indexed_repair/openwave/charge_profile/sign/Sign.lean
```
