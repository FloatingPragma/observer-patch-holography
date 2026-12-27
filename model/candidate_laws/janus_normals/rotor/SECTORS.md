# Can an earlier sign select a common modular interval?

**Janus Normals · oriented service · 1, 2a and 2b.** A first reply can select the orientation needed for two conditional references to give one phase advance. This is a separate service with a recorded sector. The final law remains open.

[Exclusion and plan](SECTOR_PLAN.md) · [Local comparison](service.py) · [Reader](oriented.py) · [Counts](oriented.jsonl) · [Checks](test_sectors.py)

## 1 · What changed?

Let $p$ be the returning author's first signed direction and $v$ the sender's first signed direction. Choose the member of $\{p,-p\}$ nearer $v$ as the axis for the signal. Write $g=\operatorname{sign}(p\cdot v)$. The axis is $gp$. Keep that decision even when a middle question changes the current signed direction. The comparison that reads the reference alone still checks the original $p$. All available choices are fixed by the two first pages. There are no new draws. The dependencies, messages, stop and [four services](PLAN.md#2a--what-the-sender-should-get-back) are unchanged.

Within the [two nonidentity choices](README.md#integer-check) at oblique inputs, let $h(g)$ denote the turn sign relative to $p$. If the signal response is to depend on the line through $p$ alone, reversing the axis label must leave the response fixed. That changes $g$ and reverses the transverse direction $v\times p$. Hence $h(-g)=-h(g)$. Conversely this suffices. Choosing $h(1)=1$ fixes the global sense. The symmetry and this last convention are supplied. Without the symmetry the [earlier service](SECTOR_PLAN.md) makes another prediction.

## 2a · What information must a clock retain?

For oblique inputs and fixed $p$, split the effective reader into two qubit blocks according to $g$. Their reference states are $\rho_g=(I+g\,p\cdot\sigma/\sqrt5)/2$. The full reference has equal weights on the two blocks. The weights cancel in conjugation. With the convention below, its modular action at $\pi/(5L)$ agrees with the sign response before readout in each block. The test diagonalizes both density matrices and checks all twelve questions for every oblique input pair through ten ideal turns. The actual contact makes at most two turns.

A single qubit with the sector erased has a problem. The equally likely pair $v,-v$ with $p\cdot v>0$ has zero input mean but the first turn gives mean $\sin(\pi/5)(v\times p)$. The aligned pair $p,-p$ also starts with zero mean but keeps it. The two ensembles are the same qubit state. Any channel on that state alone would give the same output. The signed sector permits different responses by retaining the correlation with the input. This assumes the recorded classical tag is available, which the first pages supply. It does not derive a superposition between blocks.

## 2b · Fresh receipts

Home 8 sent a first signed answer to home 0, and 4 sent one to 12. Each sender received a complete prefix back. The table shows $Y$, the transverse component along the original $v\times p$, at the one-turn return. The common-clock predictions are $+0.175244$ for the acute sector and $-0.175244$ for the obtuse sector. The earlier fixed hand predicts the positive value for both. Mixing the two orientations equally predicts zero.

| Contact | Acute count | Acute Y | Half-width | Obtuse count | Obtuse Y | Half-width |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 homes | 1,465 | 0.16190 | 0.11053 | 1,512 | −0.17437 | 0.10880 |
| 8 to 0 | 1,307 | 0.17439 | 0.11702 | 1,264 | −0.17752 | 0.11899 |
| 4 to 12 | 1,270 | 0.17416 | 0.11871 | 1,221 | −0.17270 | 0.12107 |
| Other pairs on 80 homes | 28,156 | 0.17033 | 0.02522 | 28,075 | −0.17304 | 0.02526 |

All eight intervals exclude zero. Both hands predict the same acute mean. The obtuse results exclude the original hand in every panel. The [planned 192 component intervals](SECTOR_PLAN.md#2b--return-to-the-sender) cover their predictions simultaneously at the specified 95 percent level under the independent draw model. Displayed widths include rounding. The 14,336 complete releases gave 257,830 oblique pairs and 51,418 aligned pairs. All 21,691 returns with a certain axis in the two relevant settings agreed. Every settlement matched the independent implementation, including both collectors. The reply algorithm supplies the orientation. Observing the predicted effect verifies its consequences, leaving its physical origin open.

### What these errors allow

In the common-time model the compensated real fringe is
$$
 C=\mathbb E[\cos(L\tau-\pi/5)]
   =3\big(\cos(\pi/5)\,\mathbb E X + g\sin(\pi/5)\,\mathbb E Y\big)/s .
$$
Use the lower endpoints for $X$ and $gY$ from each simultaneous interval. Both signs give $C>0.447$ at 8 to 0 and $C>0.349$ at 4 to 12. In the pool of other contacts they give $C>0.882$. The fraction at least a quarter cycle away from the target modulo a full turn cannot exceed $1-C$. These are weak bounds at individual contacts. Agreement with the exact prediction does not force a sharp interval distribution at finite resolution.

## Why the clock reading depends on what the reader retains

In the [specified reference](SECTOR_PLAN.md#why-the-first-service-fails), the reader distinguishes oblique inputs before forming its qubit expectation at fixed $p,g$. There are five inputs with average $g p/\sqrt5$. Set $L=\log((3+\sqrt5)/2)$. In the convention $\rho^{it}X\rho^{-it}$ for conjugation of the state matrix $X$, the positive modular parameter for a first turn is

$$
 \tau_o=\pi/(5L)\simeq 0.65285026 \pmod{2\pi/L}.
$$

Now retain the same sign bit but include the aligned member of the hemisphere in the reference preparation. The conditional mean becomes $g(1+\sqrt5)p/6$. The ratio of the two eigenvalues is $2+3/\sqrt5$. Write $L_w=\log(2+3/\sqrt5)$. The very same turn of the oblique inputs gives

$$
 \tau_w=\pi/(5L_w)\simeq 0.52079432 \pmod{2\pi/L_w}.
$$

This is a change of reference in the calculation. No tested preparation was dropped or rescored. The reader can translate by $t_w=(L/L_w)t_o$. Both conjugations then agree on every question. Without conversion the times cannot agree exactly even after adding arbitrary whole cycles. A shared time would require $L_w/L=(1+10k)/(1+10j)$ for integers $j,k$. But the two eigenvalue ratios have quadratic norms $11/5$ and $1$. Raising them to nonzero integer powers cannot make them equal.

This argument also excludes a common unconverted **distribution** of modular times for the two exact unit-contrast turns. A complex number of modulus one has expectation of modulus one only if constant almost surely. Each ideal phase would force support on its own cycle set and those sets are disjoint. This is a result for the exact calibrated model. The observed means carry uncertainty and cannot exclude arbitrarily long aliases.

The readout fixes a relative phase. A rule identifying a reference independently of the timed return, a second instrument and a transit comparison are still needed to turn that phase into a physical duration. The two opposite gaps at one reference have the same magnitude and do not supply two independent frequencies.

## Replay

Set KERNEL as in the [original experiment](../RESULTS.md#replay). The first command checks the earlier service on its original receipts. The next two replay and read the changed service. Keep the two sets separate.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals
python -B -m "$m.sectors"
python -B -m "$m.oriented" "$KERNEL" | diff "$d/rotor/oriented.jsonl" -
python -B -m "$m.oriented"
OPH_REPLAY_KERNEL="$KERNEL" python -B -m pytest -q -W error --confcutdir="$d" "$d"
~~~
