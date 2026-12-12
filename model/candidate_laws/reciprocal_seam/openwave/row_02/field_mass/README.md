# Does a released field excitation have a rest mass?

**Compare the change at one receiver with the simultaneous differences its neighbours report.** A pulse can oscillate at a fixed place because it curves across the surrounding region. When neighbouring readings agree, that explanation predicts zero local second difference. A reproducible remainder proportional to the central reading measures a mass term in the calibrated wave equation. The experiment must account for every side through which the signal can enter.

The Level 202 electric pulse gave **zero common mass term** in three comparisons. The same instrument recovered a planted positive term. On a narrow guide a positive rest frequency of **0.679674 radians per local record** was real for motion along the guide. Four exposed sides accounted for the entire gap. The comparison concerns the wave after release. The mass of any matter that excited it is a different measurement.

[Design and prior knowledge](DESIGN.md) · [Collider journal](https://ldc.floatingpragma.ai/journal.html#field-rest-gap) · [Finite proofs](FieldMass.lean) · [Observer records](interior.json)

## A direct measurement away from the edge

On the radius-24 camera of level202-r7904, observers 1557804352, 1557804355, 1557804354, 1557806465, 1557806467 and 1557806464 report the signed electric readings around their circuit. Both ends of each seam report their readings with opposite signs. The program derives both signs from one shared record. Their agreement checks orientation and integrity. The sum in the listed order is $u$. Six surrounding circuits do the same in consistent orientation. All 30 pairs, both gateway slots and the seven signed paths appear in [the receipt](interior.json). Observer 1557804352 can combine the reports labelled with the same local appointment. Comparison by equal record count after release is the [declared c3 and c6 calendar](../../../SPEC.md#declared-construction). It supplies no universal time.

Let $L=6u-\sum_j u_j$ measure spatial variation and $D=2u_n-u_{n-1}-u_{n+1}$ the change in slope over three records. Use the source-free linear family

$$D=aL+\mu u.$$

Here $a$ sets propagation per appointment, and $\mu$ is the **squared** rest-frequency parameter in the finite difference equation. Use matched copies on the same calibrated channel. Two preparations with different proportions of spatial variation give

$$\mu=\frac{D_1 L_2-D_2 L_1}{u_1 L_2-u_2 L_1},\qquad
a=\frac{u_1 D_2-u_2 D_1}{u_1 L_2-u_2 L_1}.$$

The subscripts in this equation label preparations. Refuse an unresolved determinant. When the first preparation has $u\ne0$ and all six neighbours agree with it, $\mu=D/u$ independently of $a$. Even directional couplings multiplying individual neighbour differences cancel at that appointment. [Lean proofs of the inversion, flat comparison and temporal symbol](FieldMass.lean#L177)

| Commissioned pulse | Central readings at 0, 1, 2 | Six neighbouring readings at 1 | $L$ | $D$ |
| --- | --- | --- | ---: | ---: |
| Flat near the centre | 0, 6, 12 | 6 each | 0 | 0 |
| Propagation calibration | 0, 0, 2/3 | 1 each | −6 | −2/3 |
| Curved challenge | 0, 2, 22/9 | −1/3 each | 14 | 14/9 |

The first two give $\mu=0$ and $a=1/9$. The curved pulse alone would give $D/u=7/9$. Its measured spatial variation predicts the entire change. The centre and neighbours agree at one instant only. Flatness over this region suffices for the local equation even though the pulse contains different spatial frequencies.

The [Collider acquisition](interior.mjs) uses every enrolled hexagon in this opening. It starts with zero electric increment and sets magnetic amplitudes on the central and six surrounding faces to (10,7), (1,1) and (1,0), with opposite and blank controls. The amplitude choices prepare the comparisons. Each subsequent update executes the [unchanged field step](https://github.com/muellerberndt/large-defect-collider/blob/2010ee87c2305a76bde70b7d90f6e6f3bf55a7bd/docs/LSS/electric-field.js). Only the outward and reciprocal electric records enter the [decoder](interior.py). All 33 comparisons outside the two calibration readings agree through appointment 8, including the blank and reversal. Changing the step to 1/4 gives $a=1/16$ and the same zero term. This control distinguishes the propagation coefficient.

For a positive test, the independent scalar calculation changes the local restoring term to $1/9$, keeping the contacts and initial pulse. The flat return changes from 12 to **34/3**. The reader recovers $1/9$ and predicts all 33 other comparisons. The alternative is a planted wave law. Its signals and controls test sensitivity. The zero on the original law follows from the declared free step.

## Why the detector measures a rest term

Write $C$ for signed contact incidence around a face and $K=C^\mathsf{T}C$. On the enrolled hexagons of these apertures the [two registered updates](../../../SPEC.md#electric-seams) give $E^+-E=hCB^+$ and $B^+-B=-hC^\mathsf{T}E$. Eliminate $B$ and take the measured circulation $u=C^\mathsf{T}E$. Its second difference is $h^2Ku$. Consistent face orientations give diagonal 6 and −1 across each shared side. The scalar cross-check in [interior.py](interior.py) independently enumerates the hexagons from the gateway records and evolves a scalar $p$ with $p_0=0$, $p_1=hB_0$ and $p^+=(2-\mu)p-p^- -h^2 Kp$. At $\mu=0$, $E=Cp$ follows by induction on these zero-electric launches. At any $\mu$, $K$ commutes with this update, so the same equation holds for $u=Kp$. Both signs of every reported electric value agree with the Collider at $\mu=0$.

For a mode of the measured spatial comparison with $L=\lambda u$ and phase advance $\theta$, the finite implication is

$$2-2\cos\theta=4\sin^2(\theta/2)=a\lambda+\mu.$$

At zero spatial phase the principal rest frequency is $\theta_0=2\arcsin(\sqrt{\mu}/2)$ for $0\leq\mu\leq4$. A positive frequency inferred in this way is a rest **gap of the specified channel**. A spatially constant mode need not be preparable on a finite opening. The interior estimate measures the coefficient, even in that case. Circulation is blind to gradients and can erase the exact uniform mode. The test obtains the common coefficient from contrasts. It cannot detect a term that acts only on a mode missing from all seven circuits. A uniform external restoring force can also mimic a mass in this detector.

If the gap is the one-excitation energy above the calibrated vacuum, the action per radian is $\hbar_{\rm eff}$, the local appointment lasts $\Delta\tau$ and a common physical speed $c$ applies, then $m=\hbar_{\rm eff}\theta_0/(c^2\Delta\tau)$. Resolving frequency aliases and establishing those premises are essential for that conversion. The angular number and the chord $2\sin(\theta_0/2)$ differ at finite spacing. This experiment supplies no mass in kilograms or eV. The effective branch, frequency-to-energy comparison and invariant mass of a tagged body require their own evidence. [Particle paper](../../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L675) · [Recoil identity](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean#L34)

## A smaller detector with a fourth listener

Three mutually adjacent faces form a ring in the radius-24 camera. Widening to 26 adds a side path at the middle one. On fresh replicas a circulation of +3 electric thirds around the first face launches a pulse. Reversing it reverses every reading, and omitting it gives zero. Each listener reports the signed **increment** at an exposed seam. The free step gives $x=hB$ there. Each side below names its two reporting observers.

| Increment | Oriented pair | Role |
| --- | --- | --- |
| $L$ | 1557806101 → 1557806109 | Launch face |
| $M$ | 1557806128 → 1557806131 | Face adjoining the side path |
| $R$ | 1557806105 → 1557806107 | Third face |
| $H$ | 1557804600 → 1557804552 | Extra face on the wider opening |

For $d$ neighbours assume the local diagonal $z_d=2-da-(6-d)b-\mu$ and $x^+=z_d x-x^-+a\sum_j x_j$. Here $b$ measures the effect of each exposed side. On a regular two-neighbour channel only $g=\mu+4b$ is identifiable. The [finite ambiguity proof](FieldMass.lean#L14) shows why arbitrarily many readings on that channel cannot separate the two.

1. In a separate pulse, a neighbouring increment of 1/27 follows the first increment of 1/3 at the launcher. Their ratio gives $a=1/9$. There was no initial signal at the neighbouring taps.
2. Put $T=L-R$ and $S=L+M+R$. The shared middle contribution cancels from $T$. Its first two readings −7/3 and −77/27 give $g=2-T_2/T_1-3a=4/9$. The narrow ring sum isolates the zero longitudinal phase. Its independently evaluated ratio gives $2-S_2/S_1=4/9$ from −4/3 and −56/27. Both projections use the same launch.
3. On the wide chart infer $a$ and $g$ afresh. The observations must satisfy $S^+=(2-g)S-S^-+(b-a)M+aH$. At appointment one, $M=1/3$, $H=0$. The second sum fixes $b=1/9$ and hence $\mu=0$. The third sum misses the closed-ring prediction by $+1/243$, exactly $aH_2$. Including the fourth listener predicts all ten sums at appointments 3 through 12 on each opening using the preceding readings.
4. On a comparison law with $\mu=1/9$ and $b=1/12$, every narrow response after the same first increment ties. The second wide sum is −25/12 instead of −56/27. The difference of −1/108 identifies the planted term. [Six-face control](test_field_mass.py) · [Both guide receipts](guide.json) · [Sum and difference proofs](FieldMass.lean#L121)

## A check using only two archived pairs

On level202-r3000 the two exposed seams are 1597173408 → 1597173411 and 1597173328 → 1597173456. Set $N=-\Delta E$ at the first and $F=+\Delta E$ at the second to align their faces. The chart fixes the signs. Faces 0, 24, 25 and 26 open with zero magnetic reading and zero electric circulation. Their only input from the rest of this aperture is face 6, observed as $N$. The station at face 0 reads $F$. No inference requires knowing how the input was generated.

The first arrivals give $a=F_3/N_2$ and $z_3=(F_4-aN_3)/F_3$. Faces 24 and 26 first respond equally, but have three and two neighbours respectively. The first return that distinguishes them gives

$$z_2=\frac{F_6+F_4-z_3F_5-aN_5-2a^2 F_4}{a^2F_3}-z_3-2a,\quad
b=a+z_3-z_2,\quad \mu=2-3a-3b-z_3.$$

The [two-path proof](FieldMass.lean#L38) gives the intervening fifth reading and the unique inverse. The [archived prefix](ticks.ndjson) yields $N_2=1/27$, $F_3=1/243$, $z_2=z_3=4/3$ and $a=b=1/9$, $\mu=0$. Using only the incoming near trace after calibration, the [independent check](audit.py) reproduces **2,994 of 2,994** subsequent far increments with no far readings fed back. It checks both signs of all **6,002 pairs**. This is conditional prediction given the near input. The archive uses field appointments separate from journal versions. No physical time conversion enters the comparison.

## Resolution and limits

All stored electric records are exact rationals. The following sensitivity study allows an absolute error of $10^{-6}$ in each individual electric reading in units of $e/3$. Each six-term sum carries at most six times the single-reading error. The spatial and temporal differences carry at most 72 and 24 times that error. The reader propagates those bounds through the determinant with rational interval arithmetic. These are conservative deterministic enclosures assuming the calibrated recurrence and timing. They are neither sampling intervals nor a bound on changes of the physical model.

| Electric pulse protocol | Enclosure for the common squared parameter |
| --- | ---: |
| Interior, two pulses | −0.0000053335 to +0.0000053335 |
| Four listeners, wider camera | −0.0006181029 to +0.0006180948 |
| Two archived pairs, early echo | −9.0512183389 to +9.0545390754 |
| Interior, planted 1/9 | 0.1111030001 to 0.1111192225 |

Prefer the interior comparison when the six neighbours are accessible. Use the four listeners when space is limited. The early echo needs exact or much finer readings. With every earlier increment fixed, a change of $1/531441$ in $F_6$ changes the inferred parameter by $1/9$. [Sensitivity proof](FieldMass.lean#L111) · [Intervals, failed controls and alternative laws](readings.json)

Require the same signal and calibration throughout, local source-free evolution, all relevant spatial channels, and nonzero resolved contrasts. Unknown incoming signals can mimic a mass. A failed later prediction rejects the chosen description of those records. A positive lower bound counts as a detected term only after the controls pass. Preserve an interval crossing zero as unresolved. The named field step itself enforces zero common term. The identification concerns what the listeners can distinguish on this construction. Neither the material source, the electron identity test nor free matter dispersion follows from it. [OpenWave scope and standing](DESIGN.md)

## Replay

From the RER root with Python 3.12+, Node and the sibling Collider checkout at [2010ee8](https://github.com/muellerberndt/large-defect-collider/blob/2010ee87c2305a76bde70b7d90f6e6f3bf55a7bd/science/sphere_field/guide-gap.mjs) or the identical bound scripts, run

```sh
m=model/candidate_laws/reciprocal_seam/openwave/row_02/field_mass
python3 -B "$m/interior.py"
node "$m/interior.mjs" ../large-defect-collider
node ../large-defect-collider/science/sphere_field/guide-gap.mjs "$PWD"
python3 -B "$m/measure.py"
python3 -B "$m/measure.py" --guide "$m/guide.json"
python3 -B "$m/audit.py"
python3 -B -m pytest -q "$m"
(cd Lean && lake env lean "../$m/FieldMass.lean")
```

For fresh records on the same wiring, `interior.py --input pulses.json --error 1/1000000` expects the list of `records` arrays from at least three launches in [interior.json](interior.json). It uses the first two for calibration. Each appointment supplies a number `n` and 30 oriented `out` and `peer` values, in the order of `taps`. Use integer or rational strings. The reader uses no launcher settings. The saved `signal` summaries are for inspection. The two-pair reader accepts `measure.py --input ticks.ndjson` for short traces. The replay commands preserve the saved evidence. Creation with `--save` refuses an existing file.

For the complete archive, give `audit.py --archive` the [level202-r3000 directory](../../../RUNS.md#local-data-and-collider) containing its [run manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json) and `face-field` subdirectory with [manifest](manifest.json) and unabridged [records](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/face-field/ticks.ndjson). The provided 13-line extract supports six subsequent far checks offline. The [forward archive verifier](../../../cloud/verify_face_history.py) instead evolves every seam from its initial values with the declared coefficients. The two calculations share the data and no producer code.

Both runs use `20261203-electric-seams-v1` and seed 2026120202. Run manifest SHA-256 values are `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` for the archived traces and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` for the [radius-7,904 wiring](../../../runs/level202-r7904/manifest.json). The [camera](../../row_04/phase-aperture.json) and [halo](../../row_04/persistence-halo.json) supply enrollment. All guide and interior readings are commissioned Collider records on that wiring. No result is transferred between the two runs.
