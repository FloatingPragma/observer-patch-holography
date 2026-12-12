# Does a third pair change the electric interaction?

**Yes, if it undergoes a local echo.** Observer 1 compares its charge reading against observer 25’s phase and quarter-turn hits. Observer 10, on a third strict pair, performs the [commissioned inverse of the strict write](../../../SPEC.md#declared-construction) once, between two free intervals. Nobody sends the first observer’s reading to the other two. With eleven records in each interval, flipping the source word changes the third pair’s probability of carrying the charge transfer by **0.01460466201**. The remote conditional phase is **0.09068293 rad** against a bare prediction of **0.09193479 rad**. Neither selection on the intermediate pair nor a fitted screening parameter enters.

**Does this establish running?** No. At fixed clock duration moving the intervention changes the inferred strength. At fixed intervention time the spatial comparison spans 26 calibrated wave numbers. Once the two measured propagation responses are removed, **one measured induced current predicts all 154 resolved components**. Varying the incident frequency at that same contact gives a signed response whose entire frequency dependence is the eleven-record exposure. During an untouched release every third pair gives the bare conditional phase exactly. The conclusion concerns this class of experiments.

[Original design](DESIGN.md) · [Clock and sign records](readings.json) · [Fixed-duration follow-up](MODES.md) · [Measured modes and field records](modes.json) · [Incoming frequency test](INCIDENT.md) · [Finite algebra](Transfer.lean)

## Which observers compare what?

[OpenWave](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127) scores a coupling varying with scale. Under [issue 783](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) a different physical origin can account for the onset. The [M5 review](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L189) credits an independently identified core onset while leaving the coupling dictionary open. Nothing here selects a charged threshold or a physical size. **Recommendation for this route is Open, expected 🚧.** The separate [colour experiment](../scattering_check/README.md) has a different ambiguity.

Use the complete 80-owner, 105-link Level 1 sphere, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The active links, primary load services and strict words come from the authenticated sphere and the [Collider exporter](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/pair_field/export_pairs.mjs). The probabilities and field expectations are calculated on replicas. The archive contains no such detector shots.

| Index | Reading owner and partner | Slots | Strict service | Stored seam |
| ---: | --- | --- | ---: | ---: |
| 0 | 1 and 3 | 1, 0 | 36 | 4 |
| 1 | 10 and 11 | 1, 1 | 32 | 19 |
| 2 | 25 and 66 | 0, 2 | 8 | 38 |

Use every permutation as A, M, B. Each holds both collar coins privately. The strict column gives the unchanged and moved words with opposite signs and equal probability. A moved word adds three electric thirds to its own outward seam. Use the [pair-field lift](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/pair_field/NOTES.md) with zero initial change, the supplied coherent c1 echo, full c2 chart, c3 comparison calendar, c4 seam-local phase with κ = 18, c5 oscillator ground and c6 continuing clocks. A finite continuation covers 22 local records after preparation. Each free interval counts the participating owners’ own records matched by c3. The local echo is a booked operation at the boundary of the intervals. It has no extra field step. There is no shared random switch. These ideal controls, including the inverse lift at each field value, are explicit assumptions. The primary kernel alone never pulses M again.

A reports unchanged or moved, denoted by $a=0,1$. Both arms have probability 1/2 and can be read last. B measures two binary questions on matched copies, forming $z_a=(2p_a-1)+i(2q_a-1)$. A joint hit with a given A word has probability $p_a/2$ or $q_a/2$. M remains unread. Separate copies count every M outcome, including the restored blank. The apparatus compares $\arg(z_1/z_0)$ to the independently calibrated bare phase $Y$. It never infers a coupling from a difference of visibility alone.

## An actual transferred charge and a held phase

Let $d_i$ be the measured sharp shift on pair $i$. From a single launch of that charge and the signed receiving seam readings $E^{i}_k$ form

$$\chi_{ij}(n)=\eta\sum_{k=0}^{n-1}d_j^\top E^i_k,\qquad \eta=2\Theta_i(1)/9.$$

Each isolated first phase $\Theta_i(1)$ measures the same $\eta=h/\kappa$ on the declared local lift. The general identity is [the pair-field calculation §§2.5–2.8](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/pair_field/NOTES.md#26-local-form-of-the-phase-exact). At $T=t+s$ let $Y=\chi_{AB}(T)$ and $X=\chi_{AM}(t)$. Here are the first assignment’s readings for fixed $s=11$.

| Pre-contact records t | Bare Y | Held phase | Held / bare | Change in moved probability at M |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.069039 | 0.069039 | 1.000000 | 0 |
| 2 | 0.068199 | 0.068186 | 0.999817 | 0.00014605 |
| 3 | 0.070704 | 0.070646 | 0.999190 | 0.00066871 |
| 6 | 0.088923 | 0.088562 | 0.995944 | 0.00420900 |
| 8 | 0.082947 | 0.082343 | 0.992725 | 0.00704228 |
| 11 | 0.091935 | 0.090683 | 0.986383 | 0.01460466 |

In the basis absorbing the singlet minus, the strict image is $\beta=(|0\rangle+|1\rangle)/\sqrt2$. The echo swaps $\beta$ and blank and fixes the orthogonal word. The moved-word projector restricted back through this echo to the two input words is $(I-\sigma_x)/4$. The [acquisition](measure.py) checks this construction against the four strict amplitudes and both private coins. A relative phase before the echo therefore changes a **physical moved-word frequency**, even when all M results are retained. The extra charge crosses the same seam as in the original strict write.

With no echo, M’s charge commutes with free evolution. Tracing its orthogonal final words gives

$$z_a=z_B(T)e^{iaY}\big[1+e^{i\chi_{MB}(T)}\big]/2,$$

where $z_B$ is the isolated pair reading. The bracket is independent of A. Additional independent unread births multiply this expression by further factors independent of A. Wherever the contrast is resolved this gives the bare phase for every duration. A private perfect copy of M’s pre-contact word similarly kills the cross histories, even when the echo runs. Two consecutive echoes restore the original words. All three controls return the bare phase.

For one echo, label the two interfering histories of M before the contact by $m,n$. Tracing M requires a common **output** word, allowing distinct input words. The field of A is a common displacement on each history. In the overlap its relative phase is $Y+(n-m)X$ for moved A. This follows by summing the signed one-source phase along each history. B differs by one word over T steps. M differs only over t steps. All quadratic terms in A alone cancel. A local phase turn $\delta$ immediately before the echo adds $(n-m)\delta$ to the same overlap. Hence

$$z_a(\delta)=e^{iaY}[C+P\cos(\delta+aX)+Q\sin(\delta+aX)].$$

The unchanged A arm gives $C$ from the mean of the two opposite quarter turns, $Q$ from their half difference and $P=z_0(0)-C$. No B reading with moved A enters the forecast. The [reader](read.py) predicts every held complex contrast at the 132 settings to within $2.5\times10^{-12}$. The weakest contrast exceeds 0.946. The largest conditional phase is below 0.178 rad. These are numerical comparisons of calculated probabilities at division $10^{-12}$. Allowing one division of error per probability moves z by less than $3\times10^{-12}$ and the first phase by less than $7\times10^{-12}$. With at most 22 calibrated field readings of magnitude at most 4, the propagated uncertainty in either pulse turn is below $5\times10^{-10}$. This does not represent a detector shot budget.

A disconnected A on the same appointment list, independent of the B and M preparations, cannot change their probabilities. Even an independent classical relay matching M’s two measured moved frequencies $p_0^M,p_1^M$ would multiply $z_0 e^{iY}$ by $(1+p_1^M L)/(1+p_0^M L)$, with $L=e^{i\chi_{MB}(s)}-1$. Its departure from the held complex reading exceeds $10^{-8}$ on 110 settings and reaches $2.20\times10^{-5}$ at 11+11 in the first assignment. This excludes the independent relay. A controller supplied with A’s result and a programmed response has more information.

## Forecast using isolated pulses alone

The [second calculation](read.py) requires no three-site phase calibration. It uses only the one-source readings, the isolated first phase and the matched free wave calibration below. If $r_j$ is a measured unit seam profile and $\phi_j$ its phase advance, form

$$G_{ik}(n)=\sum_j\frac{\eta (d_i^\top r_j)(d_k^\top r_j)}{2\sin\phi_j}(1-\cos n\phi_j),\quad
z_i(n)=\exp[-G_{ii}(n)+i\chi_{ii}(n)/2].$$

The oscillator displacement of a sharp transfer is proportional to $d_i^\top r_j$ times a common complex phase. The product of two such displacements gives the displayed weight by $h\Omega_j=\sin\phi_j$. Write $H=\chi_{MB}(T)-\chi_{MB}(s)$, $U=\chi_{MB}(t)$, $R=G_{MB}(T)+G_{MB}(t)-G_{MB}(s)$ and $D=z_M(t)\exp[i(aX+U/2)]$. Then

$$p_a^M=(1-\cos(U/2)\operatorname{Re}D)/4,$$

$$z_a=e^{i(aY+H/2)}z_B(T)
\left[\cos(H/2)+\frac{L}{4}\left(\cos(H/2)-\cosh(R)\operatorname{Re}D+i\sinh(R)\operatorname{Im}D\right)\right].$$

To see the cross term, write $\eta_i(n)=(e^{-in\phi}-1)\alpha_i$ mode by mode for the residual displacement after undoing the birth. The difference of the histories at the detector is $\eta_B(T)+(n-m)e^{-is\phi}\eta_M(t)$, where $n,m$ now denote input bits. Half its squared norm gives $G_{BB}(T)+(n-m)^2G_{MM}(t)+(n-m)R$. The overlap phase from the initial M word is $(n+m)H/2+(n-m)U/2$ in addition to the isolated and A phases. This comes from the two cross terms of a Weyl translation, the B phase due to an M pulse ending at t and the M phase due to B over its first t records. The common M output contributes 1 or $1+L$. Summing with the projected echo matrix $(I-\sigma_x)/4$ gives the two formulas. They agree with the separately propagated histories within $2.4\times10^{-11}$ for B and $4.4\times10^{-12}$ for M. The source preserves its full quantum correlation with the field in this comparison.

## Which scale does this measure?

An equal-duration control resolves the problem with the temporal interpretation. Keep $T=12$. Using $t=1,s=11$ gives a ratio of 1. Using $t=s=6$ gives **0.9982264**. The same clock resolution permits both readings. A single contact time changes the physical preparation.

For the [spatial test](modes.py), freeze the 11+11 intervention. On separate copies survey every free transverse line and form the spatial wave number $k=\|A_F^{-1/2}C^\top r\|/\|r\|$ on its signed profile. The chart and its area units are supplied. The independently recorded amplitudes $y_0,y_1,y_2$ give $\cos\phi=(y_0+y_2)/(2y_1)$. All 26 comparisons give $k=2\sin(\phi/2)/h$ within $10^{-8}$, spanning **1.09190121 to 2.89955932** in lattice units. No identification with a physical momentum in GeV is assumed.

On all 105 seams measure the signed mean for both A words with B and M unread. The acquisition computes those means directly between coherent final histories. For each calibrated detector profile let $u,v$ be its projected means at moved and unchanged A, and $F_A,F_M$ its calibrated responses to one isolated transfer at A or M of ages 22 and 11. In the first assignment $(u-v)/F_A$ ranges from 0.276626 to 1.306704. But the same pair predicts every one of these numbers.

The echo shifts only its own seam by $d_M$ times the change of the moved projector and leaves magnetic flux untouched. This is the operator identity obtained by undoing the input displacement, acting on the strict words and applying the output displacement. The subsequent evolution of the mean is linear. The common pre-contact probability 1/2 cancels, so

$$u-v=F_A+(p_1^M-p_0^M)F_M.$$

The same identity holds on any linear projection including a longitudinal one. The [standalone signed reader](read.py) finds $(u-v-F_A)/F_M$ within $1.82\times10^{-8}$ of the independently counted M difference for all 154 resolved bands. Two of 156 have at least one bare reading below the 0.001 floor. Rounding signed seam readings to $10^{-10}$ and projecting on a unit profile gives error below $6\times10^{-10}$ per reading by Cauchy–Schwarz. Allowing the four such errors and the floor gives less than $4\times10^{-6}$ on the ratio. The reported residual is a direct numerical check. The exact identity explains the result regardless of the matched profile.

Thus the phase meter resolves the extra effect of the coherent contact, and the field meter identifies the emitted charge. A physical running interaction would still require an independently selected scale dependence after the source and detector responses have been accounted for. Neither these data nor this finite exclusion decides another release with responding matter.

## Reproduction

Use the RER root, sibling Collider at `c8c80afcab1a87d49903cde87551c23c98fd5aa2`, Node, NumPy and SciPy. The first command checks the mounted Level 1 manifest. Use `--manifest PATH` for another mount or `--archive-only` for the checked-in run with its previously authenticated digest.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_23/pair_response
OPENBLAS_NUM_THREADS=1 python3 -B "$p/measure.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$p/modes.py"
python3 -B "$p/read.py"
(cd Lean && lake env lean -j 1 "../$p/Transfer.lean")
~~~

The detector-only reader also resolves a planted phase and rejects a corrupted impulse. Lean checks the three-setting algebra, marked limit, equal-time contradiction and one-current reduction. The optical lift and coherent-state calculation above remain mathematical assumptions and derivations outside that algebra.
