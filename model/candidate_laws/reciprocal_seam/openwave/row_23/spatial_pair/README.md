# How much of a strict pair's charge survives finer resolution?

Each of three pairs of observers measures charge $-e$. A sharp count always finds the charge at one of the two ends of their shared seam. Before that count, a long-wavelength electric comparison sees nearly the full squared strength. A comparison whose voltage often changes sign between neighbours sees much less. **Across four bands the measured fractions are 0.900, 0.649, 0.330 and 0.101.** The measured spread of the charge is half a bond. It predicts this change before the signed electric readings enter the calculation.

A randomly placed sharp charge gives **exactly the same mean electric response and exterior detector hits**. The distinction is measurable. After two other charged sources act, the strict adjoint restores its blank with probability 0.824 to 0.983. If a private pointer remembers which end carries the charge, the return is 0.500. The squared work returned to that same column rolls off with resolution. In the marked comparison its share stays at one half.

This is a **finite composite electric form factor**. The inclusive coupling of a sharp charge stays constant. The comparison tests one possible reading of [OW-23](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127). [M5](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L189) gives a precedent for partial credit for roll-off from a model's own profile. Here the only independently resolved spatial unit is an enrolled bond, the object is a strict pair, and the onset is a band comparison. These qualifications matter when deciding whether this strength is the coupling meant by the row.

[Design and previous work](DESIGN.md) · [Readings](records.json) · [Follow-up design](ELASTIC_DESIGN.md) · [Return readings](elastic.json) · [Scalar proofs](Profile.lean)

Those four ratios refer to the isolated source with degree-centred voltages. The [balanced follow-up](../balanced_power/README.md) keeps the three compensating singles. It finds a reference-independent loss but different half-power bands and one nonmonotone individual response.

## Observers and clocks

Use all three actual strict addresses on the complete 80-owner Level 1 sphere, release 20261203-electric-seams-v1, seed 2026120113. The [replay](acquire.py) uses the [previous calibration](../pair_response/measure.py) and [Collider exporter](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/pair_field/export_pairs.mjs). It checks enrolled opposite slots, services, ranks and strict amplitudes against the sphere and authenticated instrument. Level 1 manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

| Endpoints | Service rank | Seam | Sharp left and right probabilities |
| --- | ---: | ---: | --- |
| 1 and 3 | 36 | 4 | 1/2, 1/2 |
| 10 and 11 | 32 | 19 | 1/2, 1/2 |
| 25 and 66 | 8 | 38 | 1/2, 1/2 |

Prepare the three original strict writes. In units of thirds a double contributes −3. A colour single contributes +1. Compensate each double with three of these singles, first at the lowest unused owner labels, then independently at the highest. Use vacancy elsewhere. Each omitted-source control withholds its compensating triple too. The balanced gradient solves Gauss before the write. The untouched transverse modes have the c5 ground preparation. Each strict word either keeps the charge on the left or moves it right with a +3 seam write. Keep both collar coin values private. The minus sign of the moved amplitude is included in the basis for its word.

Each endpoint counts eleven of its own records after preparation. All six have this reach. Match the field comparisons by [c3](../../../SPEC.md#declared-construction) with continued records for other readers where needed. No intervening contact or source phase is booked. On separate copies ask the 105 signed seam questions, count endpoint charges, compare both other pairs' quadratures and ask the original column to return. A target word can be read last in the sharp comparisons. No selection is made in the untagged ones. The booked replicas, balanced reference, voltage basis, terminal apparatus, c2 chart, c3 counts, c4 local action with $h=1/3$ and $κ=18$, c5 ground and c6 clock are inputs. These are calculated probabilities and implications on the measured geometry. The archive supplies no shots for these commissioned trials.

## An independent size and a spatial comparison

Two independent endpoint draws at distance one when different have half mean square separation $R^2=p(1-p)$, with $p$ the right probability. All three give $R=1/2$. Let $D$ take a vertex voltage to its oriented difference on each seam. Use the nonconstant solutions
$$
D^T D φ_j=λ_j d φ_j, \qquad φ_j^T d φ_j=1
$$
where $d$ counts enrolled neighbours. Voltages use degree-weighted zero mean. The adjacent correlation $2\sum_{ab}φ_j(a)φ_j(b)=1-λ_j=\cos q_j$ calibrates $q$ in radians per bond. This comparison is spatial. A travelling photon's momentum and a continuum length would require further calibration.

The signed source amplitude in units of the measured charge is
$$
M_j = \left(\sum_{c\in C}φ_j(c)-(E_{\rm full}-E_{\rm omitted})^T Dφ_j\right)/3,
$$
with $C$ the compensating triple. The electric update adds curls and $D^T C_{\rm curl}=0$. Thus Gauss fixes this comparison at all eleven records. On the sharp words its two values are $l=φ_j(a)$ and $r=φ_j(b)$. This also holds as an operator on each fixed charge sector because the transverse fluctuations drop out. For the unselected source $M=(1-p)l+pr$. Compare with the inclusive squared strength $I=(1-p)l^2+pr^2$ of the matched sharp charges. [The identity](Profile.lean) $I-M^2=R^2(l-r)^2$ predicts the loss.

For $p=1/2$ and **uniform coverage of all bonds**, summing the two powers over bonds before dividing gives $(1+\cos q)/2=\cos^2(q/2)$. Its half-power point is $qR=π/4$. This is an identity for the comparison geometry. The three measured strict addresses occupy only three bonds. Forecast their actual powers using each pair's measured $p$, addresses and the independently calibrated profiles. The upper two bands are held. No low-band fit is used.

| Model address or power statistic | $q<π/4$ | $π/4$ to $π/2$ | $π/2$ to $3π/4$ | $3π/4$ to $π$ |
| --- | ---: | ---: | ---: | ---: |
| Profiles | 12 | 28 | 25 | 14 |
| 1 and 3 | .898160 | .682660 | .350496 | .066163 |
| 10 and 11 | .873564 | .640319 | .365021 | .043437 |
| 25 and 66 | .930042 | .618249 | .267059 | .216604 |
| Sum of squared means / sum of inclusive powers | .899815 | .649125 | .329911 | .101111 |

The [reader](spatial.py) finds a maximum prediction error below $10^{-12}$ in the ratios. Compensation reversal changes either band sum by less than $1.4×10^{-13}$. Using ordinary zero mean instead changes ratios by up to .00680. Equal-count bands also cross half between the middle bands. The distinction between bands and single modes is essential. Each strict address has 40 upward steps among 78 transitions. Individual modes first dip below half at $qR=0.147$ or $0.204$. The strict sites establish **no universal sharp onset**. Dividing out the predicted composite profile leaves unity in every band to $5.4×10^{-12}$.

## Two other charges read each source

Use the two binary readings $u,v$ of each exterior probe $P$ as $z=(2u-1)+i(2v-1)$. The [independent first-step and single-source readings](../pair_response/readings.json) give $g=2\arg z_P(1)/3$ and $χ=g\sum_{t=0}^{10}E_{A→P}(t)$ for a sharp move of target A. For the static mean and the sharp change, reconstruct seam gradients
$$
S=\sum_j Dφ_j(\sum_{c\in C}φ_j(c)-3M_j)/λ_j,\qquad
J=\sum_j Dφ_j\,3(φ_j(a)-φ_j(b))/λ_j.
$$
Here $M_j$ is the **forecast** from the location counts. In the absent-source reference the probe gives $z_∅$. The field impulse replaces the static displaced gradient by the actual propagating one. The c4 cross term for a probe move gives
$$
z_k=z_∅\exp i\{11g S_P+p(χ-11g J_P)+(k-p)χ\},\qquad z_U=(1-p)z_0+p z_1 .
$$
The static term follows by expanding the local quadratic phase on the two probe histories. The transient follows by linearity of the free step and the [coherent-overlap identity](../pair_response/README.md). The spectator contributes the same trace in both references. The acquisition evolves the coherent histories directly, verifies their signed means against the field recurrence and sums the spectator overlaps.

All twelve comparisons, including both sharp branches, agree within $7.5×10^{-12}$. Either sharp alternative misses the unselected complex contrast by at least .03291. Dropping the upper two bands of the mean profile changes a forecast by up to .07724. Conversely each detector alone recovers $p=(z_U-z_0)/(z_1-z_0)$ to $2.2×10^{-11}$ and the band ratios to $8.2×10^{-12}$ given the known support. A stored target word has precisely the same exterior trace since the final words are orthogonal. This comparison alone establishes no coherence.

## Return after both exterior kicks

The [second experiment](elastic.py) uses the same strict adjoint c1 on the target after both charged sources act. Each joint exterior word has probability 1/4. With no word copied on the target, reading neither exterior move fixes a complex baseline. Each move multiplies it by $\exp(iχ)$ from its measured impulse. The prediction including both moves agrees within $2.1×10^{-12}$. All 24 settings retain their blank and two leakage channels. The smallest unturned blank excess over the privately marked control is .29312. The unselected blank probabilities in table order are .82390, .84220, .96308 and .98259, .90284, .87219 across banks.

Write the two conditional radiation vectors as $v_0,v_1$ with unit norms. The blank probability $b=\|v_0+v_1\|^2/4$ measures $2b-1=\Re\langle v_1,v_0\rangle$. The same signed-work operator has values $l,r$ on those words. Its squared matrix element into the restored column is
$$
B=\|l v_0+r v_1\|^2/4=I/2+(2b-1)(M^2-I/2).
$$
The two remaining channels each contribute $(I-B)/2$. These relations are exact for the equal strict probabilities. They hold after averaging exterior words. The [proof](Profile.lean) checks the scalar reduction. The replay acts on both branches and sums the unread radiation for all three c1 outputs, agreeing with this inference to $5.3×10^{-13}$ per band. The calculation subtracts spectator charges on their own word sectors. No target word is selected and no survival denominator is used.

| Sum of returned work / sum of inclusive work | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: |
| First compensators | .799670 | .608877 | .368502 | .215247 |
| Last compensators | .837797 | .628802 | .358508 | .152605 |
| Private word retained, either bank | .500000 | .500000 | .500000 | .500000 |
| Quarter-turn analyser, first bank | .335921 | .429577 | .556080 | .710924 |
| Quarter-turn analyser, last bank | .502366 | .505954 | .512656 | .459222 |

Only the unturned adjoint tests return to the prepared column. The quarter-turn measures the other quadrature and can reverse the slope. Radiation remains unread. The work strengths are a consequence of the measured operator and the actual blank probabilities. No frequency-selective kick was inserted. The comparison therefore establishes neither full elastic scattering with radiation restored nor a running elementary vertex. A claim of scale-dependent interaction after removing the pair profile would need an additional measurable effect. These readings give none.

### Absolute calibration using both quadratures

The [additional check](calibrated.py) was designed after the preceding returns were known. For each analyser setting $s=0,1$, sum all three work channels into $T_s$, write $D_s=2B_s-T_s$ and use the corresponding ordinary blank count $z_s=2b_s-1$. On a coherent source the identity above gives
$$
X=\frac{D_0+iD_1}{z_0+iz_1}=\sum_{j\text{ in band}} l_j r_j .
$$
Both quadratures rotate together. A common phase convention cancels. Refuse the estimate for an unresolved denominator, which happens in every marked case. Use the independent geometric normalization $T_{\rm geom}=\sum_j(φ_j(a)^2+φ_j(b)^2)/2$. For the strict source $(T_0+\Re X)/(2T_{\rm geom})$ recovers the absolute coherent power.

Across 24 settings and six unselected averages, $|\Im X|<1.8×10^{-12}$. The calibrated power agrees with the geometric forecast within $1.5×10^{-11}$ and changes by less than $3×10^{-16}$ under a common quarter turn of the quadrature axes. Both banks recover .899815, .649125, .329911, .101111. Reducing all three highest-band work channels by 20% as a reader check reduces that power by 20%, even though their returned fraction stays fixed. This removes the choice of phase axis and preserves sensitivity to strength. It reuses the same projected work matrix elements, so it supplies no independent incident wave or evidence for an additional change beyond the composite profile.

## Precision and replay

Probabilities and signed readings use division $10^{-12}$. Even a full division of error per signed reading contributes at most $2×10^{-12}\sqrt{210}/3$ to one work amplitude by Cauchy–Schwarz. Every inclusive band sum exceeds .047. With at most 28 profiles per band and amplitudes at most one, a conservative rounding budget on the ratio is $3×10^{-8}$. The exterior contrast separation exceeds .065. A full division on each probability gives less than $2×10^{-10}$ error in the recovered endpoint probability. These are rounding allowances. They assign no statistical precision to a physical sample or calibration of physical units. The implementation uses floating-point linear algebra and checks Gauss, the impulse recurrence, separated modes and all channel sums.

From the RER root with Python, NumPy, SciPy, NetworkX, Node, the sibling Collider and the project Lean environment, run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair
(cd "$d" && export OPENBLAS_NUM_THREADS=1 && python3 -B acquire.py && python3 -B spatial.py && python3 -B elastic.py && python3 -B calibrated.py && python3 -B -m unittest -v test_spatial)
(cd Lean && lake env lean -DwarningAsError=true -j 1 "../$d/Profile.lean")
~~~

Both acquisitions default to checking the mounted Level 1 manifest. Use `--archive-only` on each without that mount to check the tracked release files and Collider digests. The receipt readers `python3 -B spatial.py`, `python3 -B elastic.py --read-only`, `python3 -B calibrated.py` and the mutation tests run without the Collider or disk. SHA-256 of `records.json` is `4c1a8465c4300e3bd435c470fa4589f96ffadbd0556f77583f6a2f334e9d25fd` and of `elastic.json` is `a90d8503b6f9507455c4407e17d72a5961398f2dde4b870d67104c36079bdc45`. Each stores its design hash and its source receipt hash.
