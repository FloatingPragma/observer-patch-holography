# Can receivers restore a charge label and test its phase?

After 36 free comparisons, the two [registered readers](../../row_11/echo/registration/README.md) recover the same cycle label with probability 0.150598 for a wait at the source and 0.185798 for a wait at the receiver. **Two additional quadrature records and a phase correction raise those probabilities to 0.999843 and 0.999810.** A separate comparison of neighbouring labels gives zero relative phase with or without the correction. A phase applied to just one label changes this second reading without changing retention.

These are predictions on coherent replicas. The additional apparatus restores the labels. Passive stability, physical spin and a mass ordering of electrons, muons and taus do not follow.

[Calculation and simulated counts](tag_recovery.py) · [Independent checks](test_tag_recovery.py) · [Passive comparison](LABEL_CLOCK.md) · [Delivery work](LABEL_RECOIL.md)

## Which records do the owners exchange?

Use Level 202 footprint 79044096602096 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Pair offsets 1365534112, 1365534656 and 1365534032 with 1365534480, 1365534560 and 1365534160 respectively. Preserve all six electric translations of the negative single, the compensating references, and the two faces 4096602096 and 4096602337. Each trial starts with a uniform choice of one source position. Keep the first detector output, deliver, and record the second detector output. Wait before or after delivery on separate preparations, with $n$ equal counts of the owners' own committed field comparisons. No observer reads the occupied position during the wait.

Use the [same two-mode opening](PATH_CLOCK.md) and booked delivery as the passive comparison. The field meter acts in the matched frame. This requires coherent control that identifies the translated residual space for each word, measures there, and restores the word convention without copying the holder. It also requires a phase reference for each mode and controlled phase plates at the holders. These operations are supplied. Sharp electric receipts in the Collider archive cannot be converted into these quadrature records.

## Why the two readings suffice

For word $j$ use the offset $G_j$, real mode displacements $a_{jm}$ and angles $\theta_m$ of the [passive calculation](label_clock.py). Put $t_m=e^{-in\theta_m}$, $b_{jm}=a_{jm}|t_m-1|$ and
$$
\phi_j=-nhG_j+\sum_m a_{jm}^2\operatorname{Im}t_m,\qquad h=1/3 .
$$
Relative to the opening, each mode has coherent amplitude $a_{jm}(t_m-1)$. Its phase-space direction up to sign depends only on the mode and delay. Rotate the meter so this amplitude reads $i b_{jm}$. A vanishing displacement needs no rotation. In this frame the displacement is $\exp(i b_{jm}X_m)$ where $X_m$ is the sum of the annihilation and creation operators in the rotated mode. The opening gives independent standard normals for the two commuting $X_m$. For the observed pair $x$ the amplitude on each word acquires the factor
$$
\exp(i\phi_j+i b_j\cdot x)
$$
times the same vacuum wave function. The quadrature law therefore reveals no position, even for an input entangled with another observer. Integrating the relative phases gives the entire passive overlap matrix. Applying the conjugate factor at each holder restores any six-word input at exact resolution.

The finite detector covers $[-6,6]$ in bins of width $1/8$ with two further tail outcomes. Use the bin midpoint $c(x)$ or the nearer endpoint for a tail. Both tails count. After correction coherence $ij$ is multiplied by
$$
\prod_m \mathbb E\exp\!\left(i(b_{im}-b_{jm})[X_m-c(X_m)]\right).
$$
The calculation integrates over all $98^2$ bin pairs by independence. For each trial inside the range the spread of residual phases is at most $s/16$, with $s=\sum_m(\max_j b_{jm}-\min_j b_{jm})$. The return amplitude against any original joint pure input is a convex combination of the phase factors. After centring the phase arc its real part is at least $\cos(s/32)$ for the quoted delays. Thus the loss of squared overlap, allowing any reference and counting every tail as lost for this bound, is at most $(s/32)^2+4\Pr(X_1>6)$. This gives 0.003467 at four counts and 0.002221 at 36. It assumes the specified meter axes, phases and opening.

| Wait and treatment | Same tag at 4 counts | Same tag at 36 counts |
| --- | ---: | ---: |
| Source, passive | 0.813480 | 0.150598 |
| Source, finite correction | 0.999748 | 0.999843 |
| Source, double central electric cost | 0.976504 | 0.094293 |
| Receiver, passive | 0.817518 | 0.185798 |
| Receiver, finite correction | 0.999735 | 0.999810 |
| Receiver, double central electric cost | 0.982201 | 0.165612 |

The changed law doubles the longitudinal energy on every word. It preserves the contacts, symmetry, charge and oscillator updates. Keep the original correction. The extra phase $-nhG_j$ survives it. Copying the position to an unread register instead leaves retention $1/3$ at either station, despite the correction.

### What can the words alone retain?

Trace out the two modes before recovery and permit no other copy of the input. The passive channel multiplies coherences by a Gram matrix $K$. At every positive integer delay the six displacements are distinct. Their two multipliers have sums with their inverses $13/9$ and $11/9$, excluding roots of unity by integrality. The six pairs $a_j$ are distinct. Any finite set of distinct coherent states is independent here. Choose a linear combination of modes for which the six projected amplitudes differ. The overlaps with the first six number levels of that mode and vacuum on the other form a Vandermonde matrix up to nonzero row and column factors.

Hence $\delta=\lambda_{\min}(K)>0$, also on either three-word restriction. Subtracting $\delta I$ leaves a positive matrix with diagonal $1-\delta$. The word channel is a mixture of complete position dephasing with weight $\delta$ and another channel with weight $1-\delta$. The first branch destroys entanglement with a reference. Any deterministic encoding and decoding of a qubit through these words therefore has Bell overlap at most $1-\delta/2$, since a separable output has overlap at most $1/2$. For the three source words at four counts this ceiling is 0.982298, and for the three receiving words 0.986265, rounded up. This concerns an arbitrary unknown qubit. A known classical position survives perfectly.

## Can the correction hide a label energy difference?

For cycle states $v_{jk}=\exp(-2\pi i jk/3)/\sqrt3$ the position phase plate $Z_{jj}=\exp(-2\pi i j/3)$ sends $k$ to $k+1$ cyclically. In one arm of a balanced interferometer apply $Z$ after the first detector and undo it before the last. The booked delivery intertwines the two plates. Both arms share the same wait and meter. Count the sign at phases $0,-\pi/2$ on fresh trials, retaining both detector ports.

Every word-diagonal conditional operation commutes with the plate. Thus the two arms coincide for the passive wait, for each correction outcome, for the changed electric rule and for the unread position copy. Their relative signal is $1+0i$ even when the labels mix. Retention and the phase test answer separate questions.

Insert a comparison operation with phases $\gamma_k$ on the cycle states just inside the two arms, before the word-diagonal channel. For input label $k$ the shifted arm acquires the relative factor $z_k=\exp(i(\gamma_{k+1}-\gamma_k))$. Summing over the output ports gives the two signed means $\Re z_k,\Im z_k$. No correction uses $\gamma_k$. Setting $\gamma=(\pi/6,0,0)$ gives $(-\pi/6,0,\pi/6)$ for the three relative angles. This tests a separable input phase. A general label Hamiltonian acting during the field interaction need not factor this way. For such an operation the interferometer measures the arm overlap. Even a perfect common rest phase is invisible on these two arms.

### Does any other operation give perfect brightness?

There is a converse even for operations that mix positions. Take any common isometry $V$ from the three input words to the same three output positions and an arbitrary reference. All meter and unread outcomes can be kept in the reference. Write $V_{ij}$ for the reference vector at output $i$ from input $j$. Sum over both detector ports at each station. The input after the first detector with its output unread is $I/3$. With the same instrument in both arms the probability of the dark sign on the real axis is
$$
p_-=\frac1{12}\sum_{ij}|1-e^{2\pi i(i-j)/3}|^2\|V_{ij}\|^2
=\frac34\,p_{\rm move},\qquad
p_{\rm move}=\frac13\sum_{i\ne j}\|V_{ij}\|^2 .
$$
Thus perfect brightness forces every position to return, including on preparations entangled with another observer. This tests the final position. A closed excursion during the wait is invisible. The three-word range, the matched arm controls and the absence of an extra path marker matter for the inference. The phase plate on label zero gives $p_{\rm move}=2(2-\sqrt3)/9$.

### Counts and resolution

Use the [bypass calibration](../../row_11/echo/registration/README.md) at both stations. A first port of the uniformly randomized preparation gives a label mixture. If $P$ has the three ordered pilot responses as rows, the vector of signed first-port frequencies is $P^T \Re z/3$ or $P^T \Im z/3$. Invert each sum using the first pilot. Estimate retention separately from every sign-summed port table using both pilots.

The replay uses seed 79044096602099 and $2^{26}$ simulated trials per setting. The two bin indices are integrated out before drawing the port and sign triples. The output includes the full one-mode bin law, pilot and joint counts. For six pilot frequencies and four bounded scores per axis on 20 panels, take $\epsilon=\sqrt{\log(332/0.009)/(2\cdot2^{26})}+10^{-10}$. Hoeffding and a union bound give failure probability at most 0.009. Verify pilot order by gaps exceeding $2\epsilon$. Condition on the estimated pilots. For three outcomes, entry errors at most $\epsilon$ imply variation distance at most $\epsilon$. Allow one such error per pilot used and one for the independent sample, multiplied by the score range. The phase radius is the arcsine of the Euclidean quadrature radius divided by the measured modulus when the disk excludes zero.

Use one-sided exact binomial upper bounds on the 20 dark probabilities at failure probability $0.001/20$ each. The combined sampling coverage is at least 99%. All panels without the label plate give zero real-axis dark counts, so the movement upper bound is $\frac43[1-(0.001/20)^{1/2^{26}}]<2\cdot10^{-7}$. All phase radii are below 0.00504 radians in the seeded panels. A phase interval excluding zero under the stated wait and common meter would contradict the diagonal comparison. A retention interval missing the tabulated prediction tests the aperture and detector jointly. The simulation tests the calculation and sampler. It supplies neither calibrated laboratory energy nor evidence of free persistence.

```sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.tag_recovery"
python -B -W error -m unittest "$pkg.test_tag_recovery"
```
