# Can P and W recover coherence between the nine destinations?

[Spacetime paper, Proposition N.111](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=305) · [Exterior reconstruction](outer_echo.md)

**Yes, with coherent controls at the final readout.** After both electric signs are written, reverse just the exchange operations. The probability of return to P is **.966950**. Random terminal phase flips reduce it to **.286998**, preserving the charge probabilities at every site before recombination. The pair comparisons rule out even a mixture whose components each use eight of the nine alternatives, allowing the missing site to vary.

[Earlier position and sign table](light_table.json) · [Release and comparison](light_motion.md) · [New counts](light_coherence_signs.json) · [Reader and independent calculation](light_coherence.py) · [Results](light_coherence.json) · [Tests](test_light_coherence.py) · [Finite identities](LightCoherence.lean)

## 2a · What is measured

Start with the [five-visit experiment](light_motion.md). Use release `20261203-electric-seams-v1`, Level 202, run `level202-r3000`, seed 2026120202. The manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The Collider generator reads that manifest and the [six traced rings](phase_chart.json). The [earlier trials](light_blind.json) have SHA-256 `9fc8d0f4b36b292b01636e28ac1ccd44d3a717cea39379e32a8de944f7c43f08`. These are simulated follow-ups, separate from the catalogue event at r13952.

P (1549354416) and W (1549354392) compare the source answer, the two electric signs and the final recipient of the charge. Use the earlier balancing stocks, the [split action](../../openwave/joint_field/ACTION.md), a single mobile positive colour starting at P, and the same five matched continuing writes on their clocks. The matched intervals use the [earlier clock calibration](joint_passage.md). The measurement only needs their correspondence. The exchange groups are PK, PV, PW with VX, WZ with XT and VH, then WY. Record the strict lottery at 1549365844 and 1549365876 just after the second visit. Retain the zero and +3 changes, misses included. Neither a location nor a colour mark is recorded during the release. Use a fixed positive-colour input. Exchange and electric evolution act alike on all three positive colours.

The [forward calculation](light_check.py) gives zero source difference on all eight moving contacts at the start of the final three exchanges. Thus that change acts as a common electric displacement on both interfering amplitudes. At the end its changes on WZ and XT are $1/729$ and $7/2916$. The receiver convention for this experiment is W to Z and X to T. The same source phase common to both arms drops out.

### First record the two electric signs

The previous probabilities do not fix the disturbance from reading the signs. For this follow-up specify the sign operation at each contact,
$$
 B_\sigma(E)=(1+\sigma\eta e^{iE/8})/2,\qquad \sigma=\pm1.
$$
This can be made by a coherent reference arm and an electric phase arm with a balanced output. Use $\eta=1$ for cosine, $\eta=-i$ for sine. Each pair obeys $\sum_\sigma B_\sigma^\dagger B_\sigma=I$. Its two probabilities are the ones of the earlier survey. The two electric reports commute. Use different copies for the two cohorts. For each cohort let $b$ name one of the eight combinations of source answer and sign pair. Keep the frequencies unconditioned.

The charge translates the electric reading on WZ by $-1$ at Z and on XT by $-1$ at T relative to the P sector. Apply both sign operations **before** delivery. Reading them after delivery without those offsets changes the experiment. The [tests](test_light_coherence.py) also exhibit a change of the sign phases that preserves their probabilities while changing an interference term.

### Bring any two alternatives to adjacent ports

Use the full labelled swap of the [split prescription](../../openwave/joint_field/ACTION.md) with no extra sector phase. In common circulation coordinates write the electric field at site $i$ as $E+J_i$, where $J_P=0$ and $J_i$ is the signed flux translation along the unique tree route from P. A hop $i\to j$ adds $J_j-J_i$ and fixes the magnetic variable. A vacancy pair contributes zero. The generator checks the action on every input label and flux. Thus alternate deliveries to the same output have the same direct electric offset there. The branch-dependent circulation produced during the release remains in the comparison.

Choose two sites $i,j$. Interchange $i$ and P by walking the unique route and walking back except for the last crossed edge. Interchange the resulting location of $j$ and W in the same way. These are fixed permutations for all inputs, with no site query. Use the colour eigenray of the positive projector of W port 1. The booked pulse there gives phase $e^{i\beta}$ when W is occupied. Mix P and W by
$$
 U=\exp[-i(\pi/4)(I-S_{PW})].
$$
Here $S$ translates the electric flux and swaps the labels. This individually addressable coherent partial exchange, stable colour phase, repeatable launches, electric instruments and delivery without an intervening field step are supplied terminal controls. They are separate from the five joint release intervals.

## 2a and 2b · What follows for joint comparisons

Define $C_{ij}(b)=\langle\psi_i(b),\psi_j(b)\rangle$ in the delivery convention just fixed, including the square root of the strict outcome probability in each amplitude. The diagonal is the final cut of [the earlier table](light_table.json). Its two anonymous orderings are aligned by the [prior comparison](light_motion.json). The new signed measurements use the opened names. The same additional pair reports are shared by both reconstructions.

The two port amplitudes are proportional to $\psi_i+i e^{i\beta}\psi_j$ and $i\psi_i+ e^{i\beta}\psi_j$ with factor $1/\sqrt2$ up to common phase. Subtract W frequency from P frequency in each $b$, counting other recipients as zero. Then
$$
 D_\beta=-2\operatorname{Im}(e^{i\beta}C_{ij}),\qquad
 C_{ij}=(D_{-\pi/2}-iD_0)/2 .
$$
Two measured settings for each of 36 pairs complete a Hermitian nine by nine matrix in each bin. For a Hermitian score $A_b$ on the nine terminals the prediction is $\sum_b\operatorname{tr}(A_b C(b)^\mathsf{T})$ with this Gram convention. This includes any calibrated terminal unitary followed by a bounded outcome score. The two real settings per pair are minimal among independent linear pair comparisons with known diagonals for unrestricted positive definite blocks. A single linear difference leaves a perpendicular complex perturbation at any interior point.

For K,Z after summing over $b$ the reconstructed entry is $.107855-.128026i$ in both cohorts.

| Comparison on K,Z | Observed P minus W |
| --- | ---: |
| Zero phase | .256052 |
| Minus quarter turn | .215709 |
| Reserved phase $\pi/3$ | −.058784 |
| Fair extra half turn at W | within .00000001 of zero |

Over all blocks and pairs the worst discrepancy in $D_{\pi/3}=D_0/2-\sqrt3 D_{-\pi/2}/2$ is below $4.7\cdot10^{-9}$. Fair mixing of the zero and half-turn trials gives a maximum residual below $5.2\cdot10^{-9}$. Leaving the splitter open gives the two individual diagonal entries. The biggest gap from the earlier reconstructions is below $2.1\cdot10^{-8}$.

### Do all nine alternatives participate?

Having a nonzero entry at every pair is insufficient. An equal mixture of vectors with one different site omitted each time has all 36 entries nonzero. Use the observable score
$$
 R_b=\frac19\sum_{i,j}\frac{|C_{ij}(b)|}{\sqrt{C_{ii}(b)C_{jj}(b)}} .
$$
For a mixture of vectors each on at most $k$ sites, rescale each site's amplitudes by the inverse square root of its total diagonal. This preserves supports. Apply the triangle inequality and $(\sum_i|v_i|)^2\le k\sum_i|v_i|^2$ to each rescaled vector. The summed squared norms are nine. Hence $R_b\le k$ even with different supports across the mixture. The [Lean argument](LightCoherence.lean) checks this bound from the normalized triangle and diagonal relations.

Using upper diagonal and lower cross magnitudes, the earlier W reconstruction plus the new differences gives $R_b>8.002$ in every block. When the source and both signs are discarded, **each** earlier reconstruction gives $R>8.61$ in each cohort. Use the open port records for a tighter check. Take each site against T and take T against P. All sixteen blocks then have $R_b>8.296$. The least observed cross magnitude is above $.00001559$. This excludes every mixture of at most eight-site components for this finite measurement model. It identifies neither a particular intermediate path nor a unique pure preparation.

### A reserved prediction involving every site

Apply the inverse exchange-only network by visiting the five matchings in reverse order with angle $3\pi/4$. The identity $S^2=I$ gives the inverse of the exchange factor on each link. The electric and magnetic evolution during release is left in place. For the control, apply an independent fair half turn to each terminal before the reversed sequence. To act on any site, route it to W, turn and undo the routing. Average over the unrecorded choices. This removes every off-diagonal entry and preserves the diagonal.

| Return at P | Reconstructed probability | Separate count frequency |
| --- | ---: | ---: |
| Coherent | .966950 | .966950 |
| Terminal phases erased | .286998 | .286998 |

Both homes use their own earlier diagonal tables. Across all nine recipients, both source answers, both sign pairs, both cohorts and both controls the largest bin discrepancy is below $10^{-8}$. The displayed decimal agreement is finer than the certified forecast radius. This test uses a common terminal phase convention. The experiment does not establish natural coherence when inaccessible earlier records retain which-location information, an inverse for arbitrary surface fields, light speed or gravity.

## Accuracy and independent calculation

The generator `science/paired_space/light_coherence_signs.py` in the Collider uses six-node quadrature on each continuous fraction, including the separate no-jump atom. It restores a factor $e^{-i\pi/4}$ for every interval in which a branch meets an active edge, whether it crosses or returns. That factor cancels from a diagonal and can be large in a cross term. Omitting it changes a K,Z entry by over .14.

The generator computes nine Fourier components with indices $-1,0,1$ on each receiver. For each sign multiply the bra and ket arm factors evaluated at their own direct electric offsets. The [independent calculation](light_coherence.py) instead advances the means and field modes forward, enumerates the visits, uses quadrature fitted to the ordered simplex moments and evaluates the vacuum product of the adjoint history, inserted meter and forward history. It rebuilds the strict displacement by rational arithmetic. All 36 pairs over both cohorts and eight bins agree with the recovered entries within $2.2\cdot10^{-9}$.

The [existing integration estimate](light_check.py) applies to mixed endpoints. It uses bounds of one on the sum of drive norms in each history and on the meter norm, .1 on an individual drive change and five fractions per history. These bounds hold separately for every endpoint. The same single-variable disc estimate summed over ten fractions gives less than $6\cdot10^{-9}$ per harmonic. A sign amplitude has absolute Fourier coefficient sum one on either arm. After the source weight each block entry costs at most $3\cdot10^{-9}$ in integration error. A balanced port costs twice this, a nine-site output at most nine times this.

There are 8928 new frequencies with $2^{56}$ trials per cohort and setting. Under binomial marginal sampling, the simultaneous radius $2\cdot10^{-8}$ has failure probability below $10^{-18}$ by Hoeffding and the union bound. Allow $2\cdot10^{-9}$ for numerical evaluation and probability rounding, checked against the independent calculation. This allowance is numerical. No interval proof of floating-point arithmetic is used. The new sampling risk is additional to the confidence budget of the earlier diagonal table.

Use $3\cdot10^{-8}$ per pair port and $4.25\cdot10^{-8}$ per recovered complex entry. With the original diagonal radius below $3.32\cdot10^{-6}$, the maximum absolute row sum bounds the error in operator norm by $3.66\cdot10^{-6}$. Thus the absolute error for any terminal score of operator norm at most one per bin is below $.000264$, multiplying by nine terminals and eight bins. Using open controls for the diagonal instead gives error below $.000027$. These are bounds on unconditioned means including the source frequencies.

## Reproduction

Run from the repository root. The generator verification also reads the mounted manifest.

```sh
.venv/bin/python -B ../large-defect-collider/science/paired_space/light_coherence_signs.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.light_coherence
.venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/test_light_coherence.py
```

