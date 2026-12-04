# Electric comparisons in the sphere and slice

The December 3 electric release measures a sharp primary flux change at each enrolled gateway and repeats the accepted sibling bookings with an idle full exchange and its inverse. The eight signed bytes per owner describe this matched preparation. The outward field change equals the receiving owner's charge change, and the remote observer sees its opposite. The inverse restores the settled field. A quiet service reads zero. An abstention has no field comparison. A balanced initial field with exterior reference charges is required for an absolute enclosed-charge experiment. [Settlement and byte schema](../electric_archive.py) · [Production comparison](electric_run.cpp) · [Electric rule](../SPEC.md#electric-seams)

## What the driven terminal reader sees

Each 48-byte material row records the booked source, service, chart and actual partner. In the raw arm the receiver applies the signed chart and trial. The corrected arm follows the same two operations with the inverse chart. Both arms then return the stock over the booked gateway. This places the correction in the receiver's frame before the return. Each read uses a separate matched preparation. The flux on every operated link is unread in the terminal material comparison. [Native detector](coupled_run.cpp) · [48-byte schema](row_schema.json)

For a five-level stock entering as component i and leaving the receiver as k, the booked gateway retains the change q(k) − q(i) after the exchange and return. In a held-code comparison only amplitudes with the same retained change can interfere. The identity part of its Choi pointer lies in the zero-change sector. The weak X and Y blades therefore give plus probability one half at every registered setting. The diagonal and colour coordinate probabilities follow the calibrated table. The rank and singlet entries of the deposited underlying table describe the pre-trace calibration. The kernel applies the traced effects before generating the release’s terminal bits. For each inverse-chart-compensated panel the signed response of twelve ports on 24 blades has numerical rank ten. Raw panels have rank ten on ninety charts and nine on thirty. Comparing all 120 chart panels together gives rank twelve in each arm. These are calibration ranks at singular-value tolerance 10⁻¹⁰. A measured rank for any sphere or slice requires counts from its actual chart enrollments. [Independent amplitude and calibration audit](electric_audit.py) · [Deposited results](electric-audit.json)

For a strict pair, the forming seam retains q(i) − q(before birth). If the sibling route uses that same seam, its final reading retains q(k) − q(before birth). If it uses another seam, the two final changes distinguish both the initial and final charges. The terminal pair reader therefore loses every correlation with an active X or Y setting. An active Z setting can correlate with any held axis on a shared birth/transport seam, and only with held Z on distinct seams. On a compensated idle turn the original pair registers opposite signs with probabilities one half, one half and one on X, Y and Z. At birth the gauge-preserving meter on both stocks and their shared link reads the relative phase and gives opposite signs on all three axes. Obtaining that phase at a later receiver requires a joint measurement on its transported support. [Dense checks on both signed birth orientations and route cases](electric-audit.json) · [Joint birth meter](../openwave/row_04/flux_phase.py)

## Which earlier results can be compared

| Previous instrument | Comparison on this release |
| --- | --- |
| Sharp occupancy, enrollment and service order | Compare cut 0 and cut 1, endpoint custody, addresses and completed origin journals on the same geometry and native preparation seed. |
| Three-axis original-partner witness, Bell panels and weak rotation scores | Recompute cut 2 with the actual gate, source, chart and paired axes. Sixty-four-bit ballots identify the draws. The former matter-only ideal singlet table cannot supply this measurement. |
| Single-cell compact Lie type and twelve-port representation | Exact code algebra persists. Separating all twelve calibrated responses takes multiple charts for the current matter-only reader. The reported significance belongs to each actual sampled preparation. |
| Clock, axial charge, collar, boundary contours and quiet histories | Compare the named preparation and measured effect. The flux, the signed custody collar and the spatial clock have different readouts. |
| Commissioned collider exchange, ring, work, spectroscopy and ranging campaigns | The dated results describe the archived detector and apparatus. Reusing a station address preserves neither its incoming preparation nor its measurement. Current reproduction requires explicit stock preparation, link updates through every exchange and fresh receiver records. |
| Native rest-energy calibration | Adding an energy proportional to conserved material load cannot be detected by common fixed-load drives. Electric readings resolve local charge but do not themselves set a rest-energy scale. |

The signed-detector survey reads and hashes the production cut-2 rows, restricts a slice to its certified reporting core and deposits fresh conditional counts. The reported pair denominators retain original partner identity. The chart rank estimate selects its chart using the settings alone, bounds the sampling matrix error jointly across raw and corrected arms at 95% and reports the number of singular values exceeding the bound. [Released count reader](electric_counts.py) · [Joint response, frame bounds and count certificate](#joint-signed-detector-response)

```sh
python -B -m model.candidate_laws.reciprocal_seam.coupled.electric_audit --verify
python -B -m model.candidate_laws.reciprocal_seam.coupled.electric_counts MATERIAL_DIRECTORY OUTPUT_DIRECTORY
```

## Joint signed detector response

The booked Level 202 records certify a joint population rank of at least
**five** at simultaneous 95% confidence under the conditional Born-draw
model below. The same projection test on the corrected arm of chart 30
also certifies five. Exact calibration resolves all twelve coordinates
with the two arms and ten with either arm. [Machine-readable certificate](joint-detector.json)

### Measurement contract

The population consists of cut-2 booked returns of original held-reference
five-level stocks from the certified reporting core of the Level 202
radius-3,000 release. A setting is the signed chart $c$, signed single-port
pulse $+p$ or $-p$, and terminal blade $b$. The raw and corrected
returns use matched preparations with the same primary receipts and settings.
Each preparation supplies a Choi reference, a booked sibling gateway, a
native chart, the receiver's signed pulse and a binary terminal comparison.
The corrected preparation applies the inverse chart at the receiver before the
return. The source compares the returned stock with the held reference. The
flux on the operated gateway is unread. Participating observers can compare
their booked gateway, chart and setting receipts and pool the resulting
classical bits by setting and arm. A given receiver supplies its booked chart.
The two arms are comparisons on separate stocks.

The counted rows have the held-code payload in byte 2, acquired status
in byte 22 and boundary certification in byte 47. The core mask names
the reporting owners. The row schema gives chart at byte 24, signed pulse at byte 29
($1+2p$ and $2+2p$ for the two signs), blade at byte 30 and raw and
corrected plus bits at bytes 31 and 32. The estimand is the difference of
the two plus probabilities conditional on successful enrollment in the stated
stock cohort and on each setting,
$$
 R_{c,a}[p,b]=P(+\mid c,+p,b,a,\mathrm{enrolled})-
             P(+\mid c,-p,b,a,\mathrm{enrolled}).
$$
Its units are probability per unit
coefficient of the signed pulse contrast. Failures to book, formed pairs,
idle trials and ordered two-port trials lie outside this estimand.

The input basis is the twelve registered pulse labels in the receiver's
native catalogue. Each row represents the same indexed pair of receiver pulse
operators across the two arms and both chart orientations. The chart maps
home labels to receiver labels. Equivalently, a receiver pulse at $p$
corresponds to the home label $\pi_c^{-1}(p)$, with a chart-dependent transport
when starting from home labels. Each arm has an output coordinate for each
of its terminal blade settings, in its own matched return reference.
Concatenation compares response maps from the shared catalogue coordinates,
without identifying terminal outcomes from distinct setups. Linear
coefficients of the signed contrasts are mathematical coordinates.

Use $M=[\sqrt{w_j}R_j]_j$ for nonnegative weights on chart-arm panels,
with $Q=MM^*$. A zero weight omits a panel. A zero contrast is a
population statement about an included setting. Reconstructing an input by
inversion refers to the Euclidean norm in the declared twelve-coordinate
basis, with the weighted readout norm. Rank of the calibrated matrix, a lower
confidence bound for the population rank, and stability of that inverse are
separate outputs.

### Exact chart and flux calculation

Let $H_p=P_p-Q_p$, where $P_p$ and $Q_p$ are the colour and weak
rank-one projectors supplied by the two normalized oriented cell frames.
The signed turn is
$U_p^\pm=I+(e^{\pm i\pi/6}-1)P_p+(e^{\mp i\pi/6}-1)Q_p$.
If the selected atomic word gives $C$, the raw operation at the terminal
meter is $U_p^\pm C$ and the corrected operation is $C^*U_p^\pm C$.
The signed reverse chart uses $C^*$ in place of $C$. In the receiver's
catalogue $C U_p^\pm C^*=U_{\pi_C(p)}^\pm$. For charts 30 and 31 the exact
conjugation on all 24 signed turns agrees with the same involutory
permutation in the native header. This explains the equal corrected
panels. The outward raw matrices use different signed words. Applying the
home-label permutation to one arm alone would compare different inputs.
[Native table compiler](make_tables.py) · [Exact reconstruction](joint_structure.py)

The five code charges in units of one third of the electric charge are
$(1,1,1,0,-3)$. The two full exchanges leave the booked seam with relative
shift $q_k-q_i$ for the matrix entry $U_{ki}$. For each shift $f$, let
$U_f$ be the matrix restricted to those entries. Vectorization of the
returned stock and the original reference gives joint amplitudes
$\lvert U_f\rangle/\sqrt{5}$ tagged by orthogonal seam states. The sum of
their squared norms is one. The identity component of the plus effect
$(I+(\lvert iB\rangle\langle I\rvert+\lvert I\rangle\langle iB\rvert)/5)/2$
therefore gives $1/2$. The cross term requires both factors in the same
field sector, and only $f=0$ overlaps the identity. Thus
$$
 P_+(U,B)=\tfrac12+\operatorname{Im}
    \big(\overline{\operatorname{tr} U_0}\operatorname{tr}(B U_0)\big)/25.
$$
Only the same-charge part of $B$ contributes. In particular the weak
$X,Y$ blades (22 and 23) have probability $1/2$ by this law. The
denominator 25 comes from the prepared Choi state and the terminal effect.
The opposite sign of the trial replaces the pulse in the same arm, and
its probability is subtracted. Colour–weak off-block blades also have
zero calibrated contrasts because both operations preserve the two blocks.
All these settings retain their measured plus counts in the full matrix.
[Electric measurement law](../SPEC.md#electric-seams) · [Production kernel](coupled_run.cpp)

The matrices are constructed in $\mathbb Q(z)$, with
$z=e^{2\pi i/60}$ and minimal polynomial $\Phi_{60}$. The frame norms
are $2\sin(2\pi/5)$ and $2\sin(\pi/5)$, and the word and signed turn
phases are powers of $z$. Row reduction over this field makes the
following calculations exact. The twelve generators are independent.
Write $g=1/\sqrt5$, $\phi=(1+\sqrt5)/2$, and $\tau=\phi-1$.
Here each vector is a linear combination of the twelve signed contrasts
in port order 0 through 11.

| Arm | Basis of the two-chart blind subspace |
| --- | --- |
| Raw | $(-1,-g,g,1,0,0,0,0,0,0,0,0)$, $(2,1+g,1-g,0,1,1,1,1,1,1,1,1)$ |
| Corrected | $(-1,\tau,-\tau,1,0,\tau,-\tau,0,0,-1,1,0)$, $(0,\phi,-\phi,0,1,-\phi,\phi,-1,-1,0,0,1)$ |

Each basis annihilates its arm and exact elimination gives rank ten in
each case. For a corrected turn the trace is $3+\sqrt3$, independent of
the sign. Its contrast is $(3+\sqrt3)\operatorname{tr}(B(C^*H_p C)_0)/25$.
The corrected blind directions are precisely the two weak coherences in
the home frame after transport. The raw meter retains sensitivity to
both through the outward word before the flux trace. Raw chart 30 blades
2 and 5 give a nonsingular two-by-two restriction to that corrected
kernel. Conversely, corrected chart 30 blades 2 and 3 give a nonsingular
restriction to the two raw blind directions. The first raw blind direction has zero trace in both blocks.
The second has nonzero opposite block traces, since its port coefficients
sum to twelve and each $H_p$ has colour and weak traces $+1$ and $-1$.
The common kernel is zero.
Corrected chart 30 by itself has rank ten, and both arms on chart 30
have calibrated rank twelve. This argument uses the complex algebraic
matrices. A separate numerical comparison with the production table
gives maximum plus-probability discrepancy $3.34\times10^{-16}$, below
the comparison tolerance $5\times10^{-12}$. The unweighted model's
smallest joint singular value is approximately 0.07057239 on the two
enrolled charts. This value is a numerical diagnostic.

### Counting and simultaneous confidence

The deposited bins retain the two marginal plus totals and the common
setting enrollment. They carry no paired outcome table. Enrollment,
geometry, core certification and setting selection precede the terminal
outcomes. In the native kernel, streams 32 and 33 set trial and blade,
streams 50 and 51 supply the terminal bits, and the same run seed and
mixed owner key enter the pseudorandom calculation. A split stream is a
replay convention. The fixed-seed generator does not prove a probability
model for the archive.

For confidence, condition on the complete enrolled design and assume
independent Bernoulli outcomes **within each marginal arm** across enrolled
owners, with the Born draw randomness independent of the design variables.
The two arms may be dependent, within and across owners. Conditional
means can vary by owner if the target is the average of those means in
each enrolled bin. The supplied homogeneous setting law is the calibrated
case. The bounds use only the Bernoulli variance ceiling. The production
draw's 53-bit grid rounds a fixed threshold's Bernoulli mean by at most
$2^{-53}$ in the independent-uniform-word model. Inference here targets
the conditional means of the recorded bits. With unrestricted dependence
within an arm, these totals and the stream labels give no such confidence
certificate. Enrollment probabilities and nonbookings are outside the
conditioning.

For setting $(c,p,b)$, use both denominators $n_+$ and $n_-$.
The sum of the variances of the signed summands is bounded by
$v_{cpb}=(n_+^{-1}+n_-^{-1})/4$. For one panel the self-adjoint
dilation has variance parameter $V$ bounded by the maximum of the
largest row and column sums of $v$, and summand norm at most
$L=1/\min(n_+,n_-)$ over that panel. The rectangular matrix Bernstein
allowance is $\sqrt{2V\ell}+2L\ell/3$, with
$\ell=\log((d_1+d_2)/\alpha)$. A union bound over the four panel errors,
followed by $\lVert[E_j]_j\rVert^2\le\sum_j\lVert E_j\rVert^2$, gives the
unweighted baseline. For square-root-weighted blocks, each term becomes
$w_j\lVert E_j\rVert^2$. Weyl's singular-value inequality certifies one
direction for each sample singular value strictly above the error
allowance. [Classical rectangular matrix Bernstein inequality, Tropp, Theorem 1.6](https://arxiv.org/abs/1004.4389)

For the projection check, let $L_k,V_k$ be the leading left and right
directions chosen from an SVD of the weighted archived calibration. Write
$M_0$ for the unweighted population concatenation. Absorb the square roots
of the weights into the rows of $V_k$, giving $T_k$, and test the square
compression $D_k=L_k^* M_0 T_k$. The rational coefficients of $L_k$ and
$T_k$ are protocol inputs. [Detector bases](joint-detector-bases.json)

The basis input records the full twelve-column matrices from the
original certificate implementation at
`aa882d7edf7c8fafcc66571ec1809b992b9750ae`, evaluated with Python 3.14.4,
NumPy 2.4.4 and OpenBLAS 0.3.31.188.0. Its five weight designs cover all
four count projections and all acquisition projections. The selected
columns of both basis matrices agree exactly with the corresponding
original receipt entries for the enrollment-weighted and corrected-only
designs. The basis input is bound by SHA-256, calibration hash, panel
order, denominator and design weights. A repeated singular value admits
a rotation of the SVD vectors inside its eigenspace. The verifier
uses the deposited rational coefficients and recomputes the projected
count bounds and acquisition quotas in those coordinates.

A setting contributes $A=u v^*$ with $u$ the
transposed row of $L_k$ and $v$ the transposed row of $T_k$ for that
setting's blade and arm. Its Bernoulli variance contribution is bounded by
$v_{cpb}\operatorname{diag}(AA^*,A^*A)$, and its summand norm by
$\lVert u\rVert\lVert v\rVert/\min(n_+,n_-)$. Sum the variance matrices across
settings within each arm, apply the $2k$-dimensional dilation, and add
the two arm radii after a union bound. This uses the same marginal
independence assumption as the four-panel baseline.

All positive-enrollment charts with complete signed settings enter the
joint method. The weights are 263748/346505 for each chart-30 arm and
82757/346505 for each chart-31 arm. The comparator compression gives
weight one to the corrected arm of the most enrolled chart and zero to
the others. For each compression, select the largest $k$ for which the
calibrated singular value exceeds the conditional error allowance computed
from settings alone. The receipt certifies just that dimension and falls
back to rank zero for a failed compression. The simultaneous error budget assigns 0.01 to the unweighted baseline
and its frame calculations, and 0.01 to each of four compression
designs. These are unit weights, exact enrollment fractions, fractions
rounded to two decimal places, and the corrected-only control. The
family covers the weight choices examined during development. For any
of these matrices the symmetric part of the error has norm at most
the ordinary error norm and is covered on the same event. Exploratory
calculations using additional independence assumptions supply no
confidence claim. The frozen chart comparison retains its separate
95% statement.

Integer rate flooring contributes less than $10^{-12}$ to each signed
contrast. The Frobenius bound propagates that deterministic allowance
through both sides of each compression. The basis coefficient grid has
step $10^{-9}$ and defines the tested map itself. Exact rational
Gram-matrix inertia verifies singular-value endpoints proposed by SVD.
Upward bounds on the dilation variances are also checked by exact inertia
or bounded by a maximum absolute row sum. The Bernstein logarithm and
square root are rounded upward. The replay uses the calibrated singular
values for dimension selection and budget assumptions. The crossing test
uses the rational bases and verified bounds on the measured singular value.

### Frame moments and inversion

For $Q=MM^*$, write $t=\operatorname{tr}Q>0$. Cauchy–Schwarz on the
positive eigenvalues gives $\operatorname{rank}Q\ge t^2/\operatorname{tr}(Q^2)$.
Set $\eta=12\operatorname{tr}(Q^2)/t^2-1$, and let $P$ be an
orthogonal projector with $y=\operatorname{tr}(P)/12$.
Apply Hilbert–Schmidt Cauchy–Schwarz to $P-yI$ and $Q/t-I/12$.
Their squared norms are $12y(1-y)$ and $\eta/12$, giving
$$
 \left|\operatorname{tr}(PQ)/t-y\right|\le \sqrt{\eta y(1-y)}.
$$
The trace fraction is the share of the menu's squared response in the
projected input directions. If $P$ projects onto a subspace invisible
after dropping measurements, its fraction in the full menu measures
their contribution on that subspace. This interpretation uses the
declared weights and Euclidean input norm.

For a common operator allowance $e$, Weyl gives individual population
bounds $l_i=\max(0,\hat{\sigma}_{i,\mathrm{lo}}-e)$ and
$h_i=\hat{\sigma}_{i,\mathrm{hi}}+e$. Hence $t\ge\sum_i l_i^2$ and
$\operatorname{tr}(Q^2)\le\sum_i h_i^4$.
With a positive trace lower bound these imply a rank lower bound and an
upper bound on $\eta$ on the same event as the direct test. A zero lower
bound leaves the normalized frame estimates undefined or vacuous,
including when the population is zero. This propagation accounts for
the perturbation of both moments.

On the joint unweighted data the full spectral allowance exceeds the
largest sample singular value. The frame calculation on that same event gives zero resolved rank
and no omitted-subspace control. The calibrated
unweighted effective rank is only about 5.45, even with exact rank
twelve. It is the usual measure of spectral concentration, and offers
no count advantage here. Acquisition uses the weakest calibrated
projected gain because it bounds inverse accuracy uniformly.

The matrix arguments use classical Cauchy–Schwarz and singular-value
perturbation. The choice of frame statistics is adapted from [JustRH
§13](https://github.com/jimjamzola/RH-Alpoge-Reconstruction/blob/26359d2c32e95e5a602e051c6d450006950a0317/JustRH/sec13_period_slopes.tex#L61-L125)
and the [frame rank audit](https://github.com/jimjamzola/RH-Alpoge-Reconstruction/tree/26359d2c32e95e5a602e051c6d450006950a0317/audit/frame_rank_refinement).
The RH repository uses CC BY 4.0 and the OPH repository uses split
licensing including Apache 2.0 for code. This package derives the
inequalities independently for the detector and carries over no RH
source code, prose or arithmetic hypothesis. The RH Lean companion
takes the centered scalar inequality as input. The matrix proof here
is the calculation above.

### Booked counts and sufficient acquisition quotas

| Calculation | Smallest or largest tested sample singular value | Operator error allowance | Certified lower rank |
| --- | ---: | ---: | ---: |
| Frozen chart 30, corrected, largest | 0.63405208 | 0.63362950 | 1 |
| Full unweighted joint matrix, largest | 0.97923665 | 2.15292762 | 0 |
| Unit-weight joint compression, smallest | 0.46883213 | 0.46966485 | 0 |
| Enrollment-weighted joint compression, smallest | 0.35570319 | 0.33983876 | 5 |
| Rounded enrollment-weighted joint compression, smallest | 0.35558590 | 0.33988194 | 5 |
| Corrected chart 30 compression, smallest | 0.35747302 | 0.28587721 | 5 |

The counts contain 263,748 signed bookings for chart 30 and 82,757 for
chart 31, with minimum signed bin sizes 395 and 110. Sampling error
dominates the rate-flooring errors of at most $1.7\times10^{-10}$ in the
compressions. The corrected contribution dominates the joint compressed
variance. The fifth direction resolves with joint population gain at
least 0.01586 in the compressed coordinates. The calibrated sixth
singular value for the weighted joint design is about 0.20894, below the
six-direction allowance of approximately 0.37792 used by the selector. The smallest measured
singular value of the full unweighted matrix is about 0.41095. Its
positivity is compatible with a rank-deficient population. The
unit-weight compression misses its threshold by about 0.00083.

For inversion on the certified subspace, write $x=L_k z$ and use the
compressed mean readout $T_k^* M_0^* x = D_k^* z$. A solve using
$\widehat D_k^*$ in place of $D_k^*$ has relative error in $x$ at most
$\kappa(L_k)e/\sigma_{\min}(\widehat D_k)$ on that event when the
right-hand readout is supplied exactly. Readout error of norm $r$
adds at most $\lVert L_k\rVert r/\sigma_{\min}(\widehat D_k)$ to the absolute
error. The certified calibration-error term is about 96% for the joint
compression and 80% for the corrected control. The present counts
therefore establish observable directions at substantially weaker
precision than the 10% target below. These are bounds for responses
formed from the declared linear contrast coordinates.

A sufficient acquisition calculation uses a fresh 95% check of the
full 12-dimensional compression, with a preselected design and quotas.
Let $g>0$ be an assumed lower bound on the population compressed
smallest singular value in the same fixed coordinates. An operator error
at most $g/3$ suffices to report a positive certified gain, since the
sample gain is at least $g-e$. An error at most $g/12$ suffices for at
most 10% relative response calibration error in the Euclidean input norm
when the readout is supplied exactly. The quantized input basis condition
bound is at most 1.001. Additional readout error has the separate additive
term above. The margins reserve $10^{-9}$ for rate quantization. Scaling
each signed setting's quota by $m$ divides both the variance and summand
norm bounds by $m$. The receipt compares the observed setting mix with
equal quotas, and includes 25% and 50% reductions in assumed gain.

| Design, equal quotas on contributing settings | Assumed gain floor | Signed matched bookings for rank 12 | Bookings for 10% calibration error |
| --- | ---: | ---: | ---: |
| Both charts, unit weights | 0.070 | 290,899,200 | 4,650,766,080 |
| Both charts, enrollment weights | 0.039 | 653,249,760 | 10,445,747,040 |
| Chart 30, both arms, unit weights | 0.004 | 44,500,918,800 | 711,980,411,760 |

The two-chart unit-weight proposal balances 480 signed bins, using
606,040 matched bookings per bin for the rank target. The calibrated
output compression uses blades 0–7, 12 and 13 on each chart and gives
all other blade coordinates exactly zero weight in its projection.
With half the assumed gain the same design requires 1,162,992,960
bookings for the rank target. Each booking in these totals supplies two
matched arm preparations. Counts are for successful signed enrollments
at settings present in the release. They exclude the launches needed
to deliver those enrollments. The design can be run with fixed quotas
or by repeating the original design until its outcome-blind enrollment
counters reach the quotas, subject to the same conditional drawing
model. Full rank on chart 30 alone comes with a smaller gain and a
larger sufficient budget. The two-chart budget assumes the released
preparation and apparatus give the stated gain in the future run. These
are sufficient conservative quotas without a claim of necessity or a
future measurement.

### Release and checks

The reference main commits are
`3b1c0ee61e84a850c5e3ff64c6fb6b67ade9c8ed` for both OPH remotes
and `26359d2c32e95e5a602e051c6d450006950a0317` for both RH
remotes. The receipt binds the December 3 electric-seams-v1 release,
seed 2026120202, the 48-byte row schema, the central native observer
address and input SHA-256 digests. The address identifies the slice centre, while
the count population pools the certified core owners. The public run manifest hashes to
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Its central receipt and production row digests agree with the digests
bound by the count summary. The raw rows and the total size of the
terminal-acquisition cohort were not replayed for this slice. The offline checks work with the deposited
counts and calibration. The optional manifest check needs only the
small public JSON. [Public run manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json)

```sh
export OPENBLAS_NUM_THREADS=1
python3 -B -W error -m model.candidate_laws.reciprocal_seam.coupled.joint_detector --baseline
python3 -B -W error -m model.candidate_laws.reciprocal_seam.coupled.joint_detector --verify
python3 -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/coupled/test_joint_detector.py
python3 -B -W error -m model.candidate_laws.reciprocal_seam.coupled.electric_audit --verify
```

Append `--manifest /path/to/manifest.json` to the joint commands to check
the public run binding. Run the joint module without `--verify` to
emit its full JSON. The frozen chart comparison is replayed to absolute
tolerance $5\times10^{-12}$, with exact agreement on discrete fields.
The local environment used Python 3.14.4, NumPy 2.4.4, SciPy 1.17.1,
SymPy 1.14.0 and pytest 9.1.1. With one OpenBLAS thread, the baseline
took about 0.6 seconds, receipt generation 24 seconds and the focused
tests about 27 seconds. The adjacent spin tests took 9 seconds. The electric
audit reproduced 110 terminal draws on its 320-owner pilot in 4.5
seconds with GCC 15.2.0 and OpenSSL 3.5.5 headers and library.

This is an extension of the enrolled-readout evidence. The frozen
single-chart certificate reproduced, with no defect reproduced for the
standing audit. The measured rank applies to the signed current
contrast on the supplied stock, reference, route and settings. The
construction-identity grades and the scope of the separate spatial,
matter and physical-limit claims are unaffected. The historical
pre-trace results retain their original release scope.
[Standing audit issue](https://github.com/FloatingPragma/observer-patch-holography/issues/1033) · [Release comparisons](../FINDINGS.md)
