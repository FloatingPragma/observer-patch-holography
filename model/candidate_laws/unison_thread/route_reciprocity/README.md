# Does the same linear wave explain the different routes?

**Giving each edge its own calibration rescues a reciprocal linear response from write 55 to 56. The readings on 57 rule out that explanation with any fixed positive edge weights and unit immediate gain.** This compares finite changes under matched preparations. The actual nonlinear surface force accounts for the same differences. The test leaves open a small-signal wave description and an interacting bulk.

[Plan](PLAN.md) · [Reader](read.py) · [Numbers](response.json) · [Checks](test_reciprocity.py) · [Algebra](Reciprocal.lean) · [Compact records](../ring_scale/view/hashes.json)

## 2a · Measurements by 397

Use the [settled L3-1643001](../one_write/LARGE.md) and its [controlled variations](../ring_scale/PLAN.md) on Thread. The [fork](../one_write/FORK.md) compares two ways for the vacancy to return. Here the experimenter compares **different complete settlements**. In each, 397 can read the active measurements of the other homes at seal. Receivers 394 and 440 have the same active records. The clocks count $\pi/(6\log 3)$ per active write at each origin. Matching labels across homes is a convention of the proposed kernel. No synchronized proper times are inferred.

Use [the verified extracts](../ring_scale/pack.py) and count every oriented edge once, lower address first. The reader checks each gain against both endpoint words in their actual slots. All cases have the same history through 52. For the main comparison the first pulses and gains agree through 54. A meter substitution on edge 906 at 54 in three cases affects the appointments. It is absent from the true gauge step, and the reader never subtracts that pair of closes to estimate the response.

The four distinct inputs are original minus each of **far, short, wait, near**, in that order. Original minus meter has zero input at 55. Shortfar repeats the short input. All six contrasts enter the checks. The second input is a closed current on the six edges around corner 335. Its divergence vanishes, and no additional gain differs on 56 or 57 for this pair. Other inputs can change later gains. Keep those changes.

Write $F,Q,R$ for the gain differences on 55, 56, 57 and $C_0,C_1,C_2$ for the corresponding differences in electrical closes. Each is an array of 1,920 signed readings per contrast. Define

$$
U=C_1-Q,\qquad V=C_2-R .
$$

The matched closing errors cancel at each label. The same holds separately for the loop meters and for the opening averages. [The extraction check](../ring_scale/pack.py) compares draw addresses separately from the measured responses. The reader uses no random seed, true electric array or simulator link. On these records $C_0=F$ within $1.2\times10^{-16}$. Opening averages on 56 and 57 agree with the preceding closing contrasts within $5.1\times10^{-16}$. The [measured circulation term](../../unison_loom/BALANCE.md#testing-the-force-missed-by-every-charge-cut) predicts $U-C_0$ from the loops on 56 and $V-C_1$ from those on 57 within $3.1\times10^{-15}$. We allow $10^{-8}$ per contrast component for arithmetic. This is a numerical check of these records.

## 2b · Which competing propagation law?

Try a linear response to differences of gains alone, with no preparation-dependent source left over, unit immediate response and a common kernel per lag. In column notation,

$$
U_i=H_1 F_i,\qquad V_i=H_2 F_i+H_1 Q_i.
$$

Reciprocity means $W H_k$ is symmetric for each lag. Here $W$ is a positive diagonal matrix on edges, the same for all settings. This includes a static lossless wave with drive and receiver adjoint in the calibrated units. For example, in normalized units a velocity response to an impulse can be $J^*\cos(k\Omega)J$ for self-adjoint $\Omega$ and isometric injection $J$. Hidden radial modes of any number retain the symmetry. The test allows arbitrary symmetric kernels at the two lags, even if they do not come from a wave.

It matters that the drive and receiver are paired and that the same $H_1$ applies one write later. Arbitrary source and detector maps, extra drives from the pulses or ordering, and a changing medium need separate tests. The [gauge paper](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex) in `thm:first-order` treats a small perturbation about identity. These are finite impulses on an active nonlinear history. The [Spindle driven-wave construction](../../unison_spindle/regular_ball/WAVE.md) includes an additional nonlinear correction. Neither result requires this particular finite convolution law.

### A single delayed response admits a different explanation

For original minus far and original minus short the two unweighted products $F_1\cdot U_2$ and $F_2\cdot U_1$ are 1.549667 and 1.689383. A reciprocal model at equal weights needs a correction of joint Euclidean norm at least 0.04418 to these two response vectors, by Cauchy–Schwarz and $\|F_1\|^2+\|F_2\|^2=10$. This check was made before adding wait and near.

With three independent fresh sets of closing errors at fixed inputs, the difference of the two products would have standard deviation $\sqrt{3(\|F_1-F_2\|^2+10)}=\sqrt{42}$. The observed mean gap is just 0.02156 such errors. The common draws are essential. This is no estimate of a detection rate on independent natural histories.

The [planned extension](PLAN.md) tests all positive weights on 55 to 56. **They can fit.** The largest weight divided by the smallest must be at least 1.60359 under the numerical allowance, and 1.603673 suffices. The lower bound uses a signed combination of reciprocal equations in [single](read.py). Normalize the smallest active weight to one. Positive coefficients can contribute at most their sum times the largest weight. Negative ones contribute at most their sum. The reader includes the maximum allowed error in that comparison.

For the upper bound use the [listed weights](response.json), setting every other one to unity. Put the four distinct inputs in rows of $X=F\sqrt{W}$ and let $R_*=(F-U)\sqrt{W}$. With $M=XR_*^T$ symmetric positive definite, define

$$
H=I-R_*^T M^{-1} R_* .
$$

Then $XH=U\sqrt{W}$. The reader symmetrizes roundoff in $M$ and checks all six contrasts. The four changed eigenvalues lie in [0.4441, 0.7214], so $H=\cos(\arccos H)$ gives a lossless oscillator realization for this one lag. The correction has zero divergence after transforming back, preserving the cut sums. The construction was fitted to this question. It supplies neither spatial locality nor a measured speed.

### The next label tests the same kernel independently of the weights

This and the earlier-label test below are retrospective. Let $D(A,B)_{ij}=A_i B_j-A_j B_i$ with products **component by component** on the edges. Form the rows

$$
D_1=D(F,U),\qquad D_2=D(F,V)-D(U,Q).
$$

The sum of each row with weights $W$ must vanish. In the second equation symmetry of $W H_1$ cancels the new drive $Q$ exactly. The remainder tests symmetry of $W H_2$. Dropping the new drive can falsely reject even a reciprocal wave. A [test](test_reciprocity.py) exercises this control.

For the four distinct contrasts take pairs 12, 13, 14, 23, 24, 34 in order. Multiply their rows by the following integers, sum and divide by the sum of absolute coefficients.

| Rows | 12 | 13 | 14 | 23 | 24 | 34 |
|---|---:|---:|---:|---:|---:|---:|
| First | 0 | 233 | 0 | 74 | 138 | 0 |
| Second | −109 | −94 | 0 | −246 | 0 | 105 |

Every coefficient on the nine edges carrying $F$ or $Q$ is at least **0.00438084**. All others vanish identically. A weighted sum with positive weights cannot vanish. Each gain difference has magnitude at most one. A componentwise response change $e$ changes one normalized coefficient by at most $4e$. Even allowing rounding, at least one response must change by **0.0010952** or more. The signed coefficients were found after inspecting the measurements. Verification requires no optimizer. [Lean](Reciprocal.lean) checks the pairing, lag cancellation and weighted inequality separately from the numerical data.

**Relaxing the unit immediate response.** Let $H_0$ also be reciprocal. Then use $D(F,C_1)-D(C_0,Q)$ and $D(F,C_2)-D(C_1,Q)-D(C_0,R)$. The terms containing $H_0$ cancel by the same symmetry. Replacing $C_0$ by the measured $F$ to within twice the arithmetic allowance recovers the two rows above. Four more edges can enter only through $R$. Allow $8\epsilon$ error per original edge and $4\epsilon$ on each additional edge, with $\epsilon=10^{-8}$. Normalizing the original nine weights to sum to one, the added error is at most $4\epsilon\,(4/9)\max W/\min W$. The contradiction still holds for weight ratios through 10,000. This relaxed bound does not cover unbounded ratios.

### Separate one-step check from 54 to 55

Use original minus launch, one and stay. All have the same previous inputs through 53, the same loop reports through 54 and no altered closing meter. For $F=\Delta f_{54}$ and $U=\Delta(C_{55}-f_{55})$ with $f$ the gain and $C$ the recorded close, the three rows of $D(F,U)$ with coefficients $(41473,-19493,39034)$ give positive terms on 906, 908, 909, 1480 and exactly zero elsewhere. The minimum after dividing by 100000 is $2.4088\times10^{-5}$. Four other driven edges with nominally zero coefficients could carry rounding discrepancies. Even allowing those errors, weight ratios up to 1,000 fail since $2\epsilon(1+1000)$ is smaller than the minimum. This test assumes unit immediate response but needs no equality of the delayed kernels across neighbouring times. It uses other arms of the same preparation.

These comparisons identify a limitation of interpreting the finite electrical response as propagation by a common linear kernel. They establish no positive travel distance, inward derivative, physical area at fixed volume or gravitational response. In particular [retarded reconstruction](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) (`thm:rail-kirchhoff`) requires a specified source-free equation and compatible value and outward derivative on a screen. The force relation among simultaneous loop and close differences does not establish those premises.

## Reproduce from the repository root

```sh
p=model.candidate_laws.unison_thread.route_reciprocity
python -m "$p.read"
python -m pytest -q model/candidate_laws/unison_thread/route_reciprocity
(cd Lean && lake env lean ../model/candidate_laws/unison_thread/route_reciprocity/Reciprocal.lean)
```

The compact checked packets suffice. No fresh settlement is required.
