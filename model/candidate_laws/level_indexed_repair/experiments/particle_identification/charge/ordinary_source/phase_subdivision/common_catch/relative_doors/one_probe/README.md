# Can one fixed analyzer distinguish a weak rotation from a scalar command?

**One preparation and one analyzer suffice if the cell's proper turns act on the product's weak directions.** Use twelve orientations of the same candidate command. Two control readings determine the expected answer without knowing the polarization, alignment, background or analyzer gain. A scalar command predicts the original reading. The electric ordering in the nine-phase comparison predicts a change equal to **three quarters of a measured half-turn contrast**. [Which two commands are being compared](../../PHASES.md) · [Two-direction test](../README.md)

## The readings Ada and Bea need (2a)

Keep the capture, enrollment, analyzer and funding fixed. For each of twelve admitted turns $g$, apply the same command in the frame $g$ and bring it back with the inverse. Preserve the same timing and bypass operation in the controls. Let $p_U$ be the mean fraction of affirmative analyzer reports over the twelve equally enrolled settings. Call the corresponding means for an idle command and a qualified weak half turn $p_I$ and $p_\pi$. Bea must resolve a nonzero difference $p_I-p_\pi$. A difference of either sign works.

| Independently applied command on the weak component | Predicted mean |
|---|---:|
| Scalar, including a common phase of the doublet | $p_I$ |
| 120° adjoint rotation, either sense or unknown axis | $(p_I+3p_\pi)/4$ |

If every measured mean is within $\epsilon$ of its physical value including calibration uncertainty, each forecast for the measured $p_U$ has radius $2\epsilon$ about its prediction from the measured controls. They are disjoint when the *measured* control contrast exceeds $16\epsilon/3$ in magnitude. Unknown setting-dependent selection, gain or spectator response requires its own control. A common phase on both weak levels is invisible to this comparison.

## What is forced by the installed cell?

In the exact port chart, take all even sign reversals of the three axes and cyclic permutations of the axes. These twelve proper turns preserve the installed actuator. The three nonidentity diagonal turns are half turns. The [checker](check.py) computes the port permutations and verifies both integer coefficient matrices of all twelve generators for each turn, using the [weak command block](../../../../../../../../openwave/baryon_binding/singlet/representation/README.md). It checks the following identity separately on every matrix unit. For any real $3\times3$ matrix $T$,
$$
\frac1{12}\sum_g gTg^t = \frac{\operatorname{tr}T}{3} I .
$$
Averaging over the sign reversals cancels off-diagonal entries. The three cyclic permutations average the diagonal entries. Consequently a rotation through angle $\theta$ contributes the scalar $(1+2\cos\theta)/3$ on the weak directions. The half-turn average is $-I/3$.

For a doublet with a fixed state and effect, a unitary weak drive gives a reading of the form $c+\sum_{ij}M_{ij}R_{ij}$, with $R$ its real adjoint rotation. This follows by expanding the state in identity and Pauli components and applying the Born trace on the qualified sector. The same expansion works for a correlated spectator with a joint detector if the net operation is the stated rotation tensor spectator identity. The two controls then give $p_I=c+v$, $p_\pi=c-v/3$, where $v=\operatorname{tr}M$. Eliminating $c,v$ gives
$$
\frac{p_I-p_U}{p_I-p_\pi}=\sin^2(\theta/2).
$$
At a second, doubled exposure the normalized change must be $4x(1-x)$ if the first is $x$ and the same rotation composes. A resolved small-dose sweep can give the magnitude of a weak angular rate if its dose and winding branch are calibrated. A mixing angle also requires the independently measured electric unit on the same probe.

## Which premises can the observers test?

An assumed two-dimensional Hilbert space can be replaced by an operator test on the accessible sector. Suppose there are two independently qualified self-adjoint involutions $X,Z$ with $XZ=-ZX$ there. In the two eigenspaces of $Z$, $X$ gives a unitary bijection. Choosing the positive eigenspace as $K$ identifies the sector with $\mathbb C^2\otimes K$, with $X=\sigma_x\otimes I$, $Z=\sigma_z\otimes I$. The three Pauli components are now defined. Check that the physical turns act on those three components by the chart matrices, and that the inverse, candidate pulse and bypass have the required common action on the multiplicity sector. The algebraic minus sign needs a phase-sensitive check or another finite implication on those same preparations. Two opposite notebook labels alone cannot establish it.

There are two finite controls for this identification. On the [measured three relative directions](../README.md), one paid setting distinguishes all three sharply. If physical turns only permute those three labels and satisfy the twelve-turn group law, every half turn fixes them. Indeed the three diagonal half turns commute, multiply in pairs to the third and are cyclically conjugate. Enumerating the six possible permutations of three labels for each generator gives zero half-turn contrast in every case. The reference measurement would reject this three-label interpretation.

Conversely, four classical labels at the vertices of a tetrahedron can pass the normalized comparison. Select one vertex and ask whether it returns. Identity fixes it; a half turn moves every vertex; an equally conjugated 120° turn fixes it one quarter of the time. This gives $p_I,p_\pi,p_U=1,0,1/4$, exactly as forecast. The installed chart and this finite control are verified. Applying proper turns as operations on captured matter, establishing the weak algebra on its measured sector, and obtaining a nonzero reference contrast remain open. A chart renaming or a fit to those three means would leave these premises outstanding.

The [returned-light control](RETURNED_LIGHT.md) applies this distinction to real records. One fixed payee passes the normalized three-quarter comparison at every averaged tetrahedral command but identifies AB versus CD perfectly when the settings are retained. The weak-only prediction for that last test is at most 0.789 even with a correlated, undriven spectator.

Run `python3 -IB check.py` in the reference NumPy environment.
