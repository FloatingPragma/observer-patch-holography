# Can the port response determine the charge table? · OW-01

**Yes, if one calibrated command moves at most two independent directions on a complete elementary matter sector.** The numbers of active colour and weak levels and the magnitudes of their charges then follow. The input is a property of a reversible response. No list of charges or choice of a global gauge quotient is needed. On the [installed instrument](../../../ports.py) the corresponding command has rank **eight**. That calculation tests the instrument. The response of matter reconstructed from ordinary repair records is still open.

## The reading (2a)

Ada prepares repeatable copies of a retained excitation. She applies a short joint pulse on one arm and leaves a reference arm idle. Bea compares three output changes, including their phases relative to the idle arm, on matched receipt intervals. Are the changes linearly independent? One triple with positive squared volume rules out rank two. To establish the bound, cover a spanning set of the elementary sector and check all triples, or prove the bound directly from the preparation and response rules. A count of two visible channels only gives a lower bound.

For a Hermitian pulse generator $H$, the changes at zero duration are $iH v_j$. The squared volume is the determinant of their Gram matrix. Sum these determinants over triples from an orthonormal basis. By the principal-minor identity the result is

$$
D_3=\sum_{i<j<k}\lambda_i^2\lambda_j^2\lambda_k^2,
$$

where the $\lambda_i$ are the real eigenvalues of $H$. Exact zero is equivalent to rank at most two. For a nonorthogonal spanning set the zero test still works. A finite error bar above zero cannot establish exact rank without a gap. The comparison must recover the generator, for example from a validated one-parameter response. A single wrapped endpoint can conceal a full turn.

## Why two directions suffice

Work on a finite complex unitary representation of the [port algebra](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L672). Both simple factors must act nontrivially. In Hermitian convention use the following commuting settings.

- $C$ is a colour command with one distinguished axis and equal response on the other two. In the **defining chart of the algebra** its traceless diagonal is $(2,-1,-1)/3$.
- $W$ is a weak command with defining diagonal $(1,-1)/2$.
- $Z$ is a central command. Its scalar action on each irreducible matter block is initially arbitrary and real.

The first two normalizations set a unit **difference** between the axes coupled by a root transition. The entries follow from that difference and zero trace on three or two axes. They specify no matter representation or electric charges. Set $H=C+W+Z$. Assume $\operatorname{rank}H\le 2$. The candidate electric action is $Q=H-C=W+Z$. Whether a physical charge comparator measures this particular combination is a separate premise.

1. **Separate the two responses.** Decompose into irreducible blocks. On each block the central term is scalar and the two simple factors act on separate tensor factors. A nontrivial representation of a simple algebra is injective. A nontrivial colour factor therefore needs dimension at least three (eight independent traceless matrices), and a weak factor at least two. If both act in one block, each colour eigenvector sees at least two different weak weights. Adding a scalar cannot cancel both. This costs at least three independent nonzero directions. Thus the two factors act in separate blocks. Each active block costs at least one direction. There is exactly one block of each kind, each of rank one for $H$. Any remaining singlets are inert.
2. **Fix the scale.** In either active block choose a ladder matrix $R$ in the complexified algebra connecting the two selected axes with $[H,R]=R$. Its representation is nonzero by injectivity. In an eigenbasis of $H$, a nonzero entry of $R$ joins two eigenvalues differing by one. A Hermitian rank-one matrix has only one nonzero eigenvalue. That value must be $+1$ or $-1$.
3. **Count the levels.** In the colour block, move the distinguished axis of $C$ to each of three positions by unitary conjugation. The three conjugated commands sum to $3z_C I$ since the traceless parts sum to zero. This scalar is nonzero because the trace of $H$ on the block is its one signed unit. Three rank-one images span the block, so its dimension is at most three and hence exactly three. The same two-position argument gives a two-dimensional weak block.
4. **Read off charge.** On colour, $Q=z_C I$ and $3z_C=\pm1$. On the weak pair $Q=H$ so its readings are $0$ and one signed unit. If the joint pulse also has zero trace on the elementary sector, the two signs are opposite. Choosing the weak unit to be negative then gives **$(1/3,1/3,1/3,0,-1)$**. Trace balance is unnecessary for the no-half result. Extra occupancy rules, including the double in the particle paper, require their own composition argument.

On any finite combination built by direct sums, tensor products, conjugation and invariant subspaces, each sharp charge lies in thirds. In particular **neither sign of one half occurs**. Also $e^{2\pi iH}=I$ and $e^{2\pi iQ}=e^{-2\pi iC}$, a colour-centre action whose cube is the identity. The identities persist under these constructions. A sharp charge is whole precisely on the part where this centre acts trivially. Either colour orientation gives the same zero-triality test. Use the test separately on each isolated product. Two opposite trialities can cancel on a joint test.

[Lean checks](RankTwo.lean) cover the mixed-block witness, rank budget, unit gap, dimension bound from conjugates, trace arithmetic and sharp charge conclusions. The representation arguments above, the physical calibration and the product coverage are outside those lemmas. [Earlier proof starting from the table or the quotient](../../ChargeSpectrum.lean)

## Does the simulator supply this premise?

The [exact check](check.py) reuses the [calibrated chart](../../baryon_binding/singlet/representation/README.md) and the twelve generator matrices of the reference instrument. For $X_p$ the skew response at port $p$, use the following drives before dividing each by its positive rotation rate. Here $N$ is the array of Cartesian vertices in the simulator’s order and $\varphi=(1+\sqrt5)/2$.

| Command | Skew response $A$ | Rate squared | Rank |
|---|---|---:|---:|
| Colour axis | $X_0+X_3-\sum X_p/6$ | $10+5\varphi$ | 4 |
| Weak axis | $\sum N_{p,z}X_p$ | $80+80\varphi$ | 2 |
| Central plane | $\sum X_p$ | $1728$ | 2 |

For each row $A^3=-r^2 A$ and $-\operatorname{tr}A^2/r^2$ gives its rank. The pairwise products vanish, so the ranks add. Even turning off the central drive gives rank six. With inputs at slots **1, 2, 4**, the unnormalized colour command alone has squared volume $50+50\varphi$. The other two commands cannot cancel these orthogonal colour outputs. The actuator’s twelve independent settings count commands. These ranks count independent changes **from one command**.

Ordinary payments record a gateway and apply no such matrix to matter. The [relay control](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L681) reproduces the tested payment books without a reversible response. The [two individually addressed captures](../coverage/central/addressed_pair/README.md) report all nine setting pairs even under ordinary paid steering. Neither identifies a coherent response relative to an idle arm.

## Controls and what would close OW-01

| Joint pulse spectrum on the proposed matter sector | $D_3$ | What changes |
|---|---:|---|
| $1,0,0,0,-1$ | 0 | The derived trace-balanced case |
| $1,0,0,1/2,-1/2$ | $1/16$ | Allowing rank three gives two colourless half charges in the weak pair. The weak unit standard has changed. |
| $1,0,0,0,-1,1/2,-1/2$ | $5/8$ | Adding two singlets preserves the electron unit, the original five levels and trace balance. The extra half charges are detected. |

Adding half the identity to the five-level generator preserves every within-arm transition frequency and changes the absolute charges. An idle reference must detect a common phase as well. These controls test the proof’s hypotheses. They describe possible responses, with no claim of a physical split.

**First open measurement.** Establish a reversible, phase-sensitive response on the same prepared matter as the electric probe. Match both arms, the reference phase and the time interval on Ada’s clock. Test whether changing only the source schedule can counterfeit Bea’s signal, as in the [signed-source control](../coverage/event_balance/portable_charge/ternary/pickup/README.md). A single independent third change would reject this particular two-direction explanation.

**Remaining scope.** Identify $W+Z$ with the independently measured electric action and its weak unit with the electron. Prove the covered elementary responses generate every individually isolatable product, including selective separation branches, and that each isolated product has zero triality for the whole-unit claim. A rank bound on one sample could miss the added singlets. Once these premises hold, no attempted charge split is required. The [direct electric-turn argument](../coverage/TURN.md) offers an independent route.

Run `python3 -IB check.py` in the reference NumPy environment. From the repository’s Lean directory run `lake env lean ../model/candidate_laws/level_indexed_repair/openwave/charge/rank_two/RankTwo.lean`.
