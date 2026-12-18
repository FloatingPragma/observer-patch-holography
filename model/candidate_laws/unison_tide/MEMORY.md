# What must the observer keep?

**1 and 2a · Finite comparison at a stated resolution.** Use the L1 and L2 preparation without a launch, with a timeout at 256 active writes if the stop has not arrived. All 16 archived trials stopped by write 247. A truncated quantum instrument with **1,180 qubits per corner** suffices to approximate the joint binned reports, sign outcomes, decisions and failure flags to less than \(2^{-40}\) trace norm. This is a conservative existence bound. The simulator uses the ideal Gaussian sampler in floating point. The bound supplies neither an implementation of that many qubits nor an unlimited-history guarantee.

## Controller

Write each heat value at age j as an integer divided by \(\sqrt{10}\,30\,42^j\). At the opening multiply the incident sum of \(7X_f^2-2\) by 30 divided by the degree, five or six. At each further step add the integer at the corner to those at its neighbours and multiply by 42 divided by one plus the degree. The numerator magnitude is at most \(150\,42^j\), by convexity. For \(0\le j\le255\) it fits in 1,384 signed bits. Eight bits suffice for the active index before the cap. Temporary storage for an update, gate synthesis and copies of the records are separate costs. This is one sufficient representation. A corner with access to the delivered opening can recompute a share without retaining its sequence. Unbounded exact rational precision costs more as the history grows.

## Same bins on the same preparation

Use [the finite binned instrument](../unison_dwell/MEMORY.md#the-instrument-being-approximated) with the opening edge mean and standardized contrast, closing edges, both pins and the rate. Retain tails and zero as a contrast boundary. The extra busy splits can be kept unused. Set \(V_i=m^2\) in both pin phase coefficients, keep the arithmetic mean on each edge and the share d in the rate drift. Use the Tide hand advance and no rate decisions. The independent allocation signs still determine the repair path and stop. Condition on them and the opening. On that path each current operator is fixed by the controller above.

The proof needs a change because Tide can have \(d<1/2\). Keep the [partial-layer estimates](../unison_dwell/MEMORY.md#adaptive-energy-estimate), valid for all \(0\le D\le I\). In the scaled variables \((4x,p)\), a partial shear costs at most two. The three additive RMS bounds are 130, 21 and 19. The new stiffness obeys \(0\le K\le G^TG+m^2 I\), so \(\|K\|<25.55\). The full coherent step has matrix
\[
 \begin{pmatrix}
 I-h^2 DK/2 & 4hD\\
 -(h/4)(K-h^2 KDK/4) & I-h^2KD/2
 \end{pmatrix}.
\]
The first diagonal block is \((I-D)I+D(I-h^2 K/2)\). Each row is a convex combination, and the second matrix is a contraction. Squaring and summing bounds its norm by \(\sqrt2\). The other diagonal block is its transpose. Since \(0\le h^2 K^{1/2}D K^{1/2}/4\le I\), the lower off-diagonal norm is at most \(h\|K\|/4<2.13\). The upper one costs at most \(4/3\). Thus the full matrix costs less than four. No reciprocal share occurs.

From initial RMS norm \(e<65\), a full pass gives at most \(4e+581\). Consequently \(e+300<365\,4^{256}<2^{521}\) on pass boundaries and the intermediate RMS norm stays below \(8(e+300)<2^{524}\). Mean total occupation is below \(2^{1048}\). With \(k=2^{1180}\) levels per corner each ideal local projection fails with probability at most \(2^{-132}\) averaged over prior readings. Use the same flagged replacement, thermal truncation and telescoping as in [the binned error bound](../unison_dwell/MEMORY.md#total-error-and-record-size). With at most \(493056\) insertions and at most 162 corners the trace error is at most
\[
 324\,2^{-k}+3\cdot493056\,2^{-66}<2^{-40}.
\]
The same bound applies after classical delivery. It concerns the specified bins. Continuous likelihood ratios, conditioned rare paths and the cost of generating every calibrated real gate to a desired precision need separate estimates.
