# The local comparison instrument

**1 and 2a · Duet's active L0 grammar.** A successful load offer balances its two inputs, an odd unit has a conditionally fair destination, and every branch conserves the declared price and load–flux ledger. The readiness, work and phase readings define a complete local instrument on each declared comparison code. A receiver sees a source change after two linked comparisons. Changing a disjoint input changes its own detector but leaves that receiver's comparison unchanged.

[Executable](instrument.py) · [Receipt](instrument.json) · [Specification](../SPEC.md) · [Framework requirements R3, R10 and Q2](../../../candidate_laws/REQUIREMENTS.md). From reverse-engineering-reality run

~~~sh
.venv/bin/python -m model.candidate_laws.duet.quantum.instrument
~~~

The numerical controls evaluate finite detector probabilities on named settings and positive conditional branches. The algebra below gives normalization on the whole declared input space. The [settled pulse history](../openwave/HISTORIES.md) distinguishes comparison records from the order used to replay them.

A [work measurement from two local counts](WORK_CLOCK.md) uses the receiving phase answer to distinguish portable balances. It also bounds the phase coherence that survives the questions.

## Conservative writes and fair ties

For incoming loads \(a,b\), let \(s=a+b\) and \(o=s\bmod 2\). The first endpoint's output is \(x=\lfloor s/2\rfloor+o c\), with bit \(c\) from the signed setting. The other output is \(y=s-x\). This minimizes \(|x-y|\) over allowed output pairs of sum \(s\). The load score \((a-1)^2+(b-1)^2\) drops by two on a vacancy–double repair and is unchanged on quiet and odd comparisons. The signed seam gain is \(f=x-a\). Sending \((a,b,e,c)\) to \((b,a,-e,1-c)\) exchanges the outputs and reverses \(f\). The opposite turns and link phases use the same endpoint conventions. Each home retains its own analyser when the order of describing the two endpoints is reversed.

The proposal distribution chooses the kind and address before a fair bit. For each load address its two settings have equal proposal weight. Given the earlier records and that address, readiness depends on the partners' carried stores and hands. The readiness filter precedes the signed turn and uses no bit. Admission tests the reserve floors of **both** balanced alternatives. It therefore has the same probability for the two bits, even after conditioning on the successful readiness and affordability needed for a write. This proof uses the supplied independent proposal and detector draws. It applies before later work or phase results are selected. The receipt exhausts nine incoming pairs and both settings on a blank seam, with endpoint reversal and asymmetric reserve labels.

At the floor, the odd input \((0,1)\) exposes the necessity of the guard. The unchanged alternative can pay and the moving alternative cannot. A guard using just the selected setting would admit only the unchanged result and bias the accepted odd writes. The native law refuses both. A rule that keeps the odd unit home whenever offered would also fail the conditional fair-destination test.

In half-units, each admitted load branch pays twice its endpoint's change of load score and one copy of the change \(\Delta e^2\) from that endpoint's applicable reserve. On transfer, the stock exchanges before the local load costs are computed. Summing gives zero change of
\[
E_2=\sum_i Q_{2,i}+2\sum_i(a_i-1)^2+2\|e\|^2 .
\]
The electric update \(e\mapsto e+f\) on one oriented seam adds \(+f,-f\) to the divergence at its endpoints, equal to the change of load. A face release along its cycle \(c\) fixes the divergence, since \(Dc=0\). It releases exactly \(2|c^\top e|-\|c\|^2\) units of field price and credits that amount to the named payee. The reserve offer trades one half-unit with no load or flux change. Waits, blocked comparisons and stable faces preserve the integer ledger. The face test starts with a blank comparison and with an actual five-edge vacancy circuit. It checks all five payees and all 32 readiness patterns in each case. The seam check includes an electrically live reverse exchange. Both reserve directions and the empty-donor control are exercised.

For hand score \(g_i\) the complementary store label is \(Q-g_i\). Each input and output logical sector therefore encodes \(g_i+(Q-g_i)=Q\), including superpositions and the sharp receiving read. The transported code can be represented by the embedding \(J_Q|i\rangle=|i,Q-g_i\rangle\). A declared logical branch \(K\) from \(Q\) to \(Q'\) lifts to \(J_{Q'}KJ_Q^\dagger\) on that comparison sector. Conservation is a statement of the declared integer and code ledgers. The implementation supplies the register operations and detector effects. Physical implementation of their joint controls and the energy cost of external memory reset lie outside that statement.

## Complete public effects on the native code

For a fixed offered comparison write \(R,W\) for the per-home ready and wait Kraus matrices. Since a store label \(B\) is nonnegative, their effects are positive and
\[
R^\dagger R+W^\dagger W=I.
\]
On several participating homes the readiness Kraus matrices are the corresponding tensor products. If a home waits, the later action is identity. If all are ready, the admitted load comparison has one joint unitary. Its factors are the strict doublet sign where present, opposed port turns, and a transported swap with conjugate link phases where the load moves. All are unitary. A blocked or bookkeeping branch has identity action on the logical hand after the readiness filters.

Each receiving work effect is \(F_k=(1-\mu)I/3+\mu\Pi_k\), for the three score groups, with branch \(\sqrt{F_k}\). The three effects sum to identity. Each receiving sharp phase analyser is an orthonormal five-outcome resolution, with branch \(P_j\). Therefore the complete later effect on that hand is \(\sum_{k,j}\sqrt{F_k}P_j\sqrt{F_k}=I\). This also holds when the two receiving hands are entangled by the strict sign. Conditional sharp readings at both ends leave product rays, so the executable can retain one ray per home on ordinary product preparations. The comparison executes in the stated order. Each readiness pattern ends in a complete set of local outcomes, and summing over those patterns gives \(\sum_\alpha K_\alpha^\dagger K_\alpha=I\), for any admitted price, setting and active branch.

The reader forms the Kraus matrices and checks their effect sums. It then compares a normalized coherent input against the actual executable's local probability and retained ray on one positive later branch per readiness pattern. The strict all-ready branch sums all \(3^2 5^2\) possible subsequent work and phase outcomes. For five-home faces it checks the complete diagonal effect and each native positive filter without materializing a dense five-hand channel.

At home 0 the binary ready effect agrees in the load and reserve contexts, after summing every subsequent branch. On the same two-score preparation its probability is **0.87494571**. Splitting the answer into partner ready and partner wait gives **0.74197712** and **0.13296859**. The operator equalities also hold with every accessible preparation on the declared code. Squaring probabilities and renormalizing separately in each context makes the coarse and refined versions differ by **0.00676583**. This is a control for additivity and context agreement. The law supplies the Born weights \(\operatorname{tr}(\rho K_\alpha^\dagger K_\alpha)\); the test establishes their compatibility on this native family. It gives neither an operational derivation of these weights nor closure on the whole effect domain required by the [finite representation theorem](../../../../Lean/EventAlgebra/FiniteBuschGleason.lean).

## Which correlations can survive a completed comparison?

For each of two disjoint regions let a choice between two local tests
give a binary answer. Include every outcome, with a fixed convention
for waits. For an effect $0\le E\le I$ the mean sign operator
$A=2E-I$ is a self-adjoint contraction. The matrix

$$
\begin{pmatrix} A & \sqrt{I-A^2}\\ \sqrt{I-A^2} & -A \end{pmatrix}
$$

is a self-adjoint involution. Use the same extra two-dimensional
space for both settings at one region and separate spaces for the
two regions. Compression to the first component at each end
recovers each cross correlation. Opposite ends commute, so the
[finite CHSH bound](../../../../Lean/EventAlgebra/Tsirelson.lean#L220)
on these involutions bounds the original four-term combination by
$2\sqrt2$. This is a consequence of the supplied trace rule.

There is a stronger restriction on the executable's product
preparations. Condition on the complete common past before choosing
the settings. A quiet turn and a transfer preserve product hands,
possibly with their owners exchanged. A strict comparison can create
a joint phase. Its two sharp rank-one answers leave a product again,
for every recorded branch. Readiness and reserve or face actions
also preserve this property. Induction gives a mixture of products
after any completed comparisons when past records are hidden.

Take independent later settings and keep the two laboratories
disjoint through readout. Include all shared randomness independent
of the settings in the common past. For one past, write $a_i,b_j$
for the two local conditional mean signs, of magnitude at most one.
The cross mean factors, so

$$
|a_0(b_0+b_1)+a_1(b_0-b_1)|
\le |b_0+b_1|+|b_0-b_1|\le2 .
$$

Averaging preserves this bound. A joint detector at a single
[strict event](../openwave/STRICT.md) can still witness coherence
before projection. Its two participants interact and its calibrated
work score can exceed one in magnitude. That detector does not
constitute the two later independent laboratories in this argument.
The bound leaves open other physical identifications of laboratories,
and it gives no independent derivation of the Born weights.

## Locality of readouts, addresses and stopping

For any input with a disjoint reference, summing the complete local comparison gives that reference's initial marginal, since the adjoint local channel fixes identity. As a numerical check use an entangled hand-pair/reference vector with coefficient matrix \(I_{25}/5\). The remote marginal is \(E^\top/25\) for a local effect \(E\). Checking all its entries checks the full basis of reference observables. If one keeps only both-ready results the conditioned marginal changes by as much as **0.00675551** on this control. Those selected results require access to the local outcome flag.

Each load comparison touches both endpoints and the shared seam price. Each face comparison touches the face homes and its incident cycle edges. A reserve comparison touches both payers. Induct from the complete event predecessors, including every participant that reads a store or whose readiness can veto a branch. Retain any earlier turn, transfer, field update, or preparation through the hand and ledger it writes. A face release that affected a later seam is a predecessor at its endpoints. No within-comparison substep accesses an additional address. The global ledger checks in the executable assert invariants on admitted inputs and do not choose the next operation.

Under the supplied independent lottery there is no consultation of mutable records to choose an address or setting. Thus the same proposal inputs and the same relevant predecessor records give the same next detector distribution. A local deadline based on those records, including its own waits, belongs to that cone. Versioned delivery can bring more predecessors into a later comparison, at their stated delivery links. A whole-sphere analysis stop, or a scheduler that consults an undisclosed remote register, would need its own locality proof. [Adaptive scheduling and consultation](../../../../Lean/ObserverPatchHolography/Locality/AdaptiveScheduler.lean).

The L0 control checks 64 proposal draws for agreement. A separate control executes three prescribed comparisons. A disjoint 10–11 contact changes its own ready probability from **0.82902912** to **0.97640983** when the preparation at 10 changes. It leaves observer 2's phase outcome 4 at **0.17472617** at the end of the matched odd 0–1 and strict 1–2 comparisons. Changing the signed upper input at 0 inside that two-comparison dependency cone changes the same probability at 2 to **0.82527383**. Both endpoints' actual phase labels and preceding comparisons determine the named read. The conditional test checks neither a common elapsed-time standard nor a space-time propagation speed.
