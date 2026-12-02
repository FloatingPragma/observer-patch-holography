# A native relative central turn on the joined triangle

Three simultaneously active joined seams, two changed written collars and a held weak determinant give a reversible relative phase on the carried code. The phase changes a joint code-reference read at matched clock records, and all three stocks stay in their original custody. The same operations with gauge-neutral witnesses admit only this relative scalar direction on one carried stock. [Exact replay](native_witness.py) · [Complete outcome weights](native_witness_records.json)

## Read the determinant through the written collar

Use the joined seven-level write on the actual carrier triangle $(0,1,5)$. Prepare its two load-one witness sites as the weak determinant $\omega=(|\uparrow,\downarrow\rangle-|\downarrow,\uparrow\rangle)/\sqrt2$. This ray carries the charge of the joined double. Prepare the even and odd coin collars

$$
m_\pm=\tfrac12\sum_{d=\pm2} \bigl(|0,d\rangle\pm|1,d\rangle\bigr).
$$

Both collars are even under reversal of $d$. The actual write sends the symmetric double-vacuum pair to $m_+\otimes\omega$. Its output factors, so preparing this collar uses no oriented colour or weak axis. Enroll the prepared collars and witness stocks before the comparison. The $m_-$ control is a separately supplied collar preparation.

The replay takes the overlap of each of the 49 blank write columns with each of the 25 two-stock code words and the prepared collar. The only overlap for $m_+$ lies on $\omega$ with the symmetric double. The $m_-$ overlap vanishes. In the even reversal block the recorded memory generator gives $32$ before conjugation by the echo, with generator zero on the blank collar. The echo exchanges the symmetric double with the $m_+$ determinant line and leaves its written complement intact. The two exact restrictions of the joined free generator on the declared written states are

$$
H_+=32(I-P_\omega),\qquad H_-=32I.
$$

Each restricted subspace is reducing. Every declared two-stock input keeps the same collar through its free dwell. [Joined echo and write](README.md#write-and-transfer)

## Matched clock and carried-stock comparison

Enroll a carried code at port 0 and $\omega$ between ports 1 and 5. All three triangle seams act. The witness seam keeps its $m_+$ collar in all arms. The two carried-stock seams both have $m_+$ in the bright arm and $m_-$ in the dark control. Other triangle-adjacent contacts are parked. The source includes the held conjugate reference and the clock preparation.

Writing the carried stock as $a$ and the witness stocks as $b,c$, the map $E:x\mapsto x_a\otimes\omega_{bc}$ is isometric. The bright sum on its 125-dimensional three-stock domain obeys

$$
(H_{ab}+H_{ac}+H_{bc})E=E(64I-16P_{\rm weak}).
$$

The witness term vanishes on $E$. Both active determinant projectors vanish on a colour input. On a weak input their sum gives $E/2$. The dark generator reduces to $64I$ on the same embedding. The exact check covers all five code columns, so arbitrary untouched reference correlations and the original witness determinant are retained. It holds for the joint action on the declared triangle, without summing outcomes over unsuccessful outputs.

At exposure $\pi/32$, the bright arm gives $I_3\oplus iI_2$ and the dark arm gives identity. Prepare the equal colour and weak reference-tagged superposition $(|c,\bar c\rangle+|w,\bar w\rangle)/\sqrt2$. The receiver distinguishes the two relative signs $(|c,\bar c\rangle\pm i|w,\bar w\rangle)/\sqrt2$ and retains the orthogonal outcome. The bright arm gives weights $(1,0,0)$ and the dark arm gives $(1/2,1/2,0)$ on those records. The finite family gives plus weight $(1+\sin 16t)/2$ against the same matched dark reference. The slope at zero is $8$.

A separate blank one-load seam $(2,3)$ runs under the same joined law for the same exposure, independently of the triangle and the held reference. The two fresh clock cohorts use the symmetric and antisymmetric address modes with real and imaginary relative launch phases. The left click weights are $(1+\cos t)/2$ and $(1+\sin t)/2$. These records match across the two triangle arms. The receipt keeps both clock addresses and all three terminal detector weights. This is a local elapsed comparison with a prepared clock. Its schedule supplies the confinement of the triangle and clock edge.

## Which native directions the records certify

The complete common load-preserving write-frame symmetry is $U(3)\times U(2)$ with the vacuum fixed and the determinant phase on the double. The native echo, every constituent free seam term and the measured load and contrast flags commute with this common action. A stock in a vacuum or double ray, or a witness determinant, is invariant as a density operator. With these preparations, each recorded branch induces an equivariant channel on the carried stock. Products, coarse-graining and adapting to such records preserve equivariance. This also holds when more covered seams act simultaneously, because their generator sum commutes with the same action.

For a reversible branch proportional to a unitary channel on the entire carried code, equivariance implies the unitary commutes with the common action up to a scalar character. The determinant on the five-level code makes that scalar a fifth root of one for every frame element. The connected common group then forces that scalar to be one. The two summands are inequivalent irreducibles, so the unitary is scalar on each. A held reference on fixed load can distinguish their relative phase. The triangle attains that one-dimensional bound for the declared neutral comparison and proves the finite implication through an actual joined dwell. The other colour and weak directions require an oriented operation.

For a distinct control, supply a single polarized weak-up stock at one end of a bright seam instead of the gauge-neutral determinant. Read the marker in its supplied oriented frame. At exposure $\pi/64$ the weak-down input retains the original marker with amplitude $(1+i)/2$, apart from the common phase. It goes to the other marker outcome with amplitude $(1-i)/2$ and exchanges the active weak index there. The relative-sign read on an equal weak-up and weak-down reference pair gives joint weights $(5/8,1/8,0)$ on the original marker and $(0,0,1/4)$ on the changed marker. This resolves a noncentral distinction with an oriented preparation. Keeping the changed-marker outcome shows why this finite operation does not give a reversible five-level turn with the marker returned.

There is a separate bound on a deterministic use of a polarized witness. If it is the only orientation input to an equivariant instrument and the carried code undergoes an exact unitary, any nearby common rotation of its finite-dimensional pure program state has nonzero overlap with the original. Preservation of inner products by an isometric dilation gives this overlap times $I$ equal to the overlap of the unused outputs times $V^*V_g$, where $V_g$ is the code turn with the rotated program. A unitary output on the code makes the unused output independent of the input code. Thus $V_g$ differs from $V$ only by a scalar near the identity. This also holds throughout the connected common group. An exact deterministic oriented turn needs another source of orientation in the instrument, a restricted set of frames, or a different comparison with explicit branch weights.

The test supplies the native relative centre on a prepared invariant apparatus, extending the single-load null. With declared oriented banks, the two-bank service supplies all twelve directions on the successful-return menu and preserves the carried reference on that branch. [Two-bank service](PROGRAM_TURN.md) · [Matched-clock one-load control](CURRENT_EPOCH.md) · [Proper chart and carried-frame comparison](RECHART.md)

From the RER root, run the frozen exact replay.

    python3 -B -m model.experiments.joined_seam.native_witness --check
