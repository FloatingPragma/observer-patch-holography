# A return test on the two recorded arms

**Can observer 32670726 prepare port 0, follow one arm and undo the other, and recover port 0 every time?** With the [installed response](../../../../PORTS.md) acting reversibly on the traveller at exposure $1/4$ per contact, every alignment in the two menus below leaves more than **3.48%** of the squared response outside that port. This is a conditional prediction. The receipts establish which commands to test. They leave their action on the same traveller open.

On a prepared complete Level 202 sphere, a [clocked receiver](isolated_receiver/README.md) has the same complete timing record on both three-contact arms for all three physical incident doors. A delayed admission crosses the shutter. The source and arm can each be disclosed separately. Testing the installed forward response on a prepared coherent mode remains open.

A [three-input test](BLIND.md) dispenses with the return trip. Y tries to identify a randomly chosen input using only the received mode. With six exposure settings and no separate report of the path, even a detector optimized for both arms must sometimes fail.

## 2a · One port, two arms, one comparison

Call 32670726 X and 32670751 Y. For every one of the 54 joint releases in the [two-input experiment](../../charge/loop/README.md), match the payer, recipient and payload at both ends. Read each local side in its own marked chart. A receiving slot in a priority queue is distinct from the physical side. [Tickets](../../charge/loop/books.json.gz) · [Reader](check.py)

| X to Y via | Issuing ports | Receiving ports in flight order |
|---|---|---|
| 32670723, 32670744 | 0, 0, 1 | 1, 7, 7 |
| 32670725, 32670748 | 1, 7, 1 | 1, 0, 1 |

Both arms were paid in each run. The following experiment would require **new** controls. Prepare a calibrated sharp input $e_0$ at X. Let $L,R$ be the two lossless transports to Y in the order of the table. Apply $L$ and then the independently established inverse of $R$. Read the returned port in X's preparation frame. Date the input and the return on X's own clock and match the turnaround at Y by receipts. A payment in reverse order alone does not implement an inverse.

For a payment through port $a$, apply $E_a=\exp(D_a/4)$ followed by a proper turn carrying the payer's axes into the receiver's. We test two uniform conventions for the destination of $a$. Each permits five turns per contact and $5^6$ choices around the circuit. The off-port fraction for $W=R^\mathsf{T} L$ is $1-|W_{00}|^2$. The table encloses its **minimum** over the indicated menu. Calibrating the individual turns can narrow the range.

| Destination in the local receiving chart | Choices | Minimum off-port fraction | Largest $\mathrm{tr}(W)$ within $10^{-6}$ |
|---|---:|---:|---:|
| Incident port | 15,625 | (0.034826, 0.034827) | 12.743388 |
| Antipode of the incident port | 15,625 | (0.174103, 0.174104) | 12.233315 |

A common change of basis at Y cancels. At X the input and analyzer must turn together. No unrestricted unitary changes between payments, per-link switches of convention, or unmeasured extra interactions are included. With pulses off, require the two arm alignments to agree end to end to isolate the pulse effect. **273** choices in each menu meet this stronger condition and give exactly zero off-port response with pulses off. Applying either arm and its own inverse gives zero as well. Hold the incident preparation, work and detector dwell fixed. Count losses separately. With ideal complete detection, the Born rule and independent resets, 85 returns all to port 0 would have probability below $0.9652^{85}<0.05$ in either pulsed menu. This sample size is a forecast. Real error and leakage bounds would have to enter the test.

[Exhaustive check](frames.py) uses the rational Taylor bound below. Each single-pulse entry is replaced by an integer in units of $10^{-11}$ with error at most $5\cdot10^{-11}$. All products thereafter use exact integers. The operator error in six factors is at most $(1+65\cdot10^{-11})^6-1$ by orthogonality. This bounds each return amplitude, and thirteen times this bounds the trace error.

## What a scalar phase misses

The two signed cycles in every $D_i$ have zero row and column sums in the twelve port coordinates. Write $s=\sum_{i=0}^{11} e_i/\sqrt{12}$. Every $D_i$ sends $s$ to $\sqrt{12}e_{12}$ and $e_{12}$ to $-\sqrt{12}s$. Proper turns fix both. Equal total exposures therefore agree **exactly** on this plane, even with different turns. The relative operator fixes the plane.

More generally, every infinitesimal scalar character of the installed Lie algebra assigns the **same value** to all twelve $D_i$. All brackets have coefficient sum zero. The simple brackets include differences $D_j-D_k$ along a connected graph of 30 unordered pairs, checked over both exact coefficients. These span the full eleven-dimensional sum-zero space. Any linear functional killing brackets thus depends only on the sum. Global periods, normalization and the traveller's coupling are separate inputs. An independent phase on physical bonds could still have nonzero circulation. The actual [hand increments](../../charge/loop/README.md#what-could-make-the-two-assignments-interfere) telescope to zero around this circuit.

## Why testing the arms separately can fail

Consider a **different** calibration which simply identifies all axes at every step. Then $L=E_1 E_0^2$ and $R=E_1 E_7 E_1$. Their spectra agree for every common exposure. A proper face turn sends $(0,1)$ to $(1,7)$, taking $L$ to $E_7 E_1^2$. Conjugating this by $E_1$ gives $R$. Nevertheless at exposure $1/4$ the squared transfers from $e_0$ to $e_1$ are respectively 0.02391908 and 0.00420224. The common last pulse cancels from $W$ and $6.78143089 < \mathrm{tr}(W) < 6.78143090$.

For a phase-locked balanced comparison with uniform internal input $I/13$, the bright-output probability would be $(1+v)/2\simeq 0.760824$ with $v=\mathrm{tr}(W)/13$. Comparing the two assignments at fixed input-output pairing instead gives $W\otimes W^\mathsf{T}$ for two independent copies, hence $(1+v^2)/2$, about **0.636059**. This assumes coherent equal weights, no additional relative phase, identical unobserved records of the alternatives and a Born analyzer. Complete dephasing gives $1/2$ in either case. Only the assignments differ in the second test. Both paid paths are present. The books supply no such preparation or analyzer. [Which distinctions a handoff retains](../../../port_memory/README.md)

## Exact certificate and a measurement to distinguish command order

Two adjacent commands generate the entire installed Lie algebra, for each of the 60 oriented adjacent pairs. This reduces the number of independently reversible commands the apparatus would need. Let $D_i$ be the installed generator at executable port $i$. A word is a right-nested bracket, so $010$ means $[D_0,[D_1,D_0]]$. The installed identity $[D_i,D(v)]=D((D_i v)_{0:12})$ gives the coefficients of each successive bracket. Coefficients belong to $\mathbb Z[\phi]$, with $\phi^2=\phi+1$. Substituting $\phi=4$ modulo 11 preserves this relation.

| Commands | Twelve independent words, in column order | Determinant modulo 11 |
|---|---|---:|
| 0 and 1 | 0, 1, 10, 010, 110, 0010, 1010, 1110, 00010, 10010, 01010, 01110 | 9 |
| 0, 1 and 7 | 0, 1, 7, 10, 70, 71, 010, 110, 710, 170, 770, 1010 | 9 |

The determinants prove real linear independence. Closure of the installed response bounds the dimension by twelve. Two commands need a word of length at least five. Through length four there are at most two original commands, one simple bracket, two triple brackets and three independent quadruple brackets, by antisymmetry and Jacobi. A duplicate-command control makes every bracket vanish. The existing rank-11 control instead duplicates a *non-gateway* command. It leaves both actual gateway matrices, and therefore every composition of **those two matrices**, intact. Closure establishes that the twelve response directions are accessible. Assigning a particular non-gateway command to its proper direction still needs a direct comparison or an independently established covariance and labeling.

The first bracket already makes a signed prediction,

$$[D_1,D_0]=D_5-D_7,\qquad [D_1,D_0]e_0=-2e_1+e_{10}+e_{11}.$$

For a finite test, prepare coordinate $e_0$, use exposure $t=1/4$ in installed units, and apply in chronological order $-D_0,-D_1,+D_0,+D_1$. The resulting matrix is $C=e^{tD_1}e^{tD_0}e^{-tD_1}e^{-tD_0}$. A separately calibrated analyzer of coordinate $e_1$ should read

$$0.01377993294 < |\langle e_1,C e_0\rangle|^2 < 0.01377993302.$$

The control $-D_0,+D_0,-D_1,+D_1$ has the same four signed commands and gives zero. The bound uses exact rational pairs for $a+b\phi$ through Taylor degree 18. Since $\|D_i\|_F^2=24+10+10\phi^2<64$, at $t=1/4$ a single omitted tail has norm less than $\delta=8\,2^{19}/19!$. Orthogonality of the exact exponentials bounds the four-factor error by $(1+\delta)^4-1$. This is a squared response of the installed carrier. Interpreting it as a detection probability requires the corresponding preparation and measurement rule. Opening a list of issued tickets gives neither observable.

For a physical test, enroll the retained preparation, two independently reversible commands and a separate analyzer before the run. Match the arrival ticket, incident work, detector dwell and calibration in the two arms. Include command-with-inverse and blank controls, and ensure no controller uses the arm label to choose an output. A difference in issue order can remain in an append-only notebook. A held analyzer response to the commutator tests more than the earlier tickets being different. Measuring this one response would test the first noncommuting operation. Verifying the full twelve-direction identification also requires the bracket and covariance relations on the same observable carrier. [Published current-algebra theorem](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L394) · [Native handoff and inequivalent coherent extensions](../../../port_memory/README.md)

## What the electromagnetic theorem would ask a second detector to see

The algebra alone leaves electromagnetic propagation open. Under the electroweak theorem's vacuum, coupling and action hypotheses, the stabilizer is one line and the gauge mass form vanishes on the photon direction $(0,0,g',g)$. The central equal-push direction of the twelve-port algebra has a different definition. Identifying the propagating mode with the photon requires the physical symmetry action and its unbroken combination. [Exact stabilizer](../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean#L327) · [Photon mass-form consequence](../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean#L544)

There is a finite, non-optical discriminator in the published temporal Maxwell fixture. Its twenty oriented triangular faces share thirty seams. Write $C_f$ for the signed face–seam incidence matrix. The fixture sets $A_0=0$, $A_1=C_f^\mathsf{T}e_0$, with scalar potential and current zero. The magnetic reading is $B_n=C_f A_n$. On this specified preparation, Faraday’s kinematic identity fixes the first change once the initial electric circulation is known. Source-free Ampère evolution imposes a further prediction at the next step. [Committed incidence](../../../../../../../Lean/Screen/LocalFaceMaxwellAction.lean#L48) · [Field definitions and Faraday](../../../../../../../Lean/Screen/TemporalMaxwellEvolution.lean#L90) · [Source-free fixture and propagation](../../../../../../../Lean/Screen/TemporalMaxwellEvolution.lean#L532)

| Formal magnetic reading | Face 0 | Faces 1, 2, 5 | Faces 3, 4, 6, 7, 8, 9 | Other ten faces |
|---|---:|---:|---:|---:|
| $B_0$ | 0 | 0 | 0 | 0 |
| $B_1$ | 3 | −1 | 0 | 0 |
| $B_2$ | −6 | 4 | −1 | 0 |

The last row follows from $A_2=2A_1-C_f^\mathsf{T}C_fA_1$. A comparison history frozen at $A_1$ preserves the whole first-step table and obeys the kinematic Faraday identity for its own electric field. It predicts $+3$ on face 0 and $-1$ on face 1 at the second step. Reversing the oriented input reverses every sign. A pure vertex gradient gives zero circulation on every face. These are independent comparisons once observers have calibrated an oriented seam reading and a separate face-flux probe on the same excitation. Defining both readings by adding the very same paid words would only check the incidence arithmetic. A source-free interval and a correspondence between formal steps and named observers' clocks are additional physical premises. A test still needs a native Level 202 face-flux observation. No physical speed follows from the table. [Required theorem hypotheses](../../../../../../../Lean/Screen/TemporalMaxwellEvolution.lean#L455)

For X’s one-port outcome the return apparatus can be calibrated without implementing a full inverse. A right-arm self-return suffices with a sharp rank-one analyzer and exhaustive lossless detection. Eleven complementary physical port standards give a finite-error bound for a detector with losses. [What the return apparatus must demonstrate](return_test/README.md)

## Replay

From this directory run `python3 -I -S -B check.py` for the exact certificate, the finite pulse bound and the face table. Run `python3 -I -S -B frames.py` to bound all 31,250 alignments. Use `python3 -B check.py --installed` to compare both exact coefficients of every entry against the installed NumPy matrices, verify all 144 exact bracket identities, and check the first bracket over the original coefficient ring. [Independent calculator](check.py)
