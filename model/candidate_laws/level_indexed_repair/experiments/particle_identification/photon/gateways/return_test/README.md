# How much of the return apparatus must be calibrated?

Observer X (32670726) can test the predicted port reading without establishing that the return apparatus implements the full inverse of the right arm. **One self-return calibration suffices if X already has a sharp rank-one port readout and a lossless unitary return with exhaustive detection.** A broader test uses the twelve physical port inputs on the right arm and admits loss or an irreversible return. Both conclusions describe the supplied finite port model. The native flights give the commands on the two arms. An actual calibrated port measurement on their transported signal remains open. [Recorded arms and forward response certificate](../README.md)

Let \(r=R e_0\) and \(l=L e_0\) be the normalized forward outputs at Y. The [integer-interval calculation](../frames.py) gives \(d=1-|\langle r,l\rangle|^2>0.034826\) on the incident-port menu and \(d>0.174103\) on the antipodal menu. This uses the installed reversible pulses, exposure ¼ on the same traveller, the tested alignment menus and their transfer to the experiment. Each trial starts with the same preparation and the same downstream settings. X records the launch and the returned port on its own clock. Lost or unresolved trials need an independently closed observation window and count in the denominator.

## 2a · One right-arm calibration

Count all outcomes complementary to port 0 in this first test. If a portion can leave through an unobserved channel, an independent upper bound on that loss must be subtracted to forecast actual off-port clicks. For an unknown unitary return V and an ideal sharp port 0, put \(w=V^*e_0\). If the right-arm standard always returns to port 0, then \(|\langle w,r\rangle|=1\), so \(w\) and \(r\) agree up to phase. X's off-port probability on the left arm is exactly \(d\). The other twelve rows of V may be different from those of the inverse. This also explains which part of the original proof the calibration replaces.

If the right-arm standard misses port 0 with probability at most \(e\), the left-arm off-port probability is at least

\[
\left[\sqrt{d(1-e)}-\sqrt{(1-d)e}\right]_+^2 ,
\qquad [z]_+=\max(0,z).
\]

For a certified error of at most 0.1%, the two menus still predict more than **2.416%** and **15.078%** off-port, respectively. These are conditional forecast thresholds. A finite right-arm calibration needs an uncertainty bound on its error.

## A calibration that allows losses and a destructive readout

Suppose the common return and detector have one stable quantum measurement effect E for the recorded outcome “a port other than zero clicked.” Its positive quadratic response lies between zero and one. All losses and port-zero returns contribute zero to this outcome. The installed response has twelve port coordinates and an auxiliary coordinate. Let s be the uniform unit vector on the twelve ports. Every permitted reorientation fixes s and the auxiliary coordinate. Every pulse generator acts on the plane they span by the same rotation generator. Each arm pays three contacts with the same exposure per contact. Their relative return therefore fixes the auxiliary coordinate exactly. Equivalently, l is orthogonal to the right-arm image of that coordinate. This removes an otherwise necessary preparation from the return calibration. [Forward-plane calculation](../README.md#what-a-scalar-phase-misses)

Prepare the twelve sharp physical port inputs on the right arm. Eleven complement the port-0 standard. Their right-arm images must be orthonormal, and their span together with r must contain l in every degree of freedom seen by the same detector. Distinguishing marks in an additional environment could violate that support condition. Independent access to those eleven standard preparations is still required. The three ordinary paying gateways alone do not supply all of them.

1. Bound the off-port rate on \(r\) by \(e\).
2. On the other eleven right-arm port inputs, bound the **average** rate of port zero, loss or an unresolved trial by \(\beta\). Uniformly enroll those controls and put \(b=\min(1,11\beta)\).

On the span of those eleven controls, the compression of \(I-E\) is positive. Its largest eigenvalue is at most its trace, which is the sum of the eleven measured failure probabilities. Every unit vector \(v\) in that subspace thus has \(\|\sqrt E\,v\|\ge\sqrt{1-b}\). Decompose \(l\) into its component along \(r\) and its orthogonal component. The reverse triangle inequality gives

\[
P_{\rm off}(l)\ \ge\
\left[\sqrt{d(1-b)}-\sqrt{(1-d)e}\right]_+^2 .
\]

With \(e\le0.1\%\) and \(\beta\le1\%\), the two lower bounds exceed **2.102%** and **13.315%**. The sharper rank-one formula uses the fact that the analyzer's total port-zero weight on the orthogonal subspace is at most \(e\). The bound for an arbitrary effect needs the complementary trials. A device that always reports zero passes every port-0 self-return and fails them all. At perfect calibration even a device that measures in the right-arm basis and sends back just the resulting port label gives the target off-port probability. Reading that probability does not establish coherent inverse dynamics.

The preparation of the forward states, their relative overlap and the quadratic detection law are still physical premises for this use of the theorem. Monitoring native grants or supplying a Born sampler would leave those premises open. Run `python3 -IBS check.py` for rational bounds and sharpness controls, and `python3 -IBS ../frames.py` to recompute the forward bounds. [Numerical certificate](check.py)
