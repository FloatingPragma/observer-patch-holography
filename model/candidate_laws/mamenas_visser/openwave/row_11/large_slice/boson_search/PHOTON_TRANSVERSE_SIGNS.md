# Photon polarization tests on the 10M gateways

The active gateway from row 9,322,124 to row 9,322,116 lets a remote reader distinguish prepared transverse linear polarizations. Giving its absorber a calibrated circular reference also separates opposite circular source preparations, with terminal click probabilities of 94.77% and 80.74%. At the center, a different experiment uses the original shared signs to test whether the entire measured signal is a fixed-momentum transverse mode. [Active gateway and polarization controls](#two-transverse-linear-polarizations-on-an-active-link) · [Circular analyzer](#a-receiving-reference-that-distinguishes-circular-polarization)

## The center’s original shared signs

On the ordinary Mamenas–Visser 10M cut, each of the center’s two orientation-sensitive neighbors records more overlap along its own geometric link than a transverse polarization can supply. This test allows any real, circular or mixed transverse polarization, including a different one at every booking. The records identify a rotating triplet orientation. A photon identification through this comparison would require a different field observable or a separately resolved propagating component. [Original signs and replay output](photon-transverse-signs.json) · [Remote orientation calibration](../../../row_29/lean_10m_evidence/README.md#remote-polarization-from-the-original-shared-comparisons)

| Center port → receiving row and port | Aligned dates of 1,000 | Minus signs / shots | Signed overlap | Maximum for transverse input | Lower bound on excess, simultaneous 99% |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3 → 7,940,506 / 0 | 166 | 435 / 1,328 | 0.3449 | 0.1254 | 0.1161 |
| 1 → 7,940,500 / 2 | 138 | 382 / 1,104 | 0.3080 | 0.1227 | 0.0720 |

The center is row 7,940,505. Both ends posted the same eight-shot word at each of 1,000 dates on each link. Reciprocal analyses use those same words once with the reference at the other end. Their excess lower bounds are 0.1014 and 0.0672. At the center’s third gateway the endpoints have orthogonal protected sectors. Every relative polarization gives minus probability ½ there, and the original record has 4,028 minus signs in 8,000 shots. The executable reproduced all 24,000 distinct original center gateway signs. [10M source excerpts](../../../row_22/archive_colour_families/records.json.gz) · [Bounded replay](photon_transverse_signs.py)

## What the neighbors measured

The receiver reconstructs its real unit reference $w_t$ from its registered launch and its own earlier booked rotations. The shared sign measures $s_t=w_t^\mathsf{T}\rho_t w_t$ for the source orientation represented in this analyzer. Its eight-shot estimate is one minus twice the fraction of minus signs. Let $k$ be the unit center-to-center chord in the actual receiver’s chart, computed independently from the two level-202 addresses. For any normalized polarization supported on the plane perpendicular to $k$, $s_t\leq c_t=1-(w_t\cdot k)^2$. Projecting $w_t$ onto that plane gives the maximum, so the transverse control can choose its most favorable polarization separately at each date. [Outward-rounded chord calibration](../../../row_29/emitted_plane/measure.py)

Select dates when $c_t\leq 1/4$, corresponding to a 30° cone around either sign of the chord. The reference is fixed before the eight gateway draws. The gateway turn is identity for every sign count and the signs at the two ends are copies. Under the simulation’s shot model the one-sided Hoeffding margin on the signed mean is $\sqrt{2\log(12/0.01)/n}$ for $n$ selected shots. The 12 comparisons cover four directed readings on the first half, second half and complete run. This is a retrospective test. The chord is a geometric propagation hypothesis. An independent measurement of the excitation’s physical momentum would supply the direction for a physical photon test.

Allow a longitudinal weight $L_t=k^\mathsf{T}\rho_t k$. Cauchy–Schwarz on the longitudinal and perpendicular components gives $s_t\leq(\sqrt{c_t}+\sqrt{L_t})^2$. Averaging over aligned dates yields $\bar L\geq(\sqrt{\bar s}-\sqrt{\bar c})_+^2$. The measured lower bounds on the two outward links are 0.01887 and 0.00827. These bounds concern the whole reported signal on the selected dates. A transverse component in a mixture can coexist with this resolved longitudinal response.

## Could a different fixed momentum direction rescue the native triplet?

On the actual posted word, let $F_t$ be the source’s calibrated rotation from launch to the shared comparison. Evaluate the average action $M$ of $A\mapsto F_t A F_t^\mathsf{T}$ on the five trace-free real symmetric tensor directions. For any fixed unit direction $u$ and any normalized launch density, the average longitudinal response satisfies

$$
\frac1T\sum_t u^\mathsf{T}F_t\rho_0 F_t^\mathsf{T}u
\;\geq\; \frac13-\frac23\lVert M\rVert_2.
$$

The real symmetric parts of the launch and axial projector have trace one. Their trace-free parts have Frobenius norm at most $\sqrt{2/3}$. On center ports 3 and 1 the largest singular values of $M$ are 0.049825 and 0.055160 (rounded upward). The average over all 1,000 dates therefore has lower bounds **0.30011** and **0.29656**, respectively, for *every* fixed axis and normalized launch under the corresponding booked rotations. Numerically the largest orthogonality residual on the four directed histories is below $10^{-13}$, and the reported lower bounds deduct $10^{-8}$. This is an instrument calculation conditional on the observed word. A different preparation can change subsequent booking settings.

The finite OPH light-signal composition gives two transverse amplitudes at each nonzero chart momentum when its source, dynamics and frequency premises are joined. Treating the **entire rotating single-port history** at either tested gateway as one fixed-momentum transverse photon contradicts the longitudinal result. These two comparisons do not resolve a wave packet into momentum components, or establish a native emitter, absorption event or dispersion relation. A collective, momentum-resolved observable has a separate test. [Finite light-signal implication and its premises](../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

From RER, reproduce the archived comparisons and both numerical bounds with the existing model environment.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.photon_transverse_signs
~~~

## Two transverse linear polarizations on an active link

On the independently enrolled clear gateway from row 9,322,124 / port 10 to row 9,322,116 / port 8, the receiving observer distinguishes two linear polarization contrasts transverse to the measured geometric chord. The law’s ordinary eight-sign booking and terminal detector are sufficient. The source here is an intervention at the archived appointment. These outcomes identify an operational polarization channel. A spontaneously emitted, momentum-resolved photon on this link requires additional source and propagation records. [Candidate enrollment and first-half ranking](../../../row_22/lean_10m_evidence/colour-identity-readout.json) · [Six launch controls and both stations](active-bridge-optical-polarization.json)

| Opposed launch polarizations | Receiver A, sweeps 501–1,000 | Receiver B, sweeps 501–1,000 | Native probability contrast |
| --- | ---: | ---: | ---: |
| Horizontal / vertical linear | 7.51% | 7.65% | 7.40% |
| Two diagonal linears | 8.08% | 8.10% | 7.95% |
| Right / left circular | +0.054% | −0.008% | Exactly zero |

The entries are terminal click-probability differences after aligning each appointment’s sign by the instrument’s prediction. Circular arms use the same fixed sign convention throughout. The simultaneous 99% margin for these fresh two-bank differences is 0.552 percentage points across both 500-date windows and both stations. The enrollment used the first half’s general source sensitivity across 21 clear links. The family nominations used the endpoint records of a completed run, so this comparison is retrospective. All 96 original endpoint bits at sweeps 1 and 1,000 reproduce for the original launches. The intervening settings come from the deterministic two-owner replay. Each station then recorded 512 fresh probe starts per launch and appointment.

The two probes called H and V span the plane normal to the high-to-low geometric chord in the reciprocal port chart. D and A are its 45° linear superpositions, and R and L its opposite circular superpositions. On a fresh booking the incoming receiver reference $w$ and launch $v$ give minus-sign probability $q=(1-|w^\dagger v|^2)/2$. Each of the possible bank counts $n=0,\dots,8$ produces a calibrated native turn $R_n$. The terminal click probability is the binomial average of $1-|e_x^\mathsf{T}R_n w|^2$. At fixed $n$ all six launches give exactly the same receiving probability. Varying the original real incoming references across the late 500 appointments produces two independent responses to the two linear Stokes coordinates, with RMS singular values 0.06619 and 0.05592. The circular Stokes coordinate is invisible. This three-coordinate calculation and the equal circular probabilities hold for both clock windows. An insensitive helicity readout leaves the helicity of any physical emitted mode undetermined. [Executable and matched controls](active_bridge_optics.py)

### A receiving reference that distinguishes circular polarization

Give the same active receiver a known right-circular transverse reference before its native booking. Its predicted terminal click probability is **94.7733% for right-circular launch and 80.7361% for left-circular launch**. Reversing the receiver reference interchanges those probabilities. In two simulated stations the right-circular receiver gave 248,604 versus 211,479 clicks and 248,439 versus 211,557 clicks, each out of 262,144 starts per source hand. The reversed receiver gave 211,836 versus 248,334 and 211,775 versus 248,401. The simultaneous 99% error bound across all 48 readings is 0.419 percentage points per probability. Linear reference controls have equal probabilities for the two circular launches.

The horizontal, diagonal and circular prepared receiving references give a rank-three terminal response to the three Stokes coordinates near the unpolarized input. This supplies a full local polarization analyzer on the selected native repair rule. The complex source and reference preparations are supplied controls. The archived 10M source and receiving histories are real. Inferring the circular polarization of a spontaneously emitted native mode would require that mode to reach this analyzer. [Counts, control probabilities and rank check](active-bridge-optical-polarization.json)

Replay the active-link comparison offline from RER. The optional full enrollment rereads the hash-verified topology, protected words and two archive click blocks.

~~~sh
PKG=model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "${PKG}.active_bridge_optics"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "${PKG}.active_bridge_optics" --topology full.topology.npz --files words.bin sweep-1.bin sweep-1000.bin
~~~
