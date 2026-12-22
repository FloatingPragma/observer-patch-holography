# Which endpoint measurements force free persistence?

The old one-register spectroscopy and the original two-defect stability pilot allow a rotationally invariant alternative that loses the resolved polarization at the **first** serviced contact. The contemporaneous defect catalogue does distinguish one version of that alternative. Its two phase measurements were made at a contrast different from the two settings of the subsequent release. The smooth alternative below reproduces both catalogue means and still loses the address. These are calculated observer probabilities on the 12-port, zero-quadrupole cell. The proposed Mamenas–Visser map itself continues to give an exact home return. [Calculation and input preparations](measure.py) · [Probabilities at all 120 settings](results.json) · [Original acquisition source](https://github.com/FloatingPragma/observer-patch-holography/tree/2b09a4b32adf80fc0da71e1bde102c001009fdea/model/experiments/mamenas_visser)

## A control that respects the cell rotations

The October 2026 source construction supplies a six-dimensional icosahedral generator and permits scalar-seam reset operations. Its specification does not fix the two occupied outputs of the later repair channel at a shared booking. The first public Mamenas–Visser source on 29 November includes both the product completion and the stability pilot. This establishes their publication history. The authors’ private order of discovery remains unknown. [Earlier source construction](https://github.com/FloatingPragma/observer-patch-holography/blob/34457320f7b0bb1aeff56cfc8a65f7f2307dc789/paper/tex_fragments/SOURCE_RECORD_GLUING.tex) · [First candidate and pilot](https://github.com/FloatingPragma/observer-patch-holography/tree/2b09a4b32adf80fc0da71e1bde102c001009fdea/model/candidate_laws/mamenas_visser)

After ordinary Mamenas–Visser service, let a candidate alternative apply the joint unitary

\[
V(\phi)=I+(e^{i\phi}-1)|\Omega\rangle\langle\Omega|,
\qquad
|\Omega\rangle=(|11\rangle+|22\rangle+|33\rangle)/\sqrt3
\]

with the displayed basis in the first triplet of each port. The operation acts identically on every other sector. It commutes with endpoint exchange and with every simultaneous real triplet rotation, since \((R\otimes R)|\Omega\rangle=|\Omega\rangle\). The native seam turns are real at the registered zero quadrupole. This is a change to the joint service. It preserves the single-register operation used in the standalone spectroscopy apparatus. The published executable explicitly specifies the joint product operation and thereby excludes the alternative as a description of *that executable*. [Original candidate](https://github.com/FloatingPragma/observer-patch-holography/blob/2b09a4b32adf80fc0da71e1bde102c001009fdea/model/candidate_laws/mamenas_visser/candidate.py)

Two real perpendicular rays have zero singlet overlap. Two tracial first-triplet stocks give the identity on their joint sector. The older spectroscopy comparison, sharp opposite-sector preparations, paired sector tests and original internally correlated **second-triplet** pair therefore keep their original readings in this control. The early catalogue also launched signed complex polarizations into a real paired contact at \(s=\sqrt{2/3}\). The constant reflection \(\phi=\pi\) moves its neighbour’s reading from \(1/3\) to \(10/27\) for both signs. The source readings move from 0.716715 and 0.283285 to 0.546323 and 0.305528. Those records carry genuine discriminatory information. [Paired catalogue acquisition](https://github.com/FloatingPragma/observer-patch-holography/blob/2b09a4b32adf80fc0da71e1bde102c001009fdea/model/experiments/mamenas_visser_defect_catalogue/__main__.py#L253-L278) · [Original pair release](https://github.com/FloatingPragma/observer-patch-holography/blob/2b09a4b32adf80fc0da71e1bde102c001009fdea/model/candidate_laws/mamenas_visser/openwave/row_04/__main__.py)

To test identifiability from those earlier observations, take \(\phi(s)=3\pi s^2(s^2-2/3)/8\). This smooth example was constructed **after** inspecting the settings. Its role is a counterexample to inference from the listed records. It gives the native channel at zero and at the catalogue’s setting, and the reflection at the active release setting \(\sqrt2\). All four original catalogue probabilities agree. The earlier code also explicitly asserts product-channel identities on test inputs. Those identities are specification choices against which the alternative can fail. [Original tests](https://github.com/FloatingPragma/observer-patch-holography/blob/2b09a4b32adf80fc0da71e1bde102c001009fdea/model/experiments/mamenas_visser/test_n4_register.py)

## What the two terminal readers would agree on

Start any of the 60 real spectroscopy polarizations next to a tracial first-triplet neighbour. Condition two prepared copies on the same posted history and read SWAP at each address. For a first incident contact, put \(d=|e^{i\phi}-1|^2/27\). In the turned polarization frame the two marginal spectra are \((1-2d,d,d)\) and \((1/3-2d,1/3+d,1/3+d)\). A local plus event has probability \((1+\operatorname{tr}\rho^2)/2\). This calculation uses the original instrument with no address supplied to its decoder.

| Two-port service | Launch port | Serviced neighbour | Ten other ports | Address above \(5/6\) |
| --- | ---: | ---: | ---: | --- |
| Published product | 1 | 2/3 | 2/3 | Launch port |
| Singlet reflection | 187/243 | 178/243 | 2/3 | None |
| Smooth alternative, inactive | 1 | 2/3 | 2/3 | Launch port |
| Smooth alternative, active | 187/243 | 178/243 | 2/3 | None |

The full matrices reproduce these readings for all 1,200 launch, incident orientation and setting combinations. On the first uniformly selected booking a home contact has probability \(1/6\). Its native three-sign instrument selects the active setting with probability \(1/3\). The smooth alternative therefore has a resolved loss of the ideal high address on a set of first bookings of probability \(1/18\). This is a prediction about the conditional Born law. Later recovery remains possible. The previously tested full-swap control preserves a compact polarization at a different address. [Native booking and terminal instrument](../independent_release/flight.py) · [Mobile control](../../release/row_04/INDEPENDENT_REVIEW.md)

## A sufficient measurement without entangled source preparations

At each orientation and posted setting, two senders independently prepare their qutrit labels. On one bank they use the three computational states and on another the three Fourier states. For each of the nine ordered pairs in each bank, both receivers read the states predicted by their **independently calibrated single-register turn**. Count a joint success only when both labels return in the correct frames. Every leakage or wrong label is a failure. These 18 simple preparations per setting address arbitrary physical two-port channels on the occupied pair, including correlations. They require repeated, independently addressed stocks, phase-calibrated local analyzers and the same stationary service in the calibration and release. They use no claim of persistence to decode a calibration.

Write \(F_Z,F_F\) for the two mean returns and \(D=9\). For the normalized Choi state \(J\), each mean is the probability of a rank-nine matching projector \(P_b\). Its basis vectors are \(U|b_j\rangle\otimes|\bar b_j\rangle\), where \(U\) is the reference isometry into the full output. Between the two lists all inner products equal \(1/D\). Hence \(P_ZP_F=P_FP_Z=|J_U\rangle\langle J_U|\), including in the presence of leakage. The projector inequality gives

\[
\langle J_U|J|J_U\rangle\ge F_Z+F_F-1.
\]

Two perfect means force the joint product turn on the entire occupied input, even in the presence of an external reference. The earlier finite release argument carries the resulting one-contact bound to the compared terminal readings. In the native model both means are 1 at every setting. For the reflection both are \(19/27\); its actual process fidelity is \(49/81\). The smooth alternative gives the latter readings at each active setting. The receipt enumerates all 2,160 distinct pair preparations on each tested service. It contains model probabilities. Independent physical calibration or independently specified endpoint requirements could supply the missing premise about the choice of service. The working record dates the product specification and the first stability pilot to the same commit, so the full-credit request remains on hold. [General complementary-return bound](https://doi.org/10.1103/PhysRevLett.94.160504) · [Finite release implication](../independent_release/README.md) · [Choice and registration review](../../release/row_04/INDEPENDENT_REVIEW.md)

From the RER root, run `OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_04.endpoint_witness.measure` to reproduce the receipt. The tests in this directory also check the projector identity with the full 36-dimensional output, the first-booking event and a complete leakage control.
