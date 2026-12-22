# Native transport of a cyclic current

\[
J=(C-C^\dagger)/(i\sqrt3),\qquad FP_\sigma=\sigma P_\sigma,\qquad
K_\sigma=(U_\sigma\otimes U_\sigma)P_\sigma,\qquad K_\sigma^\dagger J K_\sigma=0 .
\]

**Scope**: A charged-family tag supplies the circular component of a coherent three-site orbital source on one face of a 12-port cell. On the disjoint receiving face, a three-outcome interferometer reads the direction of a controlled cyclic comparison. The observable is a signed mean of committed local comparison records over repeated preparations. A complete source-ray repeat and the remote reading can be recorded on the same trial.

In the equations \(F\) swaps the two occupied triplets at the booked edge of the face and \(P_\sigma=(I+\sigma F)/2\). The signed effect \(J\) has eigenvalues 0, +1 and −1. The face geometry gives \(FJF=-J\), so both signs erase its mean under the native equal endpoint turns. Across two disjoint boundary comparisons the remote interfering amplitudes from the two distinct excited wires each have magnitude \(1/(2\sqrt3)\) on the ++ branch. Every minus branch identifies the excited wire in its input and removes the original relative phase. Thus each opposed source gives far signed mean ∓1/12, with contrast −1/6. All branch signs are retained. After a strict exact source return the receiver contrast vanishes. The producer evaluates full qutrit amplitudes, the two three-cycle spectra and the strict original ray projectors at each terminal stop. The calculation concerns uncorrected native turns at 0 or \(\sqrt2\) with pure separate self-comparison standards. [Three-site proof, controls and full source](../face_current/README.md)

`geometry` selects the two faces. `service` uses the native Kraus triplet and retained signed comparison. `chart` evolves and measures the \(3^6\)-dimensional input without reading any intermediate location. `run` enrolls the two original source records, samples 96 banks and retains every terminal outcome and refusal. The standalone checker reconstructs means from the original counts and uses the simultaneous two-sided Hoeffding allocation of 0.01 for at most 4,096 signed means. For the two-contact transfer the radius on each station’s difference is below 0.004415, or 0.006251 with the strict-return gate. The samples exercise two independent simulation streams drawn from calculated probabilities. No continuum electromagnetic field or laboratory units were measured. [Code](../face_current/measure.py) · [Independent operator and six-position checks](../face_current/test_current.py)

In this packet directory run `python3 -I -B headline.py`. From the RER root run

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_05.face_current.measure
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/candidate_laws/mamenas_visser/openwave/row_05
```
