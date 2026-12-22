# Can two observers tell a colour word from its conjugate?

Neither laboratory resolved a conjugation-sensitive colour phase on **any of 36 held native words**, even though reversing some colour transfers changed their probability by nearly 0.8. Installing the gauge paper's quadrupole gave a measurable phase on **12 of 14** held words in the first triplet. The other two each had zero active appointments. The 22 held words in the unchanged second triplet all passed the null. The finite real-matrix identity accounts for the native result at every word length in the registered colour chart. The largest simultaneous upper bound on the magnitude of the native signal was **0.001247**. [Protocol fixed before counting](PROTOCOL.md) · [Counts for every setting and refusal](results.json)

| Setting at held level-13 cell 67108864, port 2 | Colour quartet in lab A | Colour quartet in lab B | One-copy \(P(0\leftarrow1)-P(1\leftarrow0)\), lab A |
| --- | ---: | ---: | ---: |
| Native service | +0.00003 | +0.00001 | −0.78339 |
| Native service with reversed booking order | +0.00005 | −0.00013 | +0.38766 |
| Gauge-paper quadrupole | +0.07568 | +0.07575 | −0.00763 |
| Opposite quadrupole | −0.07572 | −0.07573 | −0.00737 |
| Gauge-paper quadrupole with reversed booking order | −0.02203 | −0.02203 | −0.02465 |
| Gauge-paper quadrupole with independently rephased input and output rays | +0.07567 | +0.07568 | −0.00727 |

The table shows the largest measured completed signal in the held group. The counting half-width per reported number is 0.000924, rounded upwards, with at least 99% simultaneous coverage across all settings. The native one-copy difference measures a preferred transfer direction between named colour coordinates in an ordered word. Its large magnitude coexists with a vanishing invariant phase. [Held measurements](results.json)

## What the instrument measures

The experiment replays the first internal pass at each of 12 ports in level-13 cell 0 and at every port of its three reciprocal gateway neighbours. The archived first sector and five incident bookings determine the enrolled \(3\times3\) operator \(U\). A negative cross-stock SWAP sign selects \(s=\sqrt2\). The other appointments use \(s=0\). All controls replay these measured settings. The calculation estimates a response to the same word, conditional on its public contrast tape. It does not regenerate the sphere under the changed law. [Archive extraction](../../assignments/colour_matter/__main__.py) · [Registered seam operators](../../../../candidate_laws/mamenas_visser/candidate.py)

Two ordered copies are prepared coherently in input alternatives \(|j,l\rangle\) and \(|l,j\rangle\) with a path reference. Both receive \(U\). On the ordered output pair \((i,k)\), the two amplitudes are \(A=U_{ij}U_{kl}\) and \(B=U_{il}U_{kj}\). Each pointer setting records positive, negative and refused outcomes. The unconditional acceptance probability is \((|A|^2+|B|^2)/2\). The signed pointer means on two quadratures give the real and imaginary parts of \(A\overline B\). Lab B uses a quarter-turn of its path reference and removes its independently known phase before comparing the records. Every setting has \(2^{25}\) independent simulated trials. The signed mean has range two per trial. The confidence calculation includes both observers, both ordered colour quartets, both one-copy readings and every control. [Detector and confidence calculation](__main__.py) · [Independent two-copy amplitude check](test_words.py)

For the first quartet the selected rows and columns are both (0,1), giving

\[
J=\operatorname{Im}(U_{00}U_{11}\overline{U_{01}U_{10}}).
\]

Multiplying input or output rays by arbitrary phases multiplies both \(A\) and \(B\) by the same phase. Their product \(A\overline B\) is unchanged. For two fixed rows \(i,k\), the three overlaps \(t_j=U_{ij}\overline{U_{kj}}\) sum to zero by row orthogonality. The three cyclic orientations therefore give the same \(\operatorname{Im}(t_j\bar t_l)\). Applying the identity to the columns as well predicts \(-J\) for the held rows (0,2) and columns (1,2). At the address in the table the two labs read −0.07575 and −0.07571 on this different quartet. Every truth value associated with the 48 words, both quartets and seven interventions falls inside its recorded simultaneous interval. [Finite signed-area identities](ColourQuartet.lean) · [Full set of checks](test_words.py)

## Which part belongs to the law?

The registered \(Q_p=0\) generates real rotations in both sectors. Their products are real, forcing \(J=0\) for every ordering and any rephasing of the input and output colours. The completed control uses the pre-existing \(Q_p=v_pv_p^T/2-\|v_p\|^2I/6+I/12\) in the first sector. This matrix is real symmetric. Reversing its sign conjugates the native generator before each exponential and hence conjugates the whole word in the same order. This forces the sign of \(J\) to reverse. Reversing only the appointments changes ordering of noncommuting rotations and has no universal sign or magnitude rule. The scalar \(I/12\) cannot affect the quartet because its overall phase also cancels. [Gauge-paper current](../../gauge_symmetry/README.md) · [Finite phase-cancellation theorem](../../../../candidate_laws/mamenas_visser/openwave/row_02/BranchPhase.lean)

A complex unitary that mixes output colours changes what the detector asks. With a Fourier mixer on the detector alone, two blank-word banks gave \(J=0.09626\) and \(0.09623\), consistent with \(1/(6\sqrt3)\). With the same mixer on the native held words, both laboratories detected signals on 33 of 36. The chart control distinguishes invariance under a change of each ray's phase from invariance under general colour-basis changes. This experiment measures coherent alternatives in internal colours at one port. A spatial Wilson loop, a strong-interaction CP observable and a weak flavour amplitude each require different source and detector identifications. [Blank and Fourier controls](results.json)

The completed first-triplet records discharge the finite premise for a nonzero colour quartet in this specific instrument. The native second triplet stays real even with that completion. The unmarked material remains tied among **down, strange and bottom**, and the marked material among **up, charm and top**, with their conjugate candidates. The words are tagged by addresses and material, and supply no empirical flavour mixing matrix. A weak CP test would require calibrated charged-current production of identified flavours and independent comparison of the corresponding particle and antiparticle processes. The finite charged-current theorem fixes the partner selection under its own hypotheses. The exterior register assigns the same colour representation to successive generations. [Charged-current theorem](../../../../../Lean/Screen/ChargedCurrentDictionary.lean) · [Exterior matter census](../../../../../code/defect_particle_classes/PROOF.md) · [Catalogue entry](atlas.json)

Reproduce the results from the repository root.

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.family_hypotheses.quarks --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/family_hypotheses/quarks
(cd Lean && lake env lean ../model/experiments/mamenas_visser_family_measurements/family_hypotheses/quarks/ColourQuartet.lean)
~~~
