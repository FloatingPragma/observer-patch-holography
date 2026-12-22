# A phase and quantum reference reach the receiving observer

**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD.**

On the same retained contact that transfers the clock excitation, receiving X/Y counts recover half of the prepared source phase. Joint receiver/reference counts give Bell fidelity **5/8**, above the separable ceiling 1/2. Dephasing the source gives 3/8; ordinary separate-specimen delivery gives 1/4. The excitation uses two modes of one sector, and every comparison sign is retained. This quantum transmission is unconditional on finding a material sector mark or selecting an emission outcome. [Complete detector probabilities and simulated draws](results.json) · [Design and controls](DESIGN.md)

| Observer quantity | Retained contact | Source dephased | Ordinary separate delivery |
| --- | ---: | ---: | ---: |
| Receiver X, real balanced source | 1/2 | 0 | 0 |
| Receiver Y, imaginary balanced source | 1/2 | 0 | 0 |
| Receiver/reference XX | 1/2 | 0 | 0 |
| Receiver/reference YY | −1/2 | 0 | 0 |
| Receiver/reference ZZ | 1/2 | 1/2 | 0 |
| Bell fidelity from three joint sign banks | 5/8 | 3/8 | 1/4 |

The independent two-station intervals resolve these differences on all original starts. Each bank records source AA, actual contact AB, both receiver clicks and the outside-code complement, and both reference clicks. The idle reference is physical quantum apparatus. Level-emission and phase readings use fresh matched cohorts; the reader does not infer phase from a classical level record.

## Finite channel implication

Write P=|g⟩⟨g| and let rho be any normalized source density in the calibrated g/e code. Retain both cross signs and apply the actual sign-conditioned registered service. On the pair, the positive branch is S+=(I+F)/2. The negative branch is S−=(I−F)/2 followed by a common endpoint turn. On its reached antisymmetric one-excitation ray the turn contributes only an overall phase. Summing both branches and tracing the source gives

\[
 \mathcal T(\rho)=\tfrac12\rho+\tfrac12P.
\]

The same identity with an idle reference R is

\[
 (\mathcal T\otimes I_R)(\rho_{SR})
 =\tfrac12\rho_{SR}^{S\mapsto D}
   +\tfrac12P_D\otimes\rho_R.
\]

The producer checks this identity with the full six-level Kraus instrument on independent entangled inputs. For a balanced source phase the off-diagonal entry is halved. For a Bell source/reference preparation the receiver/reference correlations are (1/2,−1/2,1/2), and the receiver code probability is one, so F=(P_code+Cxx−Cyy+Czz)/4=5/8. The decoder measures P_code from the ZZ cohort. Grouping P_code+Czz as a [0,2] variable gives the same Hoeffding radius as one signed quadrature, with XX and YY as the other two.

For any product of two encoded qubits, the Bloch vectors have norm at most one. Reversing the second vector's Y coordinate preserves that norm. Cauchy–Schwarz therefore bounds Cxx−Cyy+Czz by one. Since P_code≤1, F≤1/2, including a receiver with leakage. Convex combinations preserve the bound. A measured lower bound above 1/2 excludes a separable receiver/reference output and a measure-and-prepare account of this channel. [Finite record-witness inequalities](PhaseRecords.lean)

The source's reduced density in the Bell preparation is mixed. Its AA-minus probability is 1/4, and BB is positive. For either AA sign, the clipped contrast still depends only on AB: zero for plus, √2 for minus. The complete AA tape is included. The dephased Bell source has the same local source density and AA law but different joint reference records.

This establishes quantum phase and entanglement transport on the exact same-sector contact. It strengthens the level-only record, which admits incoherent hopping. Its channel also resets half the input. It supplies no unitary free propagation, causal mass shell, physical electric-current attachment or light rest mass. Full OW-09 filing is on HOLD pending those applicable identification premises.

Run from the RER root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_09.phase_transport --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_09/phase_transport
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_09/phase_transport/PhaseRecords.lean)
```

The probabilities are computed from the finite native law. The counts are seeded simulated draws, not physical laboratory acquisition.
