# Transverse coincidence at the first optical booking

Observers at the two ends of each gateway use the same calibrated geometric chord, with its transverse plane transported through the recorded common turn. Four outcomes are distinguished on every offer. With an original donor and a prepared longitudinal receiver, retaining the compared pair sends a **single transverse reading to the receiver** with probabilities **0.423971** and **0.239143** on the two links. On these receiver-only outcomes the received polarization has fidelity one with the donor's transverse projection. Ordinary delivery on the same preparations gives zero receiver-only readings. [Exact joint tables including both SWAP signs](transverse_coincidence.json) · [Executable measurement](transverse_coincidence.py)

| First-sweep endpoints and procedure | Neither reads transverse | Donor only | Receiver only | Both |
| --- | ---: | ---: | ---: | ---: |
| 9,322,124/10 → 9,322,116/8, both original, ordinary | 0.050203 | 0.279954 | 0.101855 | 0.567989 |
| Same originals, retained comparison | 0.050203 | 0.190904 | 0.190904 | 0.567989 |
| Original donor, longitudinal receiver, ordinary | 0.152057 | 0.847943 | 0 | 0 |
| Original donor, longitudinal receiver, retained | 0.152057 | 0.423971 | 0.423971 | 0 |
| 7,961,444/8 → 7,961,449/10, both original, ordinary | 0.156380 | 0.143362 | 0.365335 | 0.334923 |
| Same originals, retained comparison | 0.156380 | 0.254349 | 0.254349 | 0.334923 |
| Original donor, longitudinal receiver, ordinary | 0.521715 | 0.478285 | 0 | 0 |
| Original donor, longitudinal receiver, retained | 0.521715 | 0.239143 | 0.239143 | 0 |

For unit chord vector `g`, the transverse projector is `P = I − gg†`. For common native turn `Uₙ` selected by the sign count, both observers use the transported projector `Uₙ P Uₙ†`. The ordinary output is the product of the two locally turned polarizations. The retained procedure applies one live SWAP-sign projection to the continuing pair, with the other seven offers using calibration copies. Summing both signs gives a half-weighted mixture of the original ordered pair and the exchanged pair. The executable contracts both signed operators with all four detectors and checks the result at all nine possible counts. On the longitudinal-receiver arm, the receiver-only piece of each signed output is proportional to `g ⊗ P u`, where `u` is the original donor. This proves the polarization fidelity for that event throughout this finite experiment.

A longitudinal preparation at both ends gives neither transverse click with probability one. Orthogonal transverse preparations give two clicks with probability one. One prepared circular polarization with a longitudinal receiver gives one transverse click on every trial, equally likely at either endpoint under the retained procedure. Both originally occupied links have substantial two-click rates. Their conditional receiver-only fidelities to the donor's transverse projection are 0.768450 and 0.286697 on the retained procedure. The four-outcome experiment measures transverse polarization relative to geometry. The longitudinal triplet is a supplied optical reference. Its identification with an energy vacuum and the photon number or momentum of any native emitted mode require additional evidence.

On each link we checked 60 original internal booking bytes, the shared gateway byte at both ends (187 or 42), and all 48 ordinary terminal bits against independently deposited archive ranges. The joint transverse tables are controlled predictions of additional instruments. The more distant original sign response on the second route is a separate instrument on the same addresses. [First bridge archive](active-propagation-source.json) · [Second bridge archive](photon_routes_records.json) · [Multi-link sign response](photon_routes_response.json)

Reproduce offline from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.transverse_coincidence
~~~
