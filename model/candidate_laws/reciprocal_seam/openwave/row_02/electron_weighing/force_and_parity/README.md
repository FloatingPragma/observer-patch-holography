# How does one negative charge respond to a reversed force?

For observers 10 and 13 the commissioned contact predicts a signed inertia of **+2 in neutral-hand units** on the lower exchange mode. At the stronger bias and 384 exposures, their decoder returns **1.9450–2.0492** on seeded draws from the calculated detector probabilities. They compare two readings on matched copies. One owner counts where the charge arrives after opposite electric biases. Both owners can test whether the same contact has changed exchange parity. The ratio removes the unknown duration of the release. A threefold change in force gives a compatible reading. Preparing the upper mode of the same charge reverses the sign. [Detector counts and calibration hands](counts.json)

## What goes on the scale?

On release `20261203-electric-seams-v1`, Level 1, the archived birth at slot 1 of 10–11 puts the negative single at 10 and the neutral sibling at 11. The Level 1 manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. On a fresh replica, three distant colour stocks compensate the charge. The owners prepare two joint words. In A the single is at 10. In B it has crossed to 13 and the common outward electric counter is three thirds higher. Both owners' counter signs and every site's enclosed charge are checked on both words. Whole circulations around face 8 change the electric bias while preserving every enclosed charge. In each force setting the sibling stays at 11. On separate clock copies, a sharp exchange with 11 brings the neutral sibling to the same contact. [Archive verification and preparation](acquire.py)

The Collider supplies the signed full exchange and electric records. The apparatus commissions a coherent exchange action and two electric actions per exposure, as in the Level 1 charged-area survey. A quarter exchange followed by a local phase prepares either exchange parity with unit probability. A sharp receiving-end detector measures occupancy. A dressed antisymmetric projector reads odd exchange parity on independently prepared copies. Each binary detector keeps every issued trial, including misses. The WASM coherent ABI evolves the two joint words under the supplied pulse tape. Its projector probabilities feed reproducible pseudorandom detector draws. These are fresh simulations of this apparatus. The archived journal supplies the booking and charge record. [Collider acquisition](replay.mjs) · [Earlier electric-action calibration](../../../row_26/charged_area_survey/README.md)

## Why does the ratio weigh anything?

Let the contact Hamiltonian, up to a common energy, be
\(H=-JX/2+\Delta |B\rangle\langle B|\).
The basis includes the electric records of both endpoints. Let \(a\) denote one contact pitch and take the coordinate of the charge to be \(a\) times its measured probability at B. In the lower exchange mode the initial current vanishes. The force on that coordinate is \(-\Delta/a\). The double commutator with \(H\) gives initial acceleration \(-aJ\Delta/(2\hbar_*^2)\), so the inertial coefficient is \(m=2\hbar_*^2/(Ja^2)\). In the upper mode the acceleration changes sign. This statement concerns the initially prepared two-address distribution.

Each digital step performs half the exchange, the electric phase, and the remaining exchange. Write \(\alpha=Jh/(2\hbar_*)\) and \(\beta=|\Delta|h/(2\hbar_*)\), with \(h\) the pulse exposure in the generator. Multiplying the three matrices gives a rotation with axis components proportional to \((\sin\alpha\cos\beta,0,\pm\sin\beta)\). Let \(D=P_B(-|\Delta|)-P_B(+|\Delta|)\). Let \(L\) be the sum, over the two biases, of the probabilities to flip away from the initial parity. Rotation about this axis gives

\[
   |D|/L=\sin(\alpha)/\tan(\beta).
\]

Both probabilities contain the same oscillatory factor for any common number of steps. A null release with unresolved \(D\) or \(L\) cannot weigh the charge. The signed mass in units \(\hbar_*^2/(E_{\rm n}a^2)\) equals \(\operatorname{sgn}(D)\,2\alpha_{\rm n}/\alpha\), where \(E_{\rm n}\) is the neutral hand's measured exchange splitting and \(\alpha_{\rm n}=E_{\rm n}h/(2\hbar_*)\). The pitch is the 10–13 receiver spacing by convention. A physical distance and an energy in laboratory units would each require a further calibration.

The neutral hand reads phase against an exchange-only exposure. A separate electric-only hand resolves each field strength. Two quadratures on separate copies and nine doubling exposures bound the phase per primitive pulse. At each doubling the reader intersects the new phase interval with the doubled interval supported by every earlier exposure. The reader uses those counts without the programmed gains or the total release time. The primitive hand phase lies within one principal turn and the charged exchange half-angle lies in \((0,\pi/2)\) by the specified pulse range. Outside this range extra turns can give the same entire record. The simultaneous 99% intervals use two-sided Hoeffding bounds over all 94 binary detector banks, with 524,288 shots per bank. Coverage refers to independent sampling under the declared detector law. The deterministic seeds reproduce one realization. [Count-only decoder](read.py) · [Independent finite-step and continuous-generator checks](test_balance.py)

| Same tag and contact | 384 exposures | 640 exposures |
| --- | ---: | ---: |
| Lower mode | 1.8656–2.1351 | 1.8902–2.0878 |
| Lower mode, triple force | 1.9450–2.0492 | 1.9295–2.0605 |
| Lower mode, half charged exchange | 3.7162–4.3069 | 3.8091–4.1803 |
| Upper mode | −2.1192 to −1.8506 | −2.0964 to −1.8983 |

Randomizing the relative phase preserves equal starting occupancy and removes the force signal at both dwells. The altered exchange keeps the stock alphabet, adjacency, dressing and endpoint reciprocity. It changes only the charged-vacancy exchange gain, with the neutral hand held fixed. The ordinary and altered scale intervals are disjoint. Since an added energy common to the two dressed words contributes only a global phase, every detector in this experiment also accepts that change. Assigning a free rest energy or a particular lepton family requires a measurement that distinguishes those alternatives.

From the OPH root, run `python -m model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.force_and_parity.read` for the decoder. To reproduce the acquisition, run the sibling `acquire` module with `--collider PATH --archive PATH`. Use Collider revision `9d8143583b5748c2acca5dfbf967dfc91ce5c706` and an observations directory containing the published Level 1 manifest. The receipt binds the journal, chart, field reader and WASM binary by SHA-256.
