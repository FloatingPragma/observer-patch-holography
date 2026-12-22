# A marked qutrit arrives four native seams from its source

**PATCH-04 is demonstrated on this serviced release.** A local source first identified a sector-one excitation whose three internal levels were entangled with an isolated observer reference. Two simulated laboratories then detected that same reference correlation at a different address after one, two, three and four native graph hops. The four-hop destination received **4,194,025** and **4,193,873** excitations in **67,108,864** original starts per laboratory. Its measured conditional reference fidelity was at least **0.99998004**. A control delivered the same material mark at the same rate with its internal information erased. The ordinary fresh-comparison/delivered-stock instrument gave zero arrivals. [All dispositions, signs and detector outcomes](results.json) · [Registered criterion](../../../../evaluation/EVIDENCE.md#patch-04)

| Distance from the source | Arrivals, lab A | Arrivals, lab B | Predicted fraction of all starts | Lower bound on arriving reference fidelity in either laboratory |
| ---: | ---: | ---: | ---: | ---: |
| Source identification | 67,108,864 | 67,108,864 | 1 | 0.99999875 |
| 1 | 33,553,665 | 33,556,940 | 1/2 | 0.99999750 |
| 2 | 16,777,949 | 16,774,824 | 1/4 | 0.99999500 |
| 3 | 8,389,610 | 8,387,703 | 1/8 | 0.99999002 |
| 4 | 4,194,025 | 4,193,873 | 1/16 | 0.99998004 |

Each distance uses fresh original starts. The path \(0\to1\to82\to72\to73\) has successive graph distances \(0,1,2,3,4\) in the 20-cell federation. The second step crosses the actual gateway to cell 6. Each of the four active native rotations is nontrivial. On a failure to move, the local readers record the last occupied site, the full cross-SWAP sign history and the quiet far detector. All starts, including the 62,914,839 and 62,914,991 four-hop failures, remain in their original denominators. [Path and service](./__main__.py) · [Native federation incidence](../../../../executable_model/carrier.py) · [Formation implementation on internal and external seams](../../../../experiments/mamenas_visser_formation/reference.py)

## What is kept between successive services?

The six-level port has a three-dimensional marked sector 1 and a three-dimensional sector 0. A pure sector-zero neighbour meets the marked triplet, whose internal state may be entangled with a disjoint observer. A sharp SWAP comparison gives a sign \(\sigma=\pm1\). The observer retains **both full output registers**, reads the sectors and gives the occupied output to the next service. This retains the unknown internal amplitudes. Re-preparing a sector label after recording it can reproduce that label's movement while losing those amplitudes.

Write \(\Psi\) for the complete input including its reference and \(S\) for the SWAP on only the addressed material pair. Before locating the marker the unnormalized sign branch is \((\Psi+\sigma S\Psi)/2\). The location read at the receiving end kills \(\Psi\) and keeps \(\sigma S\Psi/2\). Thus each sign and successful arrival has probability \(1/4\), independent of every internal amplitude. The entire marked-spin/reference vector on that branch is carried to the new address. A stay has the complementary probability for either sign. This exact implication holds for any marked input and any untouched reference, including inputs of unknown polarization. Repeating it on the same continuing register gives \(2^{-L}\) heralded throughput over \(L\) serviced links. [Finite transfer and calibration identities](Transport.lean) · [Independent full-Kraus check on a nonmaximal entangled input and complex blank](test_transport.py)

The ancillary self-comparison stocks are independent of the travelling register. The marginal of the tagged input is \(I/3\), so its self-SWAP minus frequency is \(1/3\). The pure blank self-SWAP is always positive. With the registered one-shot clipped contrast, the crossed minus therefore requests \(\sqrt2\), and crossed plus requests zero, for either tagged self sign. After locating the marker we actually apply the corresponding native product channel. The sign-conditioned internal rotation is calculated from the formation matrices. The receiver computes its compensating frame separately from the port axes and their oriented cross product. Reading a classically retained sector before this turn is nondemolition for its internal triplet. The original specification consumes independent comparison stocks and gives the ordinary product channel to the delivered registers. That setting preserves the marked delivered sector at its starting address. Reusing a retained comparison output as the next serviced stock is the explicit apparatus choice responsible for this result. [Candidate specification](../../SPEC.md) · [Independent ordinary-channel calibration](../row_04/independent_release/README.md)

## How observers distinguish quantum transport from moving a label

The initial source supplies the normalized maximally entangled qutrit pair \(\Phi\). At the far station the reader chooses one of four mutually unbiased qutrit bases, and the isolated reference observer uses its conjugate. Each basis uses \(2^{24}\) original starts. Each surviving branch records all nine ordered joint outcomes in the sign-corrected frame. Let \(p_b\) be the same-label probability in basis \(b\), conditional solely on the marker at the requested endpoint. The sum of the four same-label effects is \(I+3|\Phi\rangle\langle\Phi|\). Thus the agreement probabilities measure \(F=(\sum_b p_b-1)/3\). The complete ternary basis identity is independently checked entry by entry. At most \(1/3\) fidelity is possible for any separable two-qutrit preparation, by Cauchy–Schwarz on each product component and convexity. [Basis identity and all 81 entries](Transport.lean) · [Independent numerical operator check](test_transport.py)

On the four-hop arm the receiving stations each found zero mismatched internal labels in their four complete coincidence banks. With an erase-and-replace operation on the arriving marked triplet, the arrival counts remained **4,192,279** and **4,196,335**, while the fidelity intervals fell within **[0.1075,0.1144]**, containing the independent tracial value \(1/9\). Without rotating the receiver frame the measured four-hop fidelity was **0.86595** and **0.86615**. The native fresh comparison applied to a separate delivered pair kept its marked register at home, with zero arrivals at every held detector and an unconditional upper bound of **\(2.34\times10^{-7}\)** at each distance per laboratory. These controls make the source identification and the output being serviced experimentally distinguishable. [All conditional and unconditional bounds](results.json)

## Does the first sign leave a coherent spatial split?

A distinct one-link experiment retains the cross-SWAP output **before** recording a location. A calibrated phase acts only when the marked sector occupies the departure endpoint. Repeating the SWAP reads interference between the two possible positions. If the first sign is \(\sigma\), the probability of repeating it is \((1+\cos\phi)/2\), for either \(\sigma\) and for this same reference-entangled input. The receiver keeps all four first-sign/second-sign combinations. Fresh interference standards independently read the phase setting in both quadratures. [Phase instrument and full outcome table](./__main__.py) · [Fringe controls and independent nontrivial phase checks](test_transport.py)

| Applied phase | Same sign, lab A | Same sign, lab B | With an intermediate which-site observation, A / B |
| --- | ---: | ---: | ---: |
| 0 | 1 | 1 | 0.499845 / 0.500118 |
| \(\pi/2\) | 0.500012 | 0.500064 | 0.500145 / 0.499923 |
| \(\pi\) | 0 | 0 | 0.500193 / 0.499943 |

Zero and one have simultaneous error below \(9.36\times10^{-7}\) at the supported end. Applying the ordinary native two-port service between the first and second comparison also gives one-half at every phase, because its two local sector projections record which position was occupied. Thus a serviced one-edge state can exhibit **spatial phase coherence**, and the fully routed release carries an internal quantum correlation after that position coherence has been measured away. A Maxwell or Klein–Gordon assignment would additionally require a repeatedly coherent spatial evolution with the corresponding field or dispersion on the same travelling excitation. The one-edge interference and four-hop internal transport establish their own finite conclusions. [OW-29 propagation and field records](../row_29/README.md) · [OW-30 dispersion](../row_30/README.md)

Every quoted counting interval uses exact binomial limits with a family allowance of 32,768 and total error probability 0.01. The conditional agreement limits use the number actually arriving in the chosen basis. The comparison return, service route, reference and phase preparations belong to the specified finite apparatus. Run from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.stock_transport --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/stock_transport
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/stock_transport/Transport.lean)
~~~

