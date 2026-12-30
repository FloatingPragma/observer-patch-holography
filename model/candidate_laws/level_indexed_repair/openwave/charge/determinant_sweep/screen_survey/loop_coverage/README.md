# Can the same retained catch compare every reciprocal loop phase?

**On complete Level 2, register 1 records the same arrival after a nine-contact flight and a thirteen-contact flight. It then pays the same neighbour for one fresh grant. The launcher’s complete notebook also agrees. Register 4 distinguishes the flights on its first payment, to register 67 or 29 respectively.** These two paths make different predictions for an interference experiment even if every individual closed-return phase in the earlier survey is known. The native comparison below establishes the shared receiver, the price and the relay witness. [Collider replay](replay.json) · [Level 2 tickets](receiver2.json.gz)

### What the observers actually recorded · 1, 2a, 2b

Launch one grant from register 0 on each odd circuit in the [double-pass survey](../double_pass/README.md). Reverse the circuit, leave register 1 vacant, and give it the same initial door on every trial. The free grant terminates there. After clearance, ask register 1 to pay its next ready neighbour. Try at zero, add one grant after each refusal and stop at the first paid job. The price is available from actual refused offers and a ticket at both ends of the successful job. In a matched control, the first relay starts vacant and stops the flight on its first transfer. [Acquisition](acquire.py) · [Independent reader](read.py)

| Complete screen | Odd routes to register 1 | Last payer, also paid back | Price after arrival / blocked | Pairs with identical full launcher and catcher notebooks, against the nine-contact standard |
| --- | ---: | ---: | ---: | ---: |
| Level 1 | 12 | 8 | 1 / 2 | 10 |
| Level 2 | 50 | 32 | 1 / 2 | 48 |

On each screen the catcher’s entire notebook through the paid job agrees across **all** odd routes. It records one incoming credit at its own first tick and its following payment on the same credit. The five-contact flight alone used a different first door at the launcher. In the original forward orientation every other odd flight had a different final payer from the five-contact reference. On the longer Level 1 comparison, register 4’s first issue goes to 19 after the common prefix on the nine-contact route, and to 45 on the nineteen-contact route. Each positive witness reads an issue in both arms. [Level 1 tickets](receiver1.json.gz) · [Earlier bilateral routes](../double_pass/read.py)

### Which phase comparisons would be sufficient?

Suppose a given retained mode carries one reciprocal scalar phase on each **physical register-to-register edge** of the working chart. The two lanes may have independent phases. Assume the same action and endpoint phase frames across the separately prepared guides, including a matched reference and calibrated interference readout. For two paths from the same input to the same output, local rephasings cancel from their phase ratio. The ratio equals the phase on the first path followed formally by the reverse of the second. Two separately measured amplitudes can therefore supply this comparison without either grant having to execute that concatenated flight. These hypotheses describe a proposed instrument. [Finite path and phase theorem](../../../../../../../../Lean/Screen/HolonomyInterference.lean#L172) · [Phase and visibility standards](../phase_scan/DETERMINANT.md)

| Independent phase comparisons | Level 1 | Level 2 |
| --- | ---: | ---: |
| Even paths once, measured from both lanes, plus odd paths twice | 66 | 268 |
| Additional odd paths ending at the common receiver | 11 | 49 |
| Complete register graph, up to a local choice of phase frame | **77** | **317** |

The measured working charts exclude the physical collector. They have 158 or 638 registers and 234 or 954 undirected links respectively. Choose a spanning tree. One may set its link phases to unity by changing the local frames. The other links then give one independent phase each. For every paid path the reader forms its signed number of crossings on these other links. For an even circuit it uses the two individual closed paths. An odd grant’s double return contributes one closed path common in phase to either start. For the extra comparisons it takes the nine-contact odd circuit against the five-contact reference, then every other odd circuit against the nine-contact one, all in the receiving orientation of the new experiment.

Exact integer elimination gives a unit pivot for every remaining link. Thus the comparison matrix has determinant of magnitude one. Arbitrary values in U(1) for all these loop ratios determine exactly one set of chord phases; recovering them requires only products and inverses. Removing the additional rows leaves exactly 11 or 49 independent, continuously variable phase ratios. This is a coverage result for reciprocal scalar transport on these two finite graphs. The determinant-winding test on its specified menu can require fewer readings. [Integer certificate and controls](read.py) · [Earlier determinant test](../phase_scan/DETERMINANT.md)

### A phase experiment that could discriminate

Compare the nine- and thirteen-contact deposits at Level 2 with a phase-sensitive readout. The reader constructs an explicit reciprocal choice of link signs which leaves every individual even return, every odd double return and every other enrolled extra comparison at phase +1, while giving this particular path ratio −1. The all-positive assignment gives +1 for the same pair. Both fit the same paid endpoints and the price. With matched amplitudes, coherent recombination, a calibrated bright and dark port, and no surviving record that identifies the branch, the two descriptions predict bright versus dark. Register 4’s actual distinguishing issue is a positive control for that last premise. The two guide openings are prepared separately; their distinct records do not by themselves implement coherent path choice. The same construction applies to the nine- and nineteen-contact Level 1 pair.

Closing OW-01 or OW-12 requires identifying the transported relative phase with a calibrated electric command acting on the retained product. Ordinary grant service does not read the installed port generators. The scalar-doublet vector test, the action on the independently isolated products, and the common electron unit are separate physical premises. The present result identifies a finite set of sufficient path comparisons **if** a common reciprocal product phase can be measured. [Actuation control](../../../../../experiments/particle_identification/photon/gateways/actuation/README.md) · [Electric command qualification](../../../coverage/central/optical_product/catch/residue/ELECTRIC.md)

Run `python3 -IBS read.py` for the ticket checks and integer certificate. Run `python -IB acquire.py` in the reference-law NumPy environment to reproduce both new archives byte for byte.
