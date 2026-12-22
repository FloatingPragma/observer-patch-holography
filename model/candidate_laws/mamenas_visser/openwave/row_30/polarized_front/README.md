# Can an emitted excitation signal through an unscripted polarized medium?

**Yes.** After an actual neutral clock emission at port 1, a remote material polarimeter clicks at the earliest admissible time. On the native 12-port cell its opposite port is three seams away. The two simulated labs counted 6,123 and 6,168 orthogonal clicks per 4,294,967,296 original starts, against 6,134.01 expected. Opposite circular source preparations give identical remote polarization and booking distributions for every finite native history in this medium. The exchange control reads their handedness. The records distinguish arrival of a polarization notice from transport of the emitted particle’s quantum phase. [Original-start counts](results.json) · [Calibrated decay product](../../row_09/physical_decay/README.md)

**Scope**: The measured medium is homogeneous real Cartesian polarization in the first triplet. Each ordered seam is chosen uniformly with replacement. Three physically separate booking banks post the setting, and the material has ordinary product delivery at both ends. The one-cell calendar is the pin's random calendar. Extending it to the archived federations uses their published gateway convention. The observers supply the initial polarization, the terminal polarimeter and the herald/refill. No guide or directional filter operates during flight. Counts are simulated draws from the calculated event law. [Finite design](DESIGN.md) · [Independent formation implementation](../../../../../../model/experiments/mamenas_visser_formation/reference.py)

## Measuring the first notice

Upon a recorded donor loss and collector gain, leave the actual native collector at port 1. Refill the donor with a host polarized along the first Cartesian triplet axis $b$. Failed emissions enroll an entirely blank control and remain in the denominator. The two source signs each release the selected excitation with probability ¼. Their identical collected polarization has orthogonal-host probability 0.95387176. A remote station reads the two outcomes of the projection onto $b$ and its complement. For pure material the aa and bb SWAP signs are positive. A negative ab sign has probability $D/2$, where $D=1-|\langle u,v\rangle|^2$. It posts the maximal turn. A positive sign posts the idle service. [Physical emitter connection](front.py) · [Individual address and sign tapes](results.json)

For an oriented seam $e$, let $D_e=1-|\langle b,U_e b\rangle|^2$. On a shortest history reaching a receiver for the first time, each preceding edge must have posted its active turn. The last station then clicks with probability $D_e$. For $M$ unoriented seams the contribution of a single undirected edge to a path is $(D_e+D_{e^{-1}})/(4M)$. Multiply along each shortest path, sum the paths, and multiply once by the source’s orthogonal probability and its emission probability. This is an original-start prediction for a named recipient. It includes histories that never post a nonzero turn. An independent sum over all cell address and sign alternatives at one, two and three offers verifies the path formula. At single-cell distances one, two and three the predicted probabilities for the registered recipients are 0.003547591, 0.0000447782 and 0.00000142819. [Finite path evaluation](front.py) · [Full comparisons](./__main__.py)

## Which material sites can receive it?

For opposite native port vectors and $Q_p=0$, both the mean generator and the commutator vanish as matrices on the full sextet. The returned material receives the same local sector dephasing for every public sign and every contrast. A definite-sector stock is fixed there. Its SWAP booking may still read the material across this seam. On one such gateway per board the opposed source gives negative-sign probability ½, its remote material has zero orthogonal polarization, and explicit post-service exchange gives orthogonal polarization with probability one. [All gateway controls and populations](accessible/results.json)

| Cells | Inert gateways | Geometric ports | Ports material-connected to the actual emitter | Largest connected component, ports |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 12 | 12 | 12 |
| 20 | 8 | 240 | 192 | 192 |
| 80 | 64 | 960 | 48 | 72 |
| 320 | 308 | 3,840 | 48 | 96 |

The audit follows longer active paths wherever the geometric shortest path is inert. With the uniform independent schedule, material in an initially homogeneous, unseeded definite-sector component stays blank through every finite word. Within it the two self signs and the ab sign are positive. Across its boundary the local turn is idle even after a negative ab sign. Induction establishes this conclusion at arbitrary exposure. At each positive edge the fixed analyzer has nonzero orthogonal weight in at least one orientation, so every port in the emitter component has a strictly positive first-arrival probability. The experiment reports small values logarithmically. The derived connectivity concerns ordinary material under this gateway convention. Choosing subsequent material controls in response to a public message or exchanging the comparison stocks defines another instrument. [Extended design](EXTENSION.md) · [Connectivity and post-service controls](accessible/__main__.py) · [Finite history implication](FrontRecords.lean)

## What kind of disturbance arrives?

In the nominated triplets each $U_e$ is real. On paired ordinary histories starting from opposite circular source rays, the two preparations are complex conjugates. Each possible native sign has identical probability. Under a common sign the source retains this conjugation relation and every other stock receives the same local turn on the same real input. Induction on a finite word therefore equates the entire public tape and every terminal remote effect, including a complex analyzer. The source polarimeter reads +1 and −1. At a named neighbor the corresponding ordinary means are both zero. A deliberate native-service-plus-SWAP control gives +0.03091 and −0.03091 per original start. The full-pair checks and 4,608 literal paired services cover this distinction. [Helicity plates](results.json) · [Full-register regression](test_front.py)

For a small coherent tilt $x$, the first incident ab sign has negative probability (\sin^2$x$/2). Before the first active booking the remote material is identical to the unperturbed medium. With $B$ finite witnesses, $t$ offers and incidence probability $h$ per independent offer, the probability of any active booking is exactly

$$
1-\left[1-h\left\{1-(1-\sin^2 x/2)^B\right\}\right]^t
   \le t h B x^2/2 .
$$

This bounds the change of any probability of a remote-material or public-tape event over the same finite horizon. A signed mean whose values range from −1 to +1 can change by at most twice that bound. The small-tilt remote linear susceptibility vanishes at fixed finite power, including for a responsive polarized medium. This estimate is nonuniform in exposure and in the number of booking witnesses. A massive finite matter wave still needs a coherently transported spatial excitation and a temporal phase satisfying the measured recurrence. [Finite bound](FrontRecords.lean) · [Independent clock and spatial-phase theorem](../../../../../../Lean/Screen/OPHScreen/ClockedMatterWaveRecords.lean)

Run the following checks from the repository root.

~~~sh
python -B -m model.candidate_laws.mamenas_visser.openwave.row_30.polarized_front --check
python -B -m model.candidate_laws.mamenas_visser.openwave.row_30.polarized_front.accessible --check
python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_30/polarized_front
~~~
