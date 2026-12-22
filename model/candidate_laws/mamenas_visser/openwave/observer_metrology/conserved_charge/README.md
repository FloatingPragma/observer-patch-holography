# What counts as a conserved charge at one port?

**There is exactly one independent, nonconstant sharp label that every internal repair at a port preserves.** It is the binary sector recorded by the port observer. Every conserved one-port Hermitian meter assigns a number to each of those two sectors. The classification holds at all twelve addresses of the registered cell at any common positive contrast, even if each address uses a different meter. It also holds for a meter required to survive all allowed bookings. [Complete detector counts](counts.json.gz) · [Protocol](PROTOCOL.md) · [Finite identities](LocalCharge.lean)

## What the two observers recorded

Each simulated station calibrated all 36 independent real directions of a Hermitian one-port meter. It prepared each of 36 rays and measured the response of each of 36 yes/no detectors on independent copies before and after a booked service. Three rays with their sector weights summed give a sector detector. Both stations counted zero opposite-sector clicks in 111,325,552,312,320 such simulated binomial trials apiece. Each lab also booked maximal contrast on a separate stock of orthogonal copies and retained every refused booking. The detector trials use that public setting. The experiment measures the law on a calibrated cell. Its two material sectors and ascending seam orientations are the ones used in the sphere construction. [Preparation and reduction](__main__.py) · [Candidate specification](../../../SPEC.md)

| Services offered to the same port | Directions the two stations resolved as changing | Exact dimension of the conserved space |
| --- | ---: | ---: |
| Five incident services, fixed positive contrast | 34 | 2 |
| One fixed incident service | 30 | 6 |
| Turn disabled, sector measurement retained | 18 | 18 |

All twelve measured port ranks agreed in both stations. For the full menu the smallest resolved singular value was 0.18565 or larger, compared with a simultaneous counting error below 0.00178. Each count difference compares served and idle readings, and its kernel gives the coefficients of every meter with invariant mean on these preparations. The two sector projectors supply the two exact independent invariants. Together the finite bound on rank and those identities establish the dimension on the measured construction at joint 99% counting coverage. The argument below proves the same classification for ideal channels throughout the specified positive-contrast domain. [Both stations’ singular spectra and intervals](results.json)

## Why the sector meter exhausts the possibilities

Write $Q$ for the Hermitian meter. Invariance of its mean on every input means $\mathcal T^*(Q)=Q$. The two projectors in the service make the output of $\mathcal T^*$ block diagonal. Within either three-dimensional block this equation says that $Q$ commutes with the booked real rotation. The angle $\gamma$ lies strictly between zero and $\pi$ at every positive allowed contrast. Indeed the seam angle is $(\pi/5)\|v+w\|s\sqrt{4+s^2}/8$, with $\|v+w\|<4$ and $s\le\sqrt2$. Subtracting the inverse rotation from the rotation gives $2\sin(\gamma)$ times the cross-product matrix of its unit axis, with sign set by orientation. Thus each service fixes the same meters as the corresponding rotation generator. At zero contrast alone, sector dephasing allows any block-diagonal meter.

At a port with vector $v$, each neighbour $w$ gives an axis proportional to $v+w+\epsilon (s/2)v\times w$. The sign $\epsilon$ records whether the port is the first or second endpoint in the booked order. At least two of the five neighbours share that sign. Both axes have the same strictly positive projection on $v$, since $v\cdot(v+w)=2+2x$ at each internal edge, for either golden-coordinate root $x=(1\pm\sqrt5)/2$. Parallelism would therefore make the axes equal. Their difference dotted with the neighbour difference $d$ instead gives $\|d\|^2>0$. The executable checks the geometry at all 30 edges exactly using $x^2=x+1$ and identifies a witness pair at each port.

Choose orthonormal coordinates with the first axis along $z$ and the second in the $xz$ plane with a nonzero $x$ component. Commuting with both generators then implies commuting with the standard $x$ and $z$ generators. Their only common complex matrices are scalar multiples of the identity, as the finite matrix calculation and Lean lemma verify. The converse follows because every registered turn preserves each sector. Hence $Q=q_0P_0+q_1P_1$ with real $q_0,q_1$. The nontrivial sharp projections are $P_0$ and its complement $P_1$. For one seam the two blocks each have three distinct rotation eigenvalues; disabling every turn leaves both entire Hermitian blocks invariant. [Coordinate and matrix checks](__main__.py) · [Two-axis and additive-charge lemmas](LocalCharge.lean)

## What this establishes for a charged current

Suppose independent meters on the two delivered specimens define an additive charge $Q_a+Q_b$ conserved on **every** product preparation under a booked product service. Each endpoint channel fixes the maximally mixed preparation. Replacing the second input with that stationary host shows that the first local mean is conserved; interchanging endpoints gives the other. Requiring conservation across every incident service therefore reduces each local contribution to a sector meter. Every native Kraus operator preserves its sector. After a sharp local sector reading, even an adaptive sequence of subsequent bookings leaves that label at its original address. The same argument applies to a sum over ports when the other contributions are on stationary hosts. [Law and product service](../../../SPEC.md) · [Exact additive implication](LocalCharge.lean)

A transfer of this particular additive charge between ports is thus excluded by the law. A charge read from several ports jointly, a field carrying part of the measured total, or a quantity conserved only within a particular excitation sector makes a different experimental proposal. The outcome classifies measurements on delivered six-level ports with $Q_p=0$ and the full internal seam menu. It does not classify every excitation that observers might record on the federation. [Signed W matter transfers](../weak/README.md) · [Impulse and work measurements](../charge/README.md)

From the RER root, replay with

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_metrology.conserved_charge --check
.venv/bin/python -B -m pytest -q -W error model/candidate_laws/mamenas_visser/openwave/observer_metrology/conserved_charge
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/observer_metrology/conserved_charge/LocalCharge.lean)
~~~
