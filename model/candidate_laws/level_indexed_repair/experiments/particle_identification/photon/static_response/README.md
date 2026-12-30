# How much of a static field response comes from the catchers?

**Moving one catcher one contact farther away predicts a change at the opposite side of a six-station ring.** With a launch at 33360896, that station originally issued an average of 9/20 payments per door per launch. After moving only the catcher attached to 32670721, it issued 23/51. The difference, 1/1020, follows from the original response and the fraction of payments that the promoted catcher sends back. All 36 source–receiver predictions agree exactly. The same ordered flights occur on the complete Level 1 sphere. [Level 202 books](books.json.gz) · [Level 1 books](small.json.gz) · [Registered experiment](PLAN.md)

### Preparation and measurements (2a, 2b)

The physical Level 202 ring, in order, is 32670721, 33358336, 33363969, 33360896, 32674305 and 32676864. Each station starts with one resident. Its exterior neighbour can be vacant and hold the first arriving payment, or can start with one resident and forward the surplus. In the second case it has two farther vacant neighbours and one route back to the ring. Use the three preparations below. All the other stations start vacant. Seed one unmarked surplus at a named ring source and let the ordinary repair run freely to its first capture. Each station records its incoming and outgoing doors in order. The one available surplus and the matching bilateral receipts determine the full path. The observable here is the number of payments on a physical contact per launch. No duration or contact length enters the calculation.

Repeat each release on a fresh prepared copy. Restore the initial resident stocks, carrying forward the next doors indicated by the preceding payments. Stop when the initial doors of all active stations recur. These are exact averages over a specified finite cycle of preparations. A continuous history beyond capture and a distribution over general initial conditions would be different experiments.

| Exterior neighbours initially able to forward | Launches to recur for each of the six sources | Total launches |
|---|---|---:|
| None | 40 each | 240 |
| All six | 770 each | 4,620 |
| Only the neighbour of 32670721 | 34, 816, 272, 51, 272, 816 | 2,261 |

The complete 80-home Level 1 sphere admits the same ring, six first neighbours and twelve distinct farther catchers with matching outgoing cyclic orders. The reader compares every ordered path in all 7,121 launches after identifying corresponding contacts. Two physical collars of widths four and six at Level 202 yield identical books. This identifies a local response shared by those preparations across levels. [Level 1 mounting](../../joint/exit_charge/cyclic/levels/README.md) · [Level 202 acquisition](acquire.py) · [Complete-sphere acquisition](small.py)

### Predicting the detector change

Write $G_{is}$ for the average number of times station $i$ pays through its exterior door after launch at $s$. Over a closed door cycle, each of its other two doors issues exactly as many payments. A promoted neighbour returns exactly one third of its incoming payments and sends the remaining two thirds to the farther catchers. A vacant neighbour holds the entire first payment. The retained fraction $\ell_i$ is therefore 2/3 beside a promoted neighbour and 1 elsewhere.

Let $L$ act on a ring reading by twice its value minus the values of its two ring neighbours. Counting the incoming tickets, the launched work and the three outgoing streams gives the full response equation

$$
(L+\operatorname{diag}(\ell))G=I .
$$

Its inverse is unique because $L$ is positive semidefinite and every measured loss is positive. When all catchers are equally far, the smallest eigenvalue of the inverse response is 1 or 2/3, exactly the measured boundary loss on those respective mountings. If a uniform extra term $\mu^2 I$ is allowed in this **static scalar equation** with the same measured contacts and loss, the only compatible value is zero. The result concerns this observable and normalization. Inferring a photon's inertial rest mass would require an independent connection to propagation of a transverse electromagnetic excitation.

For the held preparation, let $G_0$ be the original response and label 32670721 by 0. Promoting its neighbour lowers a single diagonal entry of the inverse by 1/3. Multiplication gives the prediction for every pair before using the changed response,

$$
G'_{ij}=G_{0,ij}+\frac{G_{0,i0}G_{0,0j}}{3-G_{0,00}} .
$$

For a launch opposite the change, the response at station 0 rises from 1/20 to 1/17. At the launching station it rises from 9/20 to 23/51. These changes can be read directly from the tickets. [Independent check of all columns](read.py)

### A propagation control with the same static response

A walker that chooses each of the three doors independently with probability 1/3 has the same expected payments per door and exit fractions on all three mountings. It reaches a catcher with probability one because every active site has a finite path to a catcher of positive probability on this finite graph. Its expected flows consequently solve the same invertible equations. The individual local histories distinguish the processes. After a launch from $s$, the sequence $s\to s+1\to s\to s+1$ would have probability 1/27 for the independent choices. The reference rule advances the source door on its first payment. On the near, far and single-promoted mountings the first two steps occurred 36, 720 and 222 times respectively. None continued along that same door. The static gap alone therefore gives no identification of the propagating particle or its energy–momentum relation.

Run `python3 -IBS read.py` for the archive-only comparison, including every paid path at both levels. With the native dependencies, `python3 -IB acquire.py` and `python3 -IB small.py` reacquire the two archives.

A second survey reconstructs the same static response from work that competing receivers can buy. [Experiment and controls](target_work/README.md)

Six observers used these same counts to fit a three-dimensional inverse-distance law. Two arrangements admit a fit. On the asymmetric arrangement neither predicted placement of the sixth station reproduces its withheld reading. [Observer ranges and exact test](six_ranges/README.md)

[One grant on two rings](carried_circulation/README.md). Six extra units of source-face contrast leave the second ring and terminal work unchanged on a matched single flight. Turning the receiving ring reverses its own face reading.
