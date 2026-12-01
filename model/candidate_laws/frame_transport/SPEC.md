# Frame transport

Frame transport is a repair and transport law on the common spherical echosahedral carrier. One seam law acts on every seam: Interval Echo's echo, with a transport phase on every unit of load that the seam delivers. Three species of load share the ports. The registered load is Interval Echo's load. Two framed loads carry the port loads +2 and −3 and obey exclusion. Every species has its own seam memory. The registered loads of a cell give the link phase of its seams, and no other term couples two species. [Law](law.py) · [Port turn service](turns.py) · [Candidate interface](candidate.py)

## Registers

| Species | Port load | States of a port | Exchange | States of its seam memory |
| --- | ---: | --- | --- | --- |
| registered | 0 | loads 0, 1, 2 | as registers | 11: blank and ten labels (coin, contrast), contrast −2 to 2 |
| a | +2 | loads 0, 1 | as a fermionic mode | 7: blank and six labels (coin, contrast), contrast −1 to 1 |
| b | −3 | loads 0, 1 | as a fermionic mode | 7: blank and six labels (coin, contrast), contrast −1 to 1 |

A port holds one register of each species, 3 × 2 × 2 = 12 states. A seam holds one memory of each species, 11 × 7 × 7 = 539 states. The registered load keeps every setting of Interval Echo: its agreement energy κ = 8, its patch clock, its services, its priority window and its current service. [Interval Echo specification](../interval_echo/SPEC.md)

## Link field

Every seam of a cell carries one link phase, the same for every species. The registered loads of the cell give it. One unit of the registered load at a port turns a unit port load by one twelfth of a turn around that port, 2π/60 through each of the five faces at the port. A face with ports `a`, `b` and `c` therefore holds `n_a + n_b + n_c` units of 2π/60 for a unit port load. A unit of odd port load takes the further sign −1 on every seam with odd `u` in the table below, which is −1 around every face. A framed load is defined on a cell whose registered loads total a multiple of twelve. For any other total the turn round the whole cell is no whole number. [Link field from the loads](law.py)

On a cell with one unit of the registered load at every port, the link phase for a unit port load moving from port `a` to port `b` is `φ[a, b] = 2π · 11 · u[a, b] / 20`, with `u[b, a] = −u[a, b]` and the integers `u` of this table. One of the eleven units is the turn that the registered loads give, and ten are the sign of an odd port load. The seams are those of `CELL_SEAMS` with `a < b`. For another placement of twelve units the link phase is this table plus the field of least norm whose face sums are the deviations of the loads from one unit at every port.

| Seam | u | Seam | u | Seam | u | Seam | u | Seam | u |
| --- | ---: | --- | ---: | --- | ---: | --- | ---: | --- | ---: |
| (0, 1) | 5 | (1, 7) | −2 | (2, 10) | 2 | (4, 5) | 0 | (6, 8) | 0 |
| (0, 5) | −8 | (1, 8) | 0 | (2, 11) | 0 | (4, 9) | −1 | (6, 10) | 0 |
| (0, 7) | 2 | (1, 9) | 3 | (3, 4) | 0 | (4, 11) | 2 | (7, 8) | 1 |
| (0, 10) | 0 | (2, 3) | 0 | (3, 6) | 0 | (5, 9) | −2 | (7, 10) | −1 |
| (0, 11) | −4 | (2, 4) | −1 | (3, 8) | −1 | (5, 11) | 3 | (8, 9) | 2 |
| (1, 5) | 6 | (2, 6) | 1 | (3, 9) | 0 | (6, 7) | 0 | (10, 11) | −3 |

With the ports at the coordinates of the carrier, the integers `u` sum to 1 modulo 20 around every face read anticlockwise from outside. A unit port load therefore sees eleven units of 2π/20 through every face. A load of port load `l` sees `11 l` units modulo 20: none for the registered load, 2 for load a and 7 for load b. Within one cell, any table with the same face sums differs by a phase at each port and gives the same occupation records in the corresponding chart. The published gateway phases are zero. Internal triangular face sums leave observable choices between cells.

### Measuring the phases between cells

One registered unit occupies every port. Compare static assignments of the twenty native phase residues to the gateways, holding the internal law fixed. One cell starts a charged load on a bypass port, splits it onto an adjacent active port, sends that arm around a face of the spherical cell graph and undoes the split. These faces visit five or six cells. Each crossing uses a physical seam of the carrier. Inside each cell use the first shortest seam path in lexicographic order from the lower gateway port, reversed for opposite traversal. Rotate each cell cycle to start at its least cell and choose the lexicographically smaller of the two sorted lists of oriented cycles. The bypass stays off the walk. Preparations, addressed seam control, exposures and port reads are supplied. [Routes and phase equations](gateway_flux.py)

On the occupied pair the blank-collar generator is $8I+(I-T)/2$, with $T$ the phased swap. A pulse of exposure $\pi$ gives $T$ exactly. The empty addressed pair has zero cost. With splitter exposure $\pi/2$ and analyser exposure $3\pi/2$, the active-port probability for loop residue $h$ and charge $q$ is $\sin^2(\pi qh/20)$. The bypass has the complementary probability and all other ports have zero. Inserting a positively oriented internal triangle at the active port replaces $h$ by $h+11$. This gives two cosines with a known phase difference whose sine is nonzero. They determine $qh$ modulo twenty. Charge −3 determines $h$ uniquely. Charge +2 determines it modulo ten. No reading compares species phases. On the first face a calibrated return compares a single half-turn change on one gateway with the published table. Both laws put +2 on the bypass. The changed law puts −3 on the active port with certainty and the published law puts it on the bypass. [Native pulse and count reader](gateway_meter.py)

Let $b$ be the face residues for zero gateway phases and let $x$ contain the added gateway residues. The measured residues are $h=b+Dx$ modulo twenty. Each column of $D$ has a +1 and a −1 on the two incident faces. Thus $\sum h=\sum b$. This is sufficient as well. On a spanning tree of the dual graph, solve each leaf equation with its incident gateway and pass its residual to the parent. The root equation holds precisely when the sums agree. Two solutions for the same readings differ by one phase per cell: integrate their difference along a spanning tree of the cell graph. Every other edge closes a cycle bounding a sum of faces on the sphere and therefore gives the same potential difference. Such a rephasing preserves the occupation instruments. There are $F-1$ independent residues for $F$ faces. This proof works in the native residue ring, including its noninvertible even elements.

| Cells | Faces | Independent gateway residues | Sum for first shortest paths | Sum for last shortest paths | Sum for paths in one tree per cell |
|---:|---:|---:|---:|---:|---:|
| 20 | 12 | 11 | 8 | 8 | 0 |
| 80 | 42 | 41 | 16 | 12 | 0 |
| 320 | 162 | 161 | 16 | 12 | 0 |

No gateway law in this class makes every first-shortest face reading phase-neutral. The dual-tree solution concentrates the residual on one face and gives zero on every other face. For tree routes the internal contributions are differences of port potentials on the tree, and there is a gateway assignment giving zero everywhere. The replay measures both constructions. The obstruction belongs to the specified round trips. It places no requirement of flatness on the candidate and supplies no continuum curvature measurement.

With 8,192 independent trials per setting per face, use the nearest pair of active-port probabilities in maximum norm for charge −3. The separation of different pairs is at least $\sin(\pi/20)\sqrt{(1-|\cos(7\pi/10)|)/2}>1/15$, by subtracting the two cosines in each setting. Errors less than $1/30$ in both frequencies thus suffice. Hoeffding's inequality and a union bound give whole-federation error at most $4F\exp(-2\cdot8192/900)$, including inconsistent reports. The largest of the three integer upper bounds is 9,440 parts per billion. On 320 cells this uses 2,654,208 fresh probes and 56,475,648 addressed pulses. These are ideal sampling budgets. [Replay and resource counts](gateway_phase_records.json)

### Free release across the same gateway

Release a sharp load from the same starting port under the summed one-load generator. The only intervention is a static half-turn change on the first crossed gateway. For +2 the generators are identical. For −3 the two conjugate hopping elements reverse sign. At seam distance $d$ the leading probability at a port is $t^{2d}|\sum_\gamma z^{k_\gamma}|^2/(2^d d!)^2$, with $z=\exp(2\pi i/20)$ and $\gamma$ ranging over every shortest path. Shorter powers cannot reach the port, and diagonal terms cannot enter at order $d$. Reduce the difference of the two squared sums modulo $\Phi_{20}$. The table gives the least distance at which this leading coefficient differs and the least qualifying port ID there. Closer ports can distinguish the laws at later exposure. At exposure 20 even the launch port has a larger return probability under the published law, by at least 566, 2,815 and 5,289 parts per million on the three carriers respectively. [Exact path counts and free evolutions](gateway_release.py) · [Certified returns](gateway_phase_records.json)

| Cells | Release → detector | First differing power at detector | Total variation at exposure 20 | Certified lower bound | Fresh releases for the binary test |
|---:|---|---:|---:|---:|---:|
| 20 | 10 → 42 | 16 | 0.17839 | 0.177848 | 317 |
| 80 | 1 → 218 | 18 | 0.06209 | 0.061051 | 2,683 |
| 320 | 1 → 206 | 18 | 0.08407 | 0.081989 | 1,488 |

The finite-exposure certificate uses integer complex amplitudes with denominator $Q=2^{28}$. Removing the common energy $6\kappa+3$ leaves a Hermitian generator of norm at most three by the absolute row sums. Each rounded real or imaginary hopping component has error below $1/Q$, checked by interval arithmetic. The matrix norm error is at most $12/Q$. In a step of length $1/4$, its contribution on a state of norm at most two is at most $6/Q$ by unitary evolution. The rounded generator times the step has norm below one. Truncating its exponential at degree 14 costs at most $2/15!$ by the integral remainder. Each rounded Taylor term introduces vector error at most $\sqrt{n}/Q$ on $n$ ports, and from the second term its inherited error contracts by at least a factor of two. Exact integer additions thus give step error at most $28\lceil\sqrt n\rceil/Q+2/15!+6/Q$. Unitarity makes the accumulated errors additive, and the bound through 80 steps keeps the state norm below two. The receipt uses a conservative integer upper bound for $\sqrt n$. [Integer propagation and detector events](gateway_release_bound.py)

Count a hit when the observed port lies in the precomputed set where the published law has the larger integer probability. For state error $E$, any event probability differs from its integer estimate by at most $E(2+E)$. Subtract this allowance for each law from the estimated event difference to obtain a positive lower bound $g$. Take $\lceil10/g^2\rceil$ independent releases and threshold the hit frequency at the midpoint of the two estimated probabilities. Under either ideal law the error is at most $\exp(-5)<1\%$. Every detector port counts as a hit or a miss. The exposure is a model setting, and the experiment identifies neither a physical particle nor a physical time unit.

The receipt identifies each hit port by a bit, with ports in ascending order and the least significant bit first in each byte. It bounds the hit probability below for the published law and above for the twisted law. For $N$ releases and a threshold of $k$ hits, the two error events are at most $k-1$ hits under the published law and at least $k$ under the twisted law. The replay verifies the Hoeffding exponent for both integer decisions using the reported bounds. It also compares the square roots of the labelled native probabilities with the integer amplitudes' magnitudes at each exposure. Their Euclidean distance must lie within the state error budget.

## The seam of one species

A seam joins a first port `a` and a second port `b`. The load states are the pairs `(n_a, n_b)` and the memory labels are `(c, d)` with coin `c` and contrast `d`. The native event of the registered seam balances the two loads: with `s = n_a + n_b` and `p = s mod 2`, coin `c` gives the outputs `y_c = (⌊s/2⌋ + c p, ⌊s/2⌋ + (1 − c) p)`.

- Write. `W |n_a, n_b⟩ = 2^(−1/2) Σ_c exp(i l φ[a, b] k_c) |c, n_a − n_b⟩ |y_c⟩`, where `k_c = n_a − y_c[0]` is the number of units that branch `c` delivers from `a` to `b`.
- Echo. `U = [[0, W*], [W, I − W W*]]` on the blank memory and the written memories. It is a Hermitian unitary.
- Exchange. `T |n_a, n_b⟩ = exp(i l φ[a, b] (n_a − n_b)) |n_b, n_a⟩`. Under exclusion the filled seam takes the sign −1: `T |1, 1⟩ = −|1, 1⟩`.
- Written reversal. `R |c, d⟩ = |c, −d⟩` on the labels. Under exclusion it carries the sign −1 on the written states with `d = 0` and loads (1, 1). With that sign `(R ⊗ I) W = W T`. Without it the identity misses by √2.
- Generator. `G = 0_blank ⊕ [(I − R ⊗ I)/2 + κ D² ⊗ I]` with `D |c, d⟩ = d |c, d⟩`, and the local term `h = U G U`.

On a blank memory the local term reduces to `(I − T)/2 + κ (n_a − n_b)²` on the load states. The generator of a carrier is the sum of the local terms of every seam and species, plus the degree term `κ (6 − d_v) n_v²` of every port `v` of degree `d_v` and species. The agreement energy is κ = 8 for every species. Several loads of one framed species are fermionic modes on the ports in the order of their numbers: a hop from port `p` to port `q` takes the sign `(−1)^m`, with `m` the number of occupied ports between `p` and `q` in that order.

The registered load has port load 0, so its seam is the registered seam of Interval Echo. A framed seam with empty ports and a blank memory contributes no term. An echo on it writes contrast zero on empty ports, and the next echo returns the blank memory.

## One load on one cell

One load of a species on a cell has the generator `(5 − A)/2 + 6κ` on its twelve ports, where `A[b, a] = exp(i l φ[a, b])` on the thirty seams. For a framed species the cell holds one unit of the registered load at every port. Its levels above `6κ` are

| Species | Levels (cost × states) |
| --- | --- |
| registered | 0 × 1, 1.381966 × 3, 3 × 5, 3.618034 × 3 |
| a | 0.690983 × 3, 2.690983 × 5, 3.618034 × 4 |
| b | 1.185672 × 2, 1.912215 × 6, 4.038842 × 4 |

The three states of load a and the two states of load b at least seam cost are the five code levels. A rotation of the cell acts on one load as its port permutation with a compensating phase at each port: with `χ[0] = 0` and `χ[q] = χ[p] + u[r(p), r(q)] − u[p, q]` along the seams, the operator sends port `p` to port `r(p)` with the phase `exp(2πi · 11 l χ[p] / 20)`. The product of two such operators is the operator of the product rotation up to one phase for each species.

## Port turn service

The turn of port `p` is an optional service of one cell on its framed loads. Its generator is the part of the port load of port `p` that the flow of the cell leaves constant on the five code levels,

`turn_p = 2 B_a* |p⟩⟨p| B_a − 3 B_b* |p⟩⟨p| B_b`,

with `B_a` and `B_b` the least-cost levels of the two framed loads. The service applies `exp(i x turn_p)` exactly for a real angle `x`. A central word applies the twelve turns in address order in symmetric steps, 512 or 2048 of them. The registered load has port load 0 and does not answer a turn. Through the link phase it applies turns: one unit of the registered load, taken from its port to another port, held and taken back, acts on the five code levels in eleven of the twelve directions. [Frame witnesses](frames.py)

## The service of a gateway

One cell is one observer. On a cell with one unit of the registered load at every port, the content of an observer is a filling of the five code levels: up to three loads of species a and up to two of species b. A gateway is the seam between a port of one cell and a port of another. Its service is declared for the framed contents of its two observers. [Service and witnesses](gateways.py)

1. Write. For each framed species whose two counts differ by two or more, one load leaves the fuller observer for the other, carried through the chart of the gateway.
2. Reading. Both observers read at which ports their framed loads are found. A load continues in the state of the code level that belongs to that port, `sqrt(12/d) B* |p⟩` for a level with basis `B` of `d` states.
3. Exchange. One fair bit of the gateway and its own event number decides whether the two observers exchange their whole contents, each port carried by the chart.

The shared record of a service is the two signed contrasts and the bit. Each observer holds the ports of its loads. Repair is complete when the counts of each species differ by at most one over the carrier.

Every gateway has a colour, and the three gateways of an observer have three different colours. An observer serves its gateways in the order of their colours, and a gateway acts when it is next for both of its observers. Every draw belongs to a gateway and its event number.

The chart of an observer from one of its gateway ports is the rotation that takes that port to label 0 and its three gateway ports to the least position. The chart of a gateway is the map from the chart of one end to the chart of the other. It carries the gateway port of one end to that of the other.

The class of a content with `n_a` loads of species a and `n_b` loads of species b is `k = 3 n_b − 2 n_a` modulo 6. A service with the shared record `(d_a, d_b, bit)` carries the class `τ = 3 w_b − 2 w_a + bit · (3 (d_b − 2 w_b) − 2 (d_a − 2 w_a))` modulo 6 from the first end of its gateway to the second, where `w = sign(d)` for a contrast of two or more and `w = 0` otherwise. The register of a gateway is the sum of `τ` over its services. The class of an observer's content is its class at the start plus the registers of the gateways of which it is the second end, minus the registers of those of which it is the first end. The register adds no state to the service and acts on no content.

Through the one seam of a gateway the exchange of whole contents is a word of twelve visits. That word is not compiled, and the service is no event of the seam law above.

## Records

Observers read the load of each species at a port and the written label of each seam memory. A written label reads the contrast of the two loads the seam held. On the registered load the readers, clocks and services are Interval Echo's. No reading compares a load a with a load b: the two counts are conserved separately, and a relative phase between them enters no record without a reference that carries both.

## Receipt

Run `python -B -O -W error -m model.candidate_laws.frame_transport.gateway_interference` to reproduce the [gateway receipt](gateway_phase_records.json). With `--ports LEVEL` it prints the addressed routes and both labelled readings. With `--free-ports LEVEL` it prints every free-release port probability for both laws at exposures 1, 5 and 20. With `--passive-test LEVEL` it gives the binary test's port list, shot count and minimum hits for selecting the published law. Levels 0, 1 and 2 have 20, 80 and 320 cells.

`python -m model run --law frame_transport` recomputes every number of the [receipt](results.json) from this specification and compares it with the stored file. [Witnesses](witness.py) · [Tests](test_frame_transport.py)
