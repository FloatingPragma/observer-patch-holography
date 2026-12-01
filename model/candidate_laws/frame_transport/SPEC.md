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

With the ports at the coordinates of the carrier, the integers `u` sum to 1 modulo 20 around every face read anticlockwise from outside. A unit port load therefore sees eleven units of 2π/20 through every face. A load of port load `l` sees `11 l` units modulo 20: none for the registered load, 2 for load a and 7 for load b. Any table with the same face sums differs from this one by one phase at each port and gives the same records. A seam between two cells carries no link phase in the registered port labelling. No face of the carrier contains such a seam, so this value is a free setting.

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

## Registered interference and charged port readout

In the experimental coherent extension a sharp registered placement $n$ controls its native phased charged seam. On superpositions the extension applies the direct sum of those same unitaries without an additional source phase or reset. Both species stay on one cell. The observer prepares sharp loads, addresses individual seams, holds other terms off and reads occupations at specified ports. One charged load supplies both the active arm and the phase reference. [Pulse implementation](face_probe.py) · [Records](probe_records.json)

**A charged probe changes a later registered reading.** Put two registered units at port 0, none at port 2 and one at each other port. Denote this placement by $x$ and its exchange on seam (0,1) by $y$. An isolated registered pulse of exposure $\pi/2$ splits $x$ between these legal total-twelve placements. A pulse of $3\pi/2$ recombines them. For the charged probe the active port is 0 and the bypass is 1. Three addressed $\pi$ transfers carry the active arm along $0,11,5,0$. The bypass sees three empty seams. At agreement energy eight the isolated charged transfer gives the link phase, and the full seam generators return every collar to blank.

For face sum $s$ and charge $q$ the active arm acquires $\exp(2\pi i q(s+30)/60)$ per circuit. The face sums are four on $x$ and three on $y$. After fifteen circuits for +2 or ten for −3, the amplitude is minus one exactly when the source is $y$ and the probe is active. The bypass gives unit amplitude on both sources. These four amplitudes and the vanishing leakage specify a controlled sign for arbitrary code inputs, including inputs entangled with another register.

On the occupied exchange pair the blank-collar generator is $8I+(I-T)/2$, where the phased swap obeys $T^2=I$. Its pulse at exposure $t$ is $e^{-i(8+1/2)t}[\cos(t/2)I+i\sin(t/2)T]$. At $t=\pi$ this gives $T$ exactly. The vacuum on the two addressed ports has zero generator and stays fixed on the bypass branch.

Prepare the probe from the bypass by a seam pulse of exposure $\tau$, then split and recombine the registered source around the circuits. Port 0 reports two registered units with probability $\cos^2(\tau/2)$ and one unit otherwise. It reads two with the probe on the bypass and one with it on the active path. At $\tau=\pi/2$ the outcomes are equiprobable. A source-independent field gives a full registered return for either arm. Irreversibly copying the source path gives a half return even when the circuit is undone.

For the complementary measurement, prepare the probe at the same source setting in both comparisons, select $x$ or $y$ by a registered exchange, and undo that setting before the common charged analyser. At analyser exposure $3\pi/2$ the active port reports the probe with probability $(1-\sin\tau)/2$ for $x$ and $(1+\sin\tau)/2$ for $y$. The bypass has the complementary probability and every other port has zero. The two distributions have total variation $|\sin\tau|$. The squared registered contrast plus the squared probe distinguishability is one at all seven tested settings.

For any signed winding $r$, put $w=\sin^2(\tau/2)$ and $c=\cos(2\pi q r/60)$. The complete joint distribution gives $(x,\mathrm{bypass})$ probability $1-w$, $(x,\mathrm{active})$ probability $w(1+c)/2$, and $(y,\mathrm{active})$ probability $w(1-c)/2$. Every other port pair has zero probability. The replay compares each entry for both orientations through a full period.

**What an undisturbed source can reveal.** Suppose a quantum operation preserves every sharp registered placement. With a fixed pure probe and the complete environment included, its isometry has the form $|n\rangle\mapsto |n\rangle|e_n\rangle$. Ignoring the apparatus multiplies the $n,m$ registered coherence by $\langle e_m|e_n\rangle$. For apparatus readings with outcome laws $p_n,p_m$, the magnitude of this overlap is at most $\sum_r\sqrt{p_n(r)p_m(r)}$ by Cauchy–Schwarz on the outcome branches. Different port probabilities therefore exclude a registered identity channel on that pair. This constraint holds for every quantum extension with those sharp preparations and records. The deterministic Ramsey flip tests the specified coherent extension.

**Reading all twelve loads.** A balanced splitter sends the probe onto an active face arm and its bypass. Reversing the splitter after one circuit gives an active-port probability $(1-\cos(2\pi q(s+30)/60))/2$. This identifies all seven face sums on either charge. The same source controls splitter and analyser, so their link phases cancel. With 2,048 independent preparations on each of twenty faces, the decoder assigns a face sum to each integer count by binomial likelihood and checks all faces against the ternary placement. A rejected reconstruction counts as an error. Rational binomial tail bounds at the implemented thresholds put the whole-placement error at most 502,109 parts per billion for +2 and one part per billion for −3. These bounds assume ideal instruments. [Reader and error calculation](source_reader.py)

The −3 probe also gives an exact adaptive readout. Use twelve face rows of the incidence matrix independent modulo two. Their determinant is odd, so they are invertible modulo four. On a face write $k=s+30$ modulo four. Ten circuits give the sign $(-1)^k$ and hence its parity in one binary port report. For an even $k$, five circuits give $(-1)^{k/2}$. For odd entries, choose the first odd face as a reference. Five circuits around each of that face and another odd face read their even sum modulo four. The connecting walk goes out and back while avoiding the bypass. The transcript determines all twelve residues up to simultaneous negation. Subtract the known face offset and invert the face rows to obtain $n$ or $-n$ modulo four. A port with one load rules out its negative, which would carry three. If all loads are even the two choices coincide.

The replay checks the complex face amplitudes from the native generators on all 73,791 legal placements. It feeds physical port IDs alone to the decoder and counts every addressed transport, splitter and analyser pulse. With an odd report in the first round, 72,865 placements take 23 probes and 571 to 754 pulses. The other 926 take 24 probes and 588 pulses. Each preparation uses one fresh charged load and one binary report. Blank collars can be reused. Preparation, recording, and the schedule controller are supplied. Under ideal execution the complete transcript identifies one placement with certainty, so discarding it dephases the source in the occupation basis. With conditional error probability at most $\epsilon$ per binary report along the intended history, the probability of a wrong or rejected reconstruction is at most $24\epsilon$. These are internal source measurements in the finite cell. They give no particle identification or physical time calibration.

The [decoder test](test_face_probe.py) enumerates all 8,390,656 binary histories permitted by the adaptive schedule. Exactly 73,791 have a legal preimage, one per source. It checks every accepted reconstruction against the forward face signs and rejects the other 8,316,865 histories.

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

`python -m model run --law frame_transport` recomputes every number of the [receipt](results.json) from this specification and compares it with the stored file. [Witnesses](witness.py) · [Tests](test_frame_transport.py)

`python -B -O -m model.candidate_laws.frame_transport.probe_replay` verifies the [registered interference and source readout](probe_records.json) against the native generators. [Instrument tests](test_face_probe.py)
