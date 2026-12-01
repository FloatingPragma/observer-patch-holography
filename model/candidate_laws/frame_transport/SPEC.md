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

## Registered transfers between framed cells

A registered observer can read a transfer that has no continuation under the declared link field. On the first external seam of the 20-cell carrier, prepare endpoint loads (2,0), offset each on a distinct port, and put one unit on each other port. Both cells total twelve. The native write returns (1,1) and records (coin,+2) with probability 1/2 for each coin. The cell totals become 11 and 13. Further registered writes have ordinary port and contrast records.

For a framed charge $q$, multiplication of the twenty prescribed face phases gives $\exp(2\pi i qN/12)$ at cell total $N$. Each port enters five faces. Each oriented seam cancels its reverse, so the product of the phases of any actual link table is one. The odd-charge signs also multiply to one. Conversely, when the product is one, elimination along a spanning tree of the dual faces constructs a phase solution. Charges +2 and −3 together require $N$ divisible by twelve. Neither charge has a field at 11 or 13. Even the isolated registered generator has a nonzero exchange matrix element out of this domain on the chosen input. [Native crossing and exhaustive enumeration](flux_closure.py)

Select writes on the internal seams of these two cells and their shared boundary seam, with fresh blank collars. The only two-cell registered preparations safe under *every* selected write belong to the span of the three common uniform loads (0, 1 or 2). Unequal gateway loads can move immediately. For equal gateway loads, choose the nearest port with a different value and carry that difference to the mouth along a shortest internal path. The native table supplies a coin at each step. Enumerating all 73,791 legal placements per cell by gateway load and nearest differing port counts 3,628,401,750 pairs with a one-write witness, 1,816,690,042 with two, and 19,886 with three. On a sharp input the witness has probability at least 1/8. The sum after each write and the retained signed contrast recover its input, so distinct inputs cannot cancel on a failing branch, even with a reference. This tests the registered constituent seam. The separate gateway service on whole framed contents has a different input and record.

This also gives the maximal safe registered span on a connected federation. All twelve choices of gateway mouth have the same nearest-defect profile. If any adjacent pair fails the two-cell condition, its witness runs with all other gateways held. If every pair satisfies it, connectivity forces one common load on every port. Thus the safe span has dimension three on each of the 20-, 80- and 320-cell boards. This quantifier permits the choice of seam schedule to depend on the preparation.

### Two continuation laws

The **boundary-counter law** gives each external seam an oriented cyclic register $j$. A registered transfer $a\to a'$ at its first end shifts $j$ by $a-a'$. At its respective mouths each cell adds $+j$ or $-j$ to the ternary load vector when it computes its link field. This signed effective source can exceed the physical port alphabet. External transfers preserve it pointwise and internal transfers preserve its total. Start with zero exports and native legal cell totals. An isolated registered operator lifts by conjugating its tensor product with the counter identity by subtraction of the instantaneous first-port load. The write, complete echo and continuous seam flow consequently compose coherently, including across counter wrap. A charged seam uses the corresponding link phase on every transferred unit.

For the declared least-norm port chart, let $C$ be oriented face–seam incidence, $M$ unsigned face–port incidence and $u$ the native seam table. A source vector with mean $m$ gives link turns $mu/20 + C^{+} M(x-m\mathbf{1})/60$, apart from the fixed odd-charge sign. The rational columns of this map have joint denominator 240, with period 240 for each independent mouth shift when preserving both charges and the legal total. One 240-state quantum register per external seam suffices. The two species' face phases have joint period 60. Open-path chart phases and closed-face readings thus have different storage requirements. [Field and complete seam operators](flux_completion.py)

The **equal-share law** uses only the raw cell loads. Round their mean to the nearest integer, taking the upper value on ties. Subtract the difference between the mean and this rounded value equally from all twelve ports before computing the same link field. Both laws reproduce the native field on legal inputs with zero exports. Both retain every outcome of the registered write. The cell-wide field calculation, counter, or equal allocation is a supplied design choice. Neither law supplies a spatial clock or an empirical fit.

### Distinguishing the laws at a port

After the (2,0) crossing, hold the registered loads fixed on separate repetitions of each coin branch. For each of the two cells, each charge and every sharp starting port, measure all twelve destinations at exposures 1/8, 1/4 and 3/8. The largest total variation over starting ports at 3/8 lies between 0.00151 and 0.00203 across the four cell/charge pairs. These are ideal port probabilities of the two laws under identical preparations. The localized and the equally spread effective sources differ by 11/12 at the mouth.

For directed seams, the cubic coefficient in the reciprocal arrival difference is $C^T\sin(2\pi |q| Mx/60)/4$ with the native hopping sign and odd-charge phase. The connected dual graph determines these face sines up to a common offset. On face sums in [1.5,4.5], both charge responses are monotone. The known source total twelve requires the twenty inverse sines in face units to sum to sixty and fixes the offset. $M^T M=5I+2A$ for the icosahedral adjacency $A$, with least eigenvalue $5-2\sqrt{5}>0$. The source is consequently unique on this branch. At exposures in the ratio 1:2:3, extrapolation weights 3/2, −3/5 and 1/10 cancel the fifth and seventh orders. Walk counts and the spectral Taylor remainder bound the error in each cubic coefficient by 0.00001233 and each inferred port by 0.00601 (+2) or 0.01505 (−3) on the fixture. The inverse uses a known generator family, winding and sine branch. Sharp port readings alone also admit the conjugate alternative $-H^*$. [Reader, forward checks and bounds](flux_readout.py)

The full arrival table supplies a check beyond its reciprocal differences. Uniform and identity tables both mimic the zero reciprocal signal and fail forward prediction at the inferred source. For each of the four cell/charge pairs one can also test the two specified laws directly by likelihood on independent repetitions of the 36 start/exposure settings. Enclosing every arrival amplitude by a bounded integer Taylor calculation gives a sufficient total of 340,560 to 1,147,212 trials, depending on the pair, for at most 1% error under either law. This resource bound assumes ideal preparation, readout and the two exact alternatives. Both coin branches give the same conditional tables. No finite-shot records enter the calculation.

The inverse includes sources at both endpoints of the face-sum interval. If the centered face sines have error at most $d$, shifting their common offset by $-d$ or $+d$ from the true offset brackets the required winding. Clipping each sine to the declared interval preserves that ordering. The fitted sines therefore differ from the true ones by at most $2d$, including at a saturated face. All face values are constant across any plateau of the winding equation since each increases monotonically with the offset.

### What an observer can recover after a closed circuit

A scheduled π pulse of a single registered seam swaps (2,1) with (1,2) and returns its entire native collar to blank. Move a single excess unit against a background of ones and leave a compensating hole at the origin cell. A thirteen-pulse circuit on the 20-cell board restores every raw load and collar. It changes the signed exports at the entry and exit mouths. Use an oriented triangular face containing the exit and excluding the entry. A supplied controlled probe either stays at its starting port or executes three isolated framed seam transfers around that face. Two binary reference settings recover the real and imaginary parts of the loop amplitude. Each circuit advances its phase by $2\pi q/60$. The single-charge periods are 30 and 20, and together the two readings distinguish all sixty histories. The equal-share field gives one distribution at the restored loads. These are probabilities on repeated preparations with a supplied phase reference and addressed pulses.

More generally, on the three tested carrier graphs with $V$ cells and $E$ external seams, fix the initial loads and supply the final raw loads. The minimum number of **deterministic classical memory states** reproducing all localized face probabilities is $60^{E-V+1}$. For sufficiency, store each non-tree seam's export modulo sixty. The known divergence (initial minus final total at each cell) fixes all tree exports by leaf elimination. For necessity, move the excess out along a tree, across one chosen chord and back along the tree, avoiding the hole. This restores all raw loads and collars and increments just that chord among the non-tree edges. Concatenation realizes every chord residue vector on one preparation. Each mouth has a face containing neither of its other two mouths. The two-charge phase measurements there distinguish different exports, so merging any two of these histories loses a record distribution. Any retained schedule information used by the reader counts as memory. The sharp capacities are 65, 243 and 952 jointly encoded bits on 20, 80 and 320 cells. They concern exact reproducibility of probabilities given the stated apparatus. General quantum memory and single-shot discrimination require separate bounds. [Circuit and memory proof](flux_history.py) · [Replay receipt](flux_audit.json)

## Records

Observers read the load of each species at a port and the written label of each seam memory. A written label reads the contrast of the two loads the seam held. On the registered load the readers, clocks and services are Interval Echo's. No reading compares a load a with a load b: the two counts are conserved separately, and a relative phase between them enters no record without a reference that carries both.

## Receipt

`python -m model run --law frame_transport` recomputes every number of the [receipt](results.json) from this specification and compares it with the stored file. [Witnesses](witness.py) · [Tests](test_frame_transport.py)
