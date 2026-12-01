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

### Test of a gateway carrying its input state

The source is the declared gateway on the settled cell, with the code bases, port reading, chart and exchange bit of [the service](gateways.py). Test one +2 load, one −3 load and one of each beside an empty cell. The contrast is at most one for each species. Follow the content whichever observer holds it after the exchange. A local service call is the unit of comparison. The count-balancing driver's stopping time supplies no physical clock.

Prepare each possible owned port ray, or each ordered pair of rays for the two species. Compare an endpoint port reading after one compulsory service reading with the same endpoint after a chart exchange that defers the reading. Retain all intermediate outcomes in the service arm, all endpoint ports, and both values of the bit. Undo only the known port permutation when comparing tables. Compose the one-step kernels to test repeated readings. Any difference between the two endpoint distributions on this common instrument excludes their equality as transport laws.

For arbitrary states within each of those three fixed fillings, keep a reference of the same dimension and every classical branch of the instrument. Compare recovery of a maximally entangled input with coherent chart transport. An entangled output would refute a measure-and-prepare description. The reference comparison tests the channel mathematically. Only the endpoint port comparison uses the candidate's existing reader.

Test separately the write before the port reading on **every** fixed ordered pair of counts that triggers a write, for each species and either direction. A coherent comparison service may retain the two contrasts and the exchange bit and defer individual port readings. Its write must have a state-independent norm on the whole input sector and reproduce the declared joint port law when measured immediately. A failure at any filling excludes that construction on the stated domain. The comparison supplies its own controls and memory. Its existence as a finite instrument does not compile a word of seam operations.

For the intact fillings, compare a family of instruments that retain a port label on every call. Independently for each occupied species replace the native port effect by its mixture with a uniform draw, giving the native effect weight `s`. Use the positive square roots as the operations in the known local chart. Test the complete port effects, endpoint probabilities and optimal reference recovery at strengths 0, 1/4, 1/2, 3/4 and 1 and derive the bound for the full interval. Compare instruments with the same effects, including strong port measurement with classical noise added to the label. The strength is an apparatus choice. No physical comparison value selects it.

On a write that splits two −3 loads beside vacuum, compare both observers' port readings in the common gateway chart. Include all equal-port and unequal-port outcomes, determine the smallest coincidence probability compatible with separable two-load preparations under that reader, and repeat the two readings on the conditional output. This distinguishes correlations created by a write from correlations that survive its port record.

On that same split, use the square-root port operations of strength `s` independently at both ends, then let both observers perform a sharp port read. Compare the unconditional coincidence with the separable bound, the spectrum of the partially transposed two-load state, and the rank of the bipartite amplitude matrix on each retained outcome. Check the five fixed strengths, full strength as a singular endpoint and the predicted boundary `s²=√3/2` on both sides. Retain all first and second label pairs, including zero-probability branches.

### What the two port records determine

Let `B` embed a least-cost code of dimension `d` into the twelve ports. Write `P_p` for the unit projector onto the owned ray proportional to `B*|p⟩`. Rotation covariance and transitivity give the same diagonal `d/12` to the code projector at every port. The port effect is `E_p = (d/12) P_p` and the conditional output is the ray `P_p` in the destination chart. Once the observer has recorded the port, the reference and the received load have a product state on each branch. The bit specifies the receiver in either arm. A decoder using the whole transcript can give a maximally entangled reference overlap of at most `1/d`. Repreparing the owned ray attains it. With one load of each kind the joint effects are products and the best overlap is 1/6 even for a joint decoder. This argument also applies to every instrument with these same rank-one port effects: every Kraus operator for label `p` vanishes on the kernel of `E_p`. The bound assumes the receiver has the routed output and records with an initially independent apparatus.

The port readers distinguish the two laws directly. Put `K[p,q] = (12/d) |(BB*)[p,q]|²`. A final port read after `n` intervening service reads gives row `p` of `K^(n+1)` in the common chart. A deferred read gives row `p` of `K`. The [exact calculation](gateway_records.py) constructs the magnetic adjacency projector over the twentieth cyclotomic field. In the four distance bands of dimensions 1, 3, 5 and 3, the eigenvalues of `K` are respectively `(1,1/2,1/10,0)` for +2 and `(1,0,0,1/3)` for −3. For one of each the kernels multiply. After one service their endpoint distances in total variation are `(1+√5)/16`, `(1+√5)/18` and `(110+43√5)/720` for +2, −3 and the pair. Every starting port, proper chart and exchange arm gives the corresponding distance. Earlier port records still carry classical information when the endpoint distribution approaches uniformity. [Computed endpoint and reference results](gateway_channel.json) · [Reference comparison](gateway_reference.py)

The repair before the reading has a different property. In the common chart its transfer operator `T` removes one occupied giver mode and inserts it at the receiver with the exterior-algebra sign. For giver and receiver counts `n,m` with `n−m≥2`, `T* T = (n−m) I` on every allowed filling. With a vacuum receiver, each transferred mode identifies its input by returning that mode. With an occupied receiver the only case is a full three-mode giver beside one load. The missing giver mode then identifies which of the two receiver modes to return. In both cases each input has `n−m` orthogonal images and different inputs have disjoint support. Unitary changes of chart preserve the identity. Normalizing gives an isometry, including for an input entangled with another register. Its minors are exactly the alternating amplitudes of the declared write. Immediate port detection gives the same probabilities. Equal signed contrasts and distinct total counts occupy orthogonal output sectors. Distinct input sectors with overlapping output ranges need distinguishable flags. For example, the (2,0) write and the idle (1,1) sector both have output counts (1,1). Retaining each signed contrast is sufficient, including on sectors whose ranges are already orthogonal. Reading the flags dephases superpositions across different recorded contrasts. A retained exchange bit and one fresh pair of signed contrast flags per event suffice at this stage. Deferring the ports changes the observer's recorded history. [Write and complete port comparisons](gateway_write.py)

For two −3 loads at one observer beside vacuum, the two-mode giver is full. The write puts the split loads in the antisymmetric state in the common chart. The equal-port effect is `Σ_p E_p ⊗ E_p = (I + Swap)/18`. Indeed the twelve qubit ray directions have zero mean, and their Bloch Gram matrix has three nonzero eigenvalues of four, from the exact −3 port kernel. Their second moment is therefore `I/3`. On a product of two unit vectors `u,v`, the effect has expectation `(1+|⟨u,v⟩|²)/18`. Convex mixtures obey the same lower and upper bounds. Opposite and identical owned ports attain them. The write gives zero coincidences. On recording both ports, both loads continue in the two reported rays. Summing the second pair of readings over all first outcomes gives coincidence probability 2/27. The 1/18 lower bound assumes a fixed two-load preparation and the product of the calibrated local reader effects. The native driver samples the port pair in one joint draw. The second read is a local service applied to its output.

A comparison service reproduces these four port records with classical communication. Write `v_p` for the unit doublet ray at port `p`. The first observer reads a uniform mixture of the twelve rays, so `p` has probability 1/12. Given that label, the second observer prepares the ray at the opposite port, orthogonal to `v_p`. Its conditional probability for `q` is `(1−|⟨v_p,v_q⟩|²)/6`, giving the same joint probability as the signed split. Both observers then prepare their recorded rays for the local reread. This reproduces the full conditional reread law on every first pair of positive weight. A message with twelve possible values suffices. Preparing the parallel ray instead gives first-read coincidence 1/6, and an independent uniform preparation gives 1/12. The two ports and their rereads therefore distinguish a singlet from fixed separable inputs with independent local detectors. Those records alone leave a classically coordinated joint device possible. [Communication control](gateway_write.py)

For a route with one read followed by a crossing at each of `n` gateways, the total chart rotation `r` relabels the row of `K^n`. The arrival label is the result of the last service reading. For a starting ray owned by port `p`, the probability of reporting `r(p)` is `(1+3/2^n+5/10^n)/12` for +2 and `(1+3/3^n)/12` for −3. These expressions follow from the ranks of the four transitive distance projectors. The [loop replay](gateway_records.py) composes every intermediate port distribution on the 12, 42 and 162 corner loops of the respective federations. The path and crossings are specified in this comparison. An extra service reading at the same observer contributes another factor of `K`.

### Best transport at a specified pointer strength

On a fixed one-load code the comparison law has port effects `E_p(s) = (1−s) I/12 + s E_p`. The eigenvalues along the owned ray and perpendicular to it are `[1+(d−1)s]/12` and `(1−s)/12`. Applying their positive square roots as the twelve operations maximizes reference fidelity at exactly those pointer effects, including over all decoders supplied with the port label:

$$F_d(s)=\frac{\big[\sqrt{1+(d-1)s}+(d-1)\sqrt{1-s}\big]^2}{d^2}.$$

To see this, absorb the receiver's correction into Kraus operators `A_pk` in chart-corrected coordinates. Their squared operators sum to `E_p(s)` for each port. In the effect's eigenbasis, apply the triangle inequality to the vectors of diagonal entries indexed by `k`. The norm of the vector of traces is at most the sum of the square roots of the eigenvalues. The positive square root achieves equality for every port. Summing the squared traces over ports and dividing by `d²` gives the formula. For the two-species content, the effects multiply and their square-root traces factor, so the sharp bound is `F_3(s)F_2(s)` even with joint recovery.

The minimum half-diamond distance of the decoded quantum output from coherent chart transport is `1−F`. The Bell input supplies the lower bound. For the square-root instrument the ideal Bell vector is an eigenvector of its normalized Choi matrix with eigenvalue `F`: the operations have equal traces and their sum is scalar by completeness of the port frame. Removing that Bell projector with weight `F` leaves a positive Choi matrix with partial trace `(1−F)I/d`. This yields the matching upper bound, with exact identity transport at zero strength. The same argument applies to the product. The distance compares quantum outputs after using or forgetting labels. The two services produce different full records.

For a control, read the strong port first and randomize its reported label. It has exactly the same pointer probabilities at strength `s` for every input, but its unread output has the full disturbance of the strong read. At half strength the optimal joint fidelity is 0.829345 and the optimal instrument's endpoint port distribution differs from this control by 0.239446 in total variation. Both use a twelve-label pointer per occupied species. Zero strength gives a random port independent of its input. These are comparison services with a supplied pointer strength; the native register law specifies the sharp service. A microscopic seam implementation of these instruments and physical particle assignments require additional evidence. [Comparison operations](gateway_strength.py) · [Complete numerical replay](gateway_channel.py)

For the split −3 pair there is an exact boundary visible to the two observers. The sharp doublet read multiplies a Bloch vector by 1/3, by the port second moment. Expanding the square-root operations gives an unread channel equal to a mixture of identity and the sharp read, with sharp weight `1−√(1−s²)`. Thus each Bloch vector contracts by `h=(1+2√(1−s²))/3`. Acting independently on both halves of the singlet gives the singlet with weight `h²` mixed with the maximally mixed two-load state. The final sharp coincidence is `(1−h²)/12`. It lies below the separable minimum exactly when `s < √(√3/2)`, approximately 0.930605. At equality the two-load state is the uniform mixture of the twelve products of opposite owned rays, by the same second moment. Stronger readings give convex mixtures of that separable preparation and the maximally mixed state.

The threshold is for observers pooling their final readings over all first labels. If they keep the first labels, every one of the 144 conditional states is pure and entangled for `s<1`: each local square root is then invertible, so each pair of operations preserves Schmidt rank two. At `s=1` the twelve equal first-port outcomes have zero weight and the other 132 give product states. The [four-port replay](gateway_strength.py) retains these zeros and checks the separable boundary directly against the mixture of opposite ports.

## Records

Observers read the load of each species at a port and the written label of each seam memory. A written label reads the contrast of the two loads the seam held. On the registered load the readers, clocks and services are Interval Echo's. No reading compares a load a with a load b: the two counts are conserved separately, and a relative phase between them enters no record without a reference that carries both.

## Receipt

`python -m model run --law frame_transport` recomputes every number of the [receipt](results.json) from this specification and compares it with the stored file. [Witnesses](witness.py) · [Tests](test_frame_transport.py)
