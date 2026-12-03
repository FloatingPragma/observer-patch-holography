# Finite screen simulation engine

The browser and the native runner compile the same dependency-free Rust core. Both embedded patches contain 109 stations and 144 reciprocal edges. The native geometry comes from a Level 13 archive shard and a Level 202 radius-3,000 slice. The two registered paths are anchored at components 1719147 and 4293383343. A patch records its original decimal station offsets and the SHA-256 of the complete propagation patch input. The exported fixtures preserve both node order and edge order. [Fixture converter](fixture_export.py)

## Command-line experiments

From this directory, use Cargo with an installed Rust toolchain. Each output line is one JSON observer record, beginning with the initial preparation. The embedded patches make the native executable portable without a web server.

```sh
cargo run --offline --release -- --board l202 --protocol travel --region-offset 1431127786 --radius 1
cargo run --offline --release -- --board l13 --protocol split --holds 8
cargo run --offline --release -- --board l202 --protocol fuse
cargo run --offline --release -- --board l13 --protocol decay --holds 3
cargo run --offline --release -- --board l202 --protocol gas --pairs 8 --seed 87 --steps 20
cargo run --offline --release -- --board l202 --protocol plasma --pairs 8 --seed 87 --steps 20
```

Use `--fixture /path/to/file.patch` to select an explicit compatible fixture. The declared board in that file must match `--board`. Use `--help` for the full option syntax. A parity record names the changed edge, every active edge and every odd station by native offset. Its chosen region has separate cut and interior measurements. The field `all_incident_native_ports` identifies regions whose native stations have all three measured ports in the finite patch. [Native CLI](src/main.rs)

To build the standalone native runner and a WebAssembly module, install Rust’s `wasm32-unknown-unknown` target and run the included script. The optional path specifies the browser module destination. Paths are interpreted from the directory holding this script.

```sh
./build.sh
./target/release/lss --board l13 --protocol sustain --holds 10
```

## Enclosure and reaction protocols

A binary reciprocal-edge record is either active or quiet. A commanded flip changes one edge and toggles its two endpoint readings. A station’s local reading q is the parity of incident active edges. The boundary reader counts active edges with exactly one endpoint inside the surveyed region, and then takes parity. Internal edges contribute twice to the sum of local readings, so boundary parity equals interior parity on every finite graph. A directed proposal is an instrument command. It does not establish autonomous motion of a catalogue footprint. The underlying Reciprocal Seam research result on settled archived repair marks keeps its own measurement and grade. [Finite simulations and tests](src/engine.rs)

| Protocol | Operations and resulting observer records |
|---|---|
| Travel | Prepare a pair on the first edge. Each successive path flip transfers the traveling endpoint. The closing flip removes the two endpoint readings. A closed string of active edges can remain. |
| Park | Perform the same first flip and hold the initial pair for the rest of the path’s observation window. |
| Sustain | Travel to the first furthest path station, then hold both endpoint readings for the requested number of steps. The hold is a declared identity operation. |
| Split | On the four-station path A–B–C–D, A supplies the distant reference and B is the initial local endpoint. Flip C–D to create an adjacent even pair. The local count in B,C,D goes 1→3 while the full-patch count goes 2→4. |
| Fuse | Prepare pairs on A–B and C–D, then flip B–C. Both facing endpoints disappear and the distant partners A,D remain. |
| Decay | Hold the freshly prepared neutral endpoint pair and reverse the preparation edge. The full-patch endpoint count goes 2→0. This is a model of pair recombination. A neutron-decay reading requires different product records. |

## Many-body comparison models

The **neutral lattice gas** places 2P hard-core carriers on distinct stations. Each sweep makes 2P proposals, selecting uniformly among directed native edges inside the patch. An empty source idles. An occupied destination blocks the hop. An occupied source with an empty destination moves. The gas has zero electric charge. Its cell value +1 denotes occupancy.

The **two-charge lattice plasma** uses the same initial occupied stations and directed-edge proposals at the same seed. It assigns P positive and P negative carriers. On this connected graph with no exterior edges, solve the finite Poisson equation Lφ=q with φ at station index zero fixed to zero. Every included edge has unit weight. Net charge zero enforces the equation at the reference station as well. Cholesky factorization supplies the Green matrix G on the other stations. The dimensionless energy is ½ qᵀGq. [Finite solver](src/ensemble.rs)

An allowed charge-s hop from a to b proposes energy change s(φᵦ−φₐ) + ½s²(Gₐₐ+Gᵦᵦ−Gₐᵦ−Gᵦₐ). Uphill proposals are accepted with probability exp(−ΔE), and downhill proposals are accepted with probability one. The finite model fixes inverse temperature and coupling to one. The two sectors consume the same random proposal and acceptance draw at each attempt. Each snapshot directly recomputes φ and reports the maximum absolute Poisson residual. It also records occupied stations, potentials, global signed charge and the cumulative idle, blocked, rejected and accepted counts. Their sum equals the number of attempts. Model sweeps and energies are dimensionless. A laboratory gas or plasma interpretation would require calibrated matter, interaction, clock and thermodynamic readings.

## Native readout checks and WebAssembly

The sharp-load kernel reproduces the enrolled Reciprocal Seam comparison of 0, 1 and 2 loads. A double–vacancy comparison is strict and both output stations read one. Withholding leaves both input loads intact. The compiled detector gives integer numerators over four for corrected X/Z readouts on the registered two-pair control preparations. The static verification reads all original exact probability tables. The archived sharp-repair and detector checks use Reciprocal Seam’s registered apparatus. The parity and ensemble sectors above are separately declared finite comparison laws. [WebAssembly ABI](src/wasm.rs)

The ABI uses zero-based node and edge indices. In the parity engine, `step()` returns an event-kind integer, −1 when the tape ends and exported operations use −2 for rejected input. Index arguments map to the declared patch order. The ensemble uses modes 0 for gas and 1 for plasma. `ensemble_init(mode,seed,pairs)` initializes it and `ensemble_step()` advances one sweep. A seed is an unsigned 32-bit bit pattern. At the browser boundary an integer with its high bit set retains the same bits. The last-proposal status codes are 0 idle, 1 blocked, 2 rejected and 3 moved, with −1 at preparation. No imported functions or clock are required.

## Verification

```sh
node verify.mjs target/lss.wasm /path/to/propagation-patches.json /path/to/collision-laws.json
```

Verification compares the native runner and WebAssembly step by step on both boards. For the shipped inputs it covers 116 parity snapshots, 22,620 fully observed enclosing comparisons, 432 many-body snapshots at three distinct seeds, all 24 corrected analyzer settings and all enrolled/withheld sharp-load pairs. It also checks both original move/park trajectories against the independent endpoint records in the input patches. The maximum Poisson residual in this run was 9.2×10⁻¹⁴. [Cross-runtime verification](verify.mjs)
