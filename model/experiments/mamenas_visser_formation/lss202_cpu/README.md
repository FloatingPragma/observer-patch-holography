# Compiled formation records on a level-202 slice

This kernel reproduces the initial sector words, shared eight-shot comparison
banks, and both stations' detector words of the aligned Mamenas–Visser formation.
It accepts the same certified topology as [the NumPy runner](../dynamic_slice.py).
The preparation consists of independent, heralded stocks and the declared
formation bookings. An experiment that retains a joint quantum probe has a
different preparation and needs its own simulator and record comparison.

Within an owner, the thirty seam bookings follow the declared forward or reverse
order. Owners execute that work in parallel. The external bookings use distinct
ports, so they can execute together after the internal bookings finish. Both
endpoints receive the same comparison byte. Each sweep then produces two
detector words per core owner and drops the outer ring from the next sweep.
The geometric halo extends through the core radius plus the number of sweeps.

The certified layout and the rotation matrices are prepared once. The kernel
represents each stock as three binary64 components and reads its immutable
sector from the initial word. It uses the full 52-byte owner address in the
same SHAKE-256 key as the reference. A host with ARM SHA-3 instructions can
use its XOR and rotation instructions for the same permutation. Comparisons
against the reference include every reported bit and report the smallest
draw-to-threshold distance. Exact replay has been checked for the runs below.
Longer runs or a different numerical stack require that comparison again.

## Replay and time the kernel

Run from the RER root with the repository's Python environment and a C++20
compiler. The geometry and layout times are recorded separately from the
formation replays. The compiler targets the host and disables floating-point
contraction. Use `--scalar-shake` to select the portable permutation.

```sh
DATA='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
DIR=model/candidate_laws/mamenas_visser/openwave/row_11/long_slice
OWNER=$(jq -r '.level202.center' "$DIR/audit.json")
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -m model.experiments.mamenas_visser_formation.lss202_cpu \
  "$DATA/protocol.json" 202 "$OWNER" --radius 16 --sweeps 48 \
  --threads 1 4 8 --scalar-shake --compare --archive "$DIR/wide_trajectory.npz"
```

The CLI compares all reported records across worker counts, and tests addressed
variates against `hashlib`, including the detector draws that span two SHAKE
rate blocks. `--compare` also runs NumPy. `--archive` compares the full record
arrays in a deposited trajectory. `--output` writes those arrays and metadata
to an uncompressed NPZ file.

On an Apple M4, the portable kernel executed the archived 48-sweep run with
4,244,292 seam bookings in a median 0.468 s with eight workers. The same-layout
NumPy replay took 7.48 s. The certified geometry took 10.73 s and CPU layout
preparation took 0.31 s. Both runners matched the 409 owners' archived
647,856 comparison bytes and 471,168 detector bits. On the 24-sweep fixture,
the ARM SHA-3 build also matched all records. In a paired four-worker benchmark
it took 0.028 s against 0.034 s with the portable permutation.

The ARM build reported 16 sweeps on 6,241 core owners using 9,721 owners at
the start. The 4,042,476 bookings took a median 0.215 seconds on eight workers.
NumPy took 4.33 seconds on the same layout. The runners matched 3,295,248
comparison bytes and 2,396,544 detector bits, with a minimum draw margin of
\(1.54\times10^{-8}\). Geometry took 12.80 seconds. These are local wall times
for the named preparation and domain.
