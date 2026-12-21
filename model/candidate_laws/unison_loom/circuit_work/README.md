# Closed transfers on Unison Loom

Homes 0 and 79 compare the same electric readings as in the
[Spindle circuit](../../unison_spindle/circuit_work/README.md).
The final law remains open.

## 1 · Substrate

The [eight bookings and their stationary controls](release.py)
use the opening, ballot and conditional preparation in the
[proof](../../unison_spindle/circuit_work/README.md). Loom uses
its own hand and random stream. The electric field and loads
have no input from the hand signs. The same lower bound of
24.8 per turn for the 60 signed readings therefore applies.

## 2a · Observer measurements and effective quantum fields

In the original release at 128 turns the four signed readings sum
to 508.39 and 501.99 with standard error 2.45 each. The controls
give 3.03 and 2.03. The complete non-hand records agree with
Spindle byte for byte within the same environment. They share
the same meter noise and count only once.

## 2b · Emergent consensus universe

The two receivers agree on the active packets. The same exclusion
of a fixed finite supply applies to the quadratic electric cost.
No proper time or mass calibration follows.

## Replay both laws

Use Python 3.13, NumPy 2.3.5, SciPy, Node and a clean checkout of
the [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d).
Run from the OPH root with the Collider path and a fresh output directory.

```sh
python -m model.candidate_laws.unison_loom.circuit_work.release "$LDC" out
python -m model.candidate_laws.unison_loom.circuit_work.audit out/spindle out/loom
```

[Release](release.py) runs the Collider contact services, the
law's field, hand and delivery chain and a reversed NumPy check
of disjoint contacts. It saves the complete triples, hashes and
measurements separately. [Audit](audit.py) checks a third
receiver, reconstructs the route from the triangle sides and
replays each booking. Compare file hashes within one build.
Keep a different manifest as a separate run. Across builds,
check the current and energy bounds and the prediction errors
in units of their standard errors. The last digits can differ.

The Loom manifest SHA-256 is
`d55f9323020f11bf481cd1e993ca95d5826ba2f0d3103bcc8b828e420be29048`.

On macOS arm64 with Python 3.13.7 and NumPy 2.3.5, both laws
give the same readings. Four entries in the Spindle table differ
at the printed precision, all at 128 turns. For seed 31100128
the walk prediction is 515.68, the reading is 508.29 and the
60-edge sum is 7415.55. For seed 31101128 the 60-edge sum is
7413.00. The largest absolute prediction error remains 1.402
standard errors. Both bounds pass on every circuit.

The macOS manifest hashes are
`7c7bcfe42c644ea41e4f7490a11f5ce886ba30dc416bfdef7b43674419e8944e`
for Spindle and
`6dbb7a5f98554f1d82d36d5db03bb05991318a7395f63659826866010491a6a6`
for Loom.
