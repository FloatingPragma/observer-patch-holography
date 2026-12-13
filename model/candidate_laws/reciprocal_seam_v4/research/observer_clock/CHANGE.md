# Can an observer report a charge change without logging either class?

**One local coherent bit suffices on the first exchange.** A fresh copy of the [two strict openings](GROUPS.md) uses the shared leaf 1553016911 (site 9) and neighbour 1553016910 (site 0) on both layouts. The leaf toggles a blank bit if it holds the lower, once before and once after its first matched free visit. The first toggle leaves no other copy. Only the final bit is read and committed. This extra apparatus compares the two charges. It supplies no initial class label.

The bit is a coherent two-level memory with equal charge and no differential phase. The toggles and timing are supplied, with the hand parked for staging. The first free comparison itself uses the [registered rule](../../SPEC.md). The leaf is paired with site 0 in the first matching. The two weak alternatives have the same combined charge, so the other contacts and exterior see the same boundary. The pair's own electric reading is part of the coherent comparison.

## What survives

Order the two alternatives as (L,U,E=0) and (U,L,E=3), outward from 0 toward 9 in thirds. Put g = π/4, d = 1/24 and w² = g²+d². The one-visit evolution strips off one common phase and leaves

    U = diag(a, conjugate(a)) + b X
    a = cos(w) + i d sin(w)/w
    b = i g sin(w)/w

where X exchanges the complete alternatives including the flux. Toggling the same bit twice writes the XOR of the initial and terminal classes. Terms that agree reach bit zero and terms that differ reach bit one. The conditional maps are the two summands of U. Each has K†K equal to its branch probability times the identity. Thus the flag frequencies are independent of the input, even for a coherent input entangled with a reference. Given the bit, the private answer differs from the original by a known unitary. The two outcomes require two orthogonal records. One classical copy of the initial class loses interference.

On separate launches compare the odd whole-exchange sign, including the flux. The strict write gives the minus combination. The mixed control keeps both classes equally with the phase erased. These are [joint probabilities](change.json) per launch.

| Recorded change | Weight | Also odd, strict | Also odd, mixed |
|---|---:|---:|---:|
| Same | .500302 | .498896 | .250151 |
| Changed | .499698 | .499698 | .249849 |
| All | 1 | .998594 | .500000 |

For the strict input the two odd amplitudes are Re(a) and −b. Their cross term is purely imaginary. This explains why summing over the flags gives exactly the original odd probability. **The meter still changes another reading.** The terminal N and P probabilities move from (.473490, .526510) without the meter to (.5, .5) with it. Reading the bit in the complementary basis instead yields equal-weight operations U and ZUZ, where Z reverses one class sign. That setting erases the change record.

A second check uses the two classes correlated with an ideal external two-level reference. The test compares against a Bell projector aligned separately for each flag by the calibrated unitary K/√p. Both flags count. Total success is one. Leaving a copy of the initial class gives one half. Only the change bit is local to the leaf. The joint sign and reference tests require additional calibrated apparatus on separate trials.

These records can identify a coherent change without assuming a hidden definite launch class. They supply neither a persistent fixed charge of the nine nor a binding threshold. The [two-count result](GROUPS.md) for an initially resolved class still applies to that preparation.

## Replay

From RER, run the [calculation](change.py) on the [verified camera](../repair_geometry/contacts.json) of release `20261203-electric-seams-v1`. Its Level 202 manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Omit `--mounted` for the deposited records. The code compares the four-dimensional instrument built from the registered pair evolution against both analytic maps to absolute tolerance 2 × 10⁻¹³.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.observer_clock.change --mounted
