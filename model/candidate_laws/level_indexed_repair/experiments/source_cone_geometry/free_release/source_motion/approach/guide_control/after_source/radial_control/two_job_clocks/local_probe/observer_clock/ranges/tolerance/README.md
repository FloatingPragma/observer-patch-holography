# How accurate do the six work ranges have to be?

At the phase-3 launch, Y’s incoming-credit clock gives the conservative bound **Tₒ/Tᵥ ≤ 51/4 = 12.75** for the occupied and vacant two-job releases. Allow **every measured work length** in every four-port purchase to move independently by ±0.1%. Even the most permissive of the four surveys then requires **Tₒ/Tᵥ > 32.78** for a single azimuth to have positive projection on all three source contrasts. The exclusion also survives **±0.45%** independently on each length. This concerns the scalar transverse signs in the registered P,Y,F,O frame. [Landing purchases](../books.json.gz) · [Y’s timing bounds](../../README.md)

| Collar | Grants per buyer | Necessary timing ratio allowing ±0.1%, rounded down |
|---|---:|---:|
| 14 | 96 | >49.43 |
| 14 | 192 | >76.86 |
| 18 | 96 | >32.78 |
| 18 | 192 | >68.36 |

## Derivation

At Y take the transverse plane perpendicular to PY. Choose the positive horizontal axis along the projected F, and orient the vertical axis so the projected O lies above it. Register these labelled axes between the three preparations. Lengths can vary independently within their bounds, including between the occupied and vacant surveys. The zero-job response projects away from F, so any common candidate direction with positive projection can be rescaled to **(−1,t)**. At one job the occupied O projects to **(x₁,y₁)**. A positive projection requires **t > x₁/y₁**, where y₁ is positive.

At two jobs the occupied exit F projects to **(f,0)**, and the vacant exit O to **(x₂,y₂)**. Each outgoing contribution to the three-position acceleration is twice its displacement divided by T, with T the outgoing duration times the full duration. Positive projection of their difference requires **f < (Tₒ/Tᵥ)(x₂−t y₂)**. Combining the inequalities gives the necessary **f < (Tₒ/Tᵥ)(x₂−y₂ x₁/y₁)**. A nonpositive right-hand bracket excludes a common direction at every positive timing ratio.

The reader computes the transverse dot products from the six squared lengths using the Gram matrix at Y and subtracting the projection on PY. It encloses each squared length in its measured value times [(1−ε)²,(1+ε)²], propagates exact rational interval operations and rounds square-root endpoints outward. At ±0.45%, the weakest required timing ratio exceeds **12.758**, still above Y's **12.75** cap. This is a certified tolerance for these work readings. It supplies no independent calibration of frame rotation, proper distance, or the relation between Y's credit unit and physical flight time.

Run `python3 -IBS read.py` to reconstruct the lengths from the purchased columns and check both error allowances.
