# Can the holders change the local term without changing the links?

**A calibrated intervention gives a nonzero change at every holder. Its sign alternates along the path.** An additional phase at the waiting ends makes the result independent of which contact layer comes first. This is a check of the apparatus. A second freely propagating scalar with a different mass would require a change of one sign throughout.

[Pulse tests](test_pair_phase.py) · [Reconstruction](pair_ruler.md) · [Two-mode test](pair_modes.md) · [Area calibration](pair_area.md)

## 2a · What is changed and measured

Use 288–291–290–481–483–480 numbered from 0, Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the exterior, equal charges and all registered turns. A acts on 12,34 and B on 01,23,45. Each visit including a wait adds one continuing record. These calculated trials supply extra operations at prescribed visits. They do not change the repair law.

Take σᵢ=(−1)ⁱ and ε=±π/4. Immediately before and after each active turn, apply the phase exp(iσᵢε/2) to colour 2 alone. At each A wait either leave the colour alone, or give colour 2 a single extra phase exp(iπ/12). The required fractional phases are supplied settings. No such controls are assumed on an unassisted release.

On fresh trials of the five [impulse preparations](pair_ruler.md#an-independent-impulse-test) choose each sender in turn. Launch (1±2)/√2 at that holder. Count the receiver's X or Y answer only when all five others answer 1, assigning zero to every other trial. Subtract opposite launches and divide by 2/243. Combine as X+iY. For example at positive ε in A the first return at 290 is 1/√2, at 291 it is −i/√2, and at 288 it is 1 or exp(iπ/12) according to the wait. The [test](test_pair_phase.py) propagates the actual colour turns. Only the all-1 and five single-marker inputs among the other holders can contribute, by colour counts. The original trial weights remain in the denominator.

Multiply the complex return matrix after n visits by exp(−iπn/4) to get Xₙ with X₀=I. Denote the rotated one-step maps by R_A and R_B. At a stop with A next, the sum of next and previous frames equals M_A times the current frame, where

    M_A = R_A + R_B†,      M_B = R_B + R_A† = M_A†.

Thus a **single starting order**, A then B, suffices for M_B=(X₂+I)X₁†. Use its adjoint for M_A to predict X₃ and X₄. Independently repeat starting with B to recover M_A from that order alone. On all tested preparations, predictions and the two reconstructions agree within 10⁻¹² numerically. A single constant Hermitian recurrence requires M_A=M_B.

## 1 · Which change is visible?

Set g=1/√2. The native rotated active block has diagonal −ig and off-diagonal g. The two phases on opposite sides of the link cancel on transmission. Its new diagonal at i is −ig exp(iσᵢε). For either sign of ε its imaginary part is −1/2. The rotated native wait is g−ig. Matching the imaginary part while keeping the positive real branch requires the wait √3/2−i/2, or the extra angle π/12 before rotation.

All neighbouring entries of M remain g. Put s=sign ε. The following entries apply to all six launch columns.

| Setting | Interior diagonal of M_A | End diagonal of M_A | M_B |
|---|---:|---:|---|
| Native | 0 | g | M_A |
| Active phases, ordinary waits | sσᵢ | g+sσᵢ/2+i(1/2−g) | conjugate of M_A |
| Active phases, corrected waits | sσᵢ | √3/2+sσᵢ/2 | M_A |

With ordinary waits, using M_B twice on the A start misses a count-three response by **more than .28**. Yet subtracting the negative dose from the positive gives diag(1,−2,2,−2,2,−1) even with ordinary waits. This difference alone misses the failure of a common action. The mismatch is even in ε and begins at second order. At smaller doses the corrected wait has real part √(1−g² cos² ε) and imaginary part −g cos ε. The diagonal derivative at zero is g times degree times σᵢ.

**Resolution.** An absolute error of 10⁻⁶ per original signed-outcome probability gives at most 486×10⁻⁶ per real or imaginary component. The matrix norm error is at most e=6√2·486×10⁻⁶. Using exact X₀=I and calibrated normalization, M from the two stops costs at most 3e+e²<.013. This resolves the endpoint imaginary part with margin. The budget assumes the specified phase operations.

## 2b · Why an ordinary mass shift cannot be produced this way

For the [shared scalar tube](pair_area.md), changing only the squared mass by δ would change the kinetically normalized recurrence by −δ diag(Nᵢ²), with positive lapses. Any global field multipliers cancel. The alternating response fails this test.

More generally allow arbitrary one-marker unitaries on the disjoint pairs and scalar waits, with no assumption of mirror symmetry or fourth roots. Require a common Hermitian recurrence on the two origins and the same real positive neighbour entries g. At an active link both off-diagonal entries of its one-step block must be g, since the other matching contributes neither. Unitarity makes the two diagonal entries a and −conj(a), with |a|²=1−g². Their imaginary parts agree. Hermiticity of the recurrence equates these imaginary parts across the two visits at each holder, so connectivity fixes a single value throughout. The real parts on every active bond are therefore +d and −d for one d≥0.

Every interior diagonal is a sum of two such real parts. Two neighbouring interior sites cannot both have the same strictly signed sum, because they must share an oppositely signed contribution on their common link. The reference interior diagonal is zero. Consequently no nonzero same-sign mass shift on the whole guide is possible in this class. This argument concerns local blocks on the marker coordinates. The [fourth-root argument](pair_modes.md) tests a different class. Larger internal dynamics, different boundary data or an independently identified physical probe would require their own comparison. The supplied phases establish no lapse or gravitational response.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_phase"
~~~
