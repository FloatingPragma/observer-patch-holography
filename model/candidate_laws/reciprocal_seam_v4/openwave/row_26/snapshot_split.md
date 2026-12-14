# Three radial moments and total mass still admit a different clock prediction

**Two smooth assignments agree on the three measured moments, the total mass and even the entire pressure profile.** Each assigns nonnegative density and nonnegative density plus pressure to every five-holder launch relative to the all-same word. On ψ minus the correlated reference their predicted clock slopes differ by more than .014κ. One extra radial comparison distinguishes them.

[Sign transfer](shell_signs.md) · [Mixed responses](mixed_shell.md) · [Exact checks](test_snapshot_split.py) · [Observer inputs](shell_signs.json)

## 2a · What must stay positive

Use the [Level 4 contacts](contact_tensor.md) on 291–290–481–483–480. Use the same assignments on either visit origin. E and S denote the five energy and longitudinal pressure readings in holder order. The actual preparation, measurements and controls remain unchanged. The alternatives below concern their interpretation.

For either f = E or f = E+S, set

    X = f₂,   F = f₁+f₃−f₂,   H = f₀+f₄,   v = (E₂−S₂)/2.

Indices start at zero. The [spatial weights](regional.py) with their radius factors give moments

    (6X, 42X+18F, 102X+48F+30H).

The last variable v mixes two readings even when assigning a single contraction. It is the active odd probability at 481. The all-same word gives zero throughout.

For every launch at either origin, X ≥ 0, H ≥ F ≥ 0 and 0 ≤ v ≤ 4F. To see this, use A and reflect for B. Let u,v be the first and third link odds. Write b for the sum of slots 3 and 5 and c for slots 7 and 8 of the [contact table](contact_tensor.md). The local balance gives

    (X,F,H) = (b+v, u+c, 2u+c)   for E,
              (2b, 2c, 2u+2c)    for E+S.

For the last triple put V equal to the third link's odd projector, Q to the fourth's, and T = I−(1+i)V. The operator for c is C=Q+T†QT. The Hermitian G=4C−V satisfies G²=7G by the [dyadic check](test_snapshot_split.py) on every colour column, hence v≤4c. This argument covers coherences and mixtures.

## 2b · Two proposed assignments

Use the [radial moment hypothesis](../row_27/clock_null.md). For density g = ρ or null combination g = ρ+p assign a measure dν = x²g(x) dx/2. Its moment D at radius R integrates (R²−x²)₊. Construct five fixed smooth nonnegative shapes of unit measure, each even in s=x² about the indicated centre and supported within .01 of it in s. For example normalize exp[−1/(1−z²)] ds for |z|<1, z=100(s−centre), and extend by zero. All supports avoid the origin and each tested boundary. The corresponding g is smooth. Each moment kernel is affine on each support.

Set B=30H−21F/2. Multiply each shape by the first row of coefficients for the baseline. For the second assignment add the second row.

| Centre s | 1/2 | 3/2 | 2 | 5 | 7 |
|---|---:|---:|---:|---:|---:|
| Baseline | 12X | 18F/5 | 9F/2 | B/8 | B/4 |
| Addition | 0 | 2v/5 | −v/2 | 3v/20 | −v/20 |

Each resulting coefficient is nonnegative on every ordinary snapshot by the bounds above. The addition has zero total and zero moments at 1,2,3 identically. The baseline reproduces the three specified moments. In particular the annular combination 5D₁−8D₂+3D₃ remains exactly 90H. These are common linear maps with signed coefficients. Apply the addition to both g's. Pressure is then unchanged pointwise for **every** preparation.

Now take the sweep-averaged [ψ minus reference](stationary_pair.md). In both channels X=2/3, F=H=0, v=1/3. The baseline has all its excess inside radius one. The addition assigns a negative excess near squared radius two. Positivity **relative to the all-same launch** does not force positivity on this difference.

## An extra reading

In the [static comparison](../row_27/equal_shells.md) write m′=x²ρ and n′=m/x²+xp. In units of κ, the log clock slope between 290 and 291 changes by the integral of the added m/x² from 1 to 2. For unit shapes denote averages by their centres. Exchanging integrals gives the change

    v [(4/5) ⟨1/x⟩₁.₅ − ⟨1/x⟩₂ + 1/10] > .014.

The bound uses only the support widths. A separate variant adds the second row only to ρ+p. It keeps the entire density, including the interior mass, fixed and changes pressure. Its clock change is the same expression without 1/10, below −.016. Pressure resolution can detect that variant.

**An additional moment at R²=7/4 shifts by exactly 1/30** in either channel receiving the addition. Only the positive shape at 3/2 contributes to this difference. It would take an independent calibration at that radius. The total radial mass ∫ x²ρ dx and pressure profile coincide in the first two assignments. A separate dependence on each contraction, as in [the sign test](shell_signs.md), excludes this mixing. These are counterexamples for the specified linear moment and positivity requirements. They supply no independent spatial measurements or dynamical Einstein solution.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_snapshot_split"
~~~
