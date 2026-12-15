# G can read the change in the entropy balance alone

**G records one yes or no at 1 and repeats it at 3. A change in the disagreement rate predicts the change of the entire GHI entropy term.** B has the same test at 3 and 5. Both use just one colour question per stop. Recording its answer at the intermediate contact as well erases the response, even if the middle answer is never shown.

[Rates](flag_history.json) · [Calculation](flag_history.py) · [Independent replay](test_flag_history.py) · [Preparation and controls](matched_sources.md) · [Wave survey](visible_modes.md)

## 2a · Two local records

Use the [nine-holder preparation](nested_screen.md) on Level 202 radius 3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The holder numbers are in the receipt. These are simulated follow-ups. The singlet, common class axis, aligned copies and class detectors are supplied. Start each observer before DG, count continuing writes including waits and identify contacts by reports. On fresh copies of either group in order H–G–I or F–B–A, write 0,1,2 for left, middle, right.

At the first mark just before the two internal contacts, one observer asks whether its colour is the singleton of the [two-class comparison](class_screen.md). Preserve coherence inside each answer. At the second mark just after both contacts another observer or the same one asks again. Compare later and count every trial. Write \(m_{ij}\) for the probability of unequal answers, first at i and last at j. At the uniform reference \(m_{11}=m_{02}=1/3\).

For the [matched changes](matched_sources.md) let w be the odd-price switch frequency on a separate instrument. The exact predictions are
\[
 \Delta m_{11}=\Delta m_{02}=-\Delta w/4,\qquad
 \Delta Z_{\rm class}=-\tfrac65\ln(3)\,\Delta m_{11}.
\]
At the reference the first variation of the logical entropy is the opposite. The independent [full flip at one end](../row_27/singlet_tag.md) changes the last holder's pass rate by \(6\Delta m_{11}/5\). On the opposite settings the two central mismatch rates change by \(\mp900029/3888955392\). Absolute frequency errors below .00011 per arm resolve both signs. No such sampling precision is claimed.

## Where the change survives

For the two successive visits write X,Y for swaps and U for the ordered product of the turns. On each matched triple the reference is \(I/27\), its three swap means stay 1/3 and its cycle mean stays real. On the symmetric, mixed and alternating sectors the density slopes per unit w are −1/15, 1/12, −2/3. Equivalently sixty times the slope is \(-4I+6(X+Y+XYX)-9(XY+YX)\). These formulas follow from the [sector probabilities](price_noise.md), with scalar density on both mixed copies because the three swap means agree and the imaginary cycle vanishes.

For singleton projector P at the first stop and Q at the last, the mismatch effect is \((P-U^\dagger Q U)^2\), obtained by summing the two unequal histories. Taking its trace with those inputs gives the following normalized reports, with \(a=9(w-4/9)/16\).
\[
 C_{ij}=1-\tfrac94 m_{ij},\qquad
 C=\begin{pmatrix}1/2&1/4-a&1/4+a\\1/2&1/4+a&1/4-a\\0&1/2&1/2\end{pmatrix}.
\]
The [integer replay](flag_history.py) sums all four answers. Asking the same question on the middle site **between** contacts and discarding the answer sets a to zero in this table. One-contact comparisons on fresh copies each use a uniform pair. Composing the half-and-half mixing on the first and second pair also gives only C(0).

For a more general check on arbitrary triple inputs, choose a common ray uniformly among the twelve rays of [four bases](one_visit.md). Repeat separately for each location pair and average the mismatch. With \(S=X+Y+XYX\) and \(W=(2I-XY-YX)/4\), the result is
\[
 \langle W\rangle=4m_{01}-2m_{20},\qquad
 \langle S\rangle=9-12m_{00}-6m_{20}-12m_{21}.
\]
To see this, expand the mismatch using \(U=(I+iY)(I+iX)/(1+i)^2\). In each product move permutations past single-site projectors by permuting their sites. On the same site the average of the repeated projector is I/3. On distinct sites the average is (I+swap)/12. Collecting the two combinations gives the displayed operators. The [test](test_flag_history.py) also reconstructs all matrix entries directly. This recovers the two inputs of the [modular expectation](nested_screen.md) without any joint price detector. The one-station shortcut needs the stated restrictions.

## 2b · What kind of area is this?

C preserves the sum. On its perpendicular plane the signed area factor is det C = a. It vanishes at the blank. Reversing the drive changes its sign while leaving both \(C^TC\) and \(CC^T\) fixed. Thus even a survey of all inner products on either side can miss the sign. This area measures differences between colour reports. The proposed [proper boundary](interface_exits.md) has positive area at the blank.

On one arm the negative determinant excludes interpreting C as a continuous-time memoryless transition matrix on these three fixed cells, even with time-dependent finite rates. A fundamental solution starting at the identity has determinant \(\exp(\int {\rm tr}\,L\,dt)>0\) for generator L, and any limit has nonnegative determinant. The actual observations are two-time correlations. Additional degrees of freedom or retained intermediate histories can change that conclusion. No individual exit, elapsed flight, proper length or curvature is inferred from C.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.flag_history` from the repository root.
