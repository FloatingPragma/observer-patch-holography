# Two colour pairs and one local sign

[Two complementary visits](../../horizon_response/normalization/pulse/pair/README.md) restore the joint signs when the field stays parked between them. A fresh field gives the same return rate and a different correlation.

[Twenty local faces](../recovery/ports/README.md) cover the sign sky once. [Two whole-screen assignments](../recovery/screen/README.md) disagree at one address.

**Observer 0 can read the angular area of the [one-site Fisher metric](../README.md) by comparing two separately prepared pairs.** At exposure π/3, reversing one middle contact changes the local Z mean from +1/8 to −1/8. Their difference 1/4 agrees with the angular information inferred from separate sign sensitivities. Further contacts with fixed references distinguish two preparations with equal signed area and unequal stretches.

[Receipt](receipt.json) · [Four-stock replay](read.py) · [Controls](test_area.py) · [Exact scalar proof](Area.lean) · [Geometric sign criterion](../../fixed_surface/ceiling/README.md)

## What the observers compare

The [Collider catalogue](https://ldc.floatingpragma.ai/catalogue.html?board=l202) separates the sharp charge seen electrically from independently prepared colour comparisons. Its [three-group experiment](https://ldc.floatingpragma.ai/journal.html#three-identities) can identify colour classes even on [separated copies](../../../row_13/released_colours/README.md). Here we use two distinct pairs at the addresses from the [four-station calibration](../record.json). The new angles, colours and sign trials are commissioned follow-ups. They are absent from the archived measurements.

| k | a, observer 0 | b | j |
|---:|---:|---:|---:|
| 1597151113 | 1597151118 | 1597151106 | 1597150785 |
| 2 | 1 | 1 | 2 |

Both Level 202 surveys in release `20261203-electric-seams-v1` give the same enrolled path k–a–b–j. The receipt gives their manifest SHA-256 values, the port digest, the four balancing stocks and link readings. Both colours carry one charge third. All three [exchange contacts](../../../../electric.py) keep the electric record fixed, including the control preparations. No charge signature selects the two directions.

1. Start from the labels in the table on each fresh copy. Expose k–a and b–j separately through angles $s_a,s_b$. Choose a common frame on each pair so its inner positive colour points along X on the left, Y on the right. The partner points oppositely before the exposure. The two pairs are independent. They need no agreement on a joint measurement outcome.
2. Turn a–b through $h=π/2$ on one ensemble and $-h$ (booked as $3π/2$) on another. Observer 0 reads its own Z sign in both cases. Subtract the second mean from the first. Keep all outcomes. The other holders need send no probe sign for this difference.
3. On matched preparations repeat with one arm replaced by a pure reference. The cyclic choices below recover the two input vectors independently of their mutual contact. One component per arm suffices with the prescribed X and Y alignments. The replay measures all three to check the alignment.

The [registered swap](../../../../electric.py) supplies the contact dynamics. Independent preparations, frame rotations, parked spectators, matched copies, sign measurements and the schedule are supplied. The two contact durations differ. The protocol uses their calibrated turns and makes no elapsed-time inference.

## Exact calculation

Write $S$ for swap, $c=\cos(h/2)$ and $t=\sin(h/2)$. The contact acts as $cI+i tS$ up to common phase. Let $x,y$ be the Bloch vectors measured at a,b before the middle contact. Fix the two spectator labels and write $A,B$ for the amplitudes on $|12\rangle,|21\rangle$. The equal-colour terms contribute equally to both sign readings. For the other two terms the first Z mean has contribution

$$
 |cA+i tB|^2-|cB+i tA|^2 .
$$

Reversing $h$ negates $t$. The difference is $8ct\,\mathrm{Im}(A\bar B)$. Sum over the spectator labels. Independence of the two outer preparations gives

$$
 \sum A\bar B=\rho_{ab}[12,21]
 =\rho_a[1,2]\rho_b[2,1]
 = (x_X-i x_Y)(y_X+i y_Y)/4.
$$

This factorization holds even when each inner holder is entangled with its own partner. Hence the exact response is

$$
 \Delta Z=\sin h\,(x_X y_Y-x_Y y_X).
$$

A common change of frame commutes with swap. Cycling the sign axes therefore gives $\Delta=\sin h\,(x\times y)$. [Area.lean](Area.lean) proves the amplitude identity, the spectator sum, factorization and signed determinant. The proof uses independent preparation for the last identification only.

For $h=π/2$, replace the right arm by the calibrated positive unit vector $e_{i+1}$ and read sign $i+2$ to obtain $x_i$. Replace the left by $e_{i+2}$ and read sign $i+1$ to obtain $y_i$. Indices cycle over X, Y, Z. Form $U=|x|^2+|y|^2$. The exact identity

$$
 U^2-4|x\times y|^2=(|x|^2-|y|^2)^2+4(x\cdot y)^2
$$

explains why the area alone can miss unequal or tilted arms. This procedure presumes the unchanged arm remains reproducible when the reference is changed.

## Comparison with the angular metric

For a pair beginning in orthogonal colours the inner polarization is $\cos^2(s/2)-\sin^2(s/2)=\cos s$. Thus for equal exposures and the specified orthogonal axes, the two vector lengths are each $\cos s$ for $0\le s\le π/2$. The [optimal sign calculation](../Ball.lean) gives the angular metric $\cos^2s\,dΩ^2$. In an orthonormal angular basis its area density relative to $s=0$ is $\cos^2s$, and its trace is $2\cos^2s$. The contact difference reads that density with a sign fixed by the chosen orientation. No derivative or clock appears in the decoder.

| Both exposures | Forward Z | Reverse Z | Signed area | Reference trace U |
|---:|---:|---:|---:|---:|
| 0 | 1/2 | −1/2 | 1 | 2 |
| π/6 | 3/8 | −3/8 | 3/4 | 3/2 |
| π/4 | 1/4 | −1/4 | 1/2 | 1 |
| π/3 | 1/8 | −1/8 | 1/4 | 1/2 |
| π/2 | 0 | 0 | 0 | 0 |

* At exposures 0 and π/3 the signed area is also 1/2, while the trace is 5/4. Parallel pure arms give zero area and trace 2. Reversing the two pure axes gives area −1 and trace 2.
* Keep the same inventory in order 1,1,2,2. Omit the outside turns and first turn a–b by π/2. Both inner vectors vanish, exactly as at the independent centre. The two subsequent Z means are −1 and +1. Correlations alone can give a difference of −2. The two marginal sign distributions cannot certify independence.
* The numbers are ideal predictions. If each sign mean has absolute error at most $ε$, a difference has error at most $2ε$. Two signed areas separated by more than $4ε$ are ordered unambiguously. Clipping each recovered component to $[-1,1]$ gives trace error at most $24ε$ from six squared components. A measured trace gap of 1/4 resolves the unequal control if $ε<1/192$. Calibration and preparation errors would need separate bounds.

## What the ceiling theorem would require

For these settings $U(s)=1+\cos(2s)$. Its loss obeys $U(0)-U(2s)\le4[U(0)-U(s)]$ and the drop at π/2 is strict. [Area.lean](Area.lean) checks both facts. Thus the finite comparison supplies the drop and the analytic response supplies the required bound down to arbitrarily small exposures.

To invoke [the sign theorem](../../fixed_surface/ceiling/README.md), the two baselines must measure the stretches of the same apertures on proper parallel surfaces throughout a closed sphere, with the stated static vacuum and topology. For the trace test the first normal variation must vanish pointwise and the integrated second variation have the measured sign. For an independently totally geodesic sphere a positive quadratic calibration to its area variation suffices by [oneDrop and negative](../../fixed_surface/ceiling/Ceiling.lean). A fixed positive gain and nonzero normal speed would preserve the strict sign. Neither a gain nor an absolute displacement has to be estimated to use that sign.

The experiments here change the preparations while the enrolled holders and electric records stay fixed. They establish the angular comparison on the statistical metric. They do not establish physical normal displacement, whole-sphere coverage, the static vacuum or the physical area scale. The further inference $ΛA=12π$ and an absolute value of $Λ$ remain conditional.

## Replay

From the research repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/area
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.area.read | diff - "$d/receipt.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Area.lean")
~~~

To check both source surveys pass `--mounted` and the [observations path](../../../../RUNS.md#local-data-and-collider) to the reader. The replay computes probabilities before comparing with the one-site record, whose SHA-256 is included in the receipt. Reported numbers are rounded to ten decimal places.
