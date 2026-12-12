# A colour reference for observer 0

**An unfiltered third colour makes the lost fraction visible.** After the
first filter, observer 0 sees 2/15 of all trials go from an equal
colour superposition to the reference and 16/75 go the other way. Dividing
gives 5/8. Two other settings give 1/4 and 1. The three negative logarithms
are modular differences for the indicated observations. The 5/8 reading
requires a restriction of the observables. The full three-colour spectrum
has only one nonzero gap magnitude on this trial, log 4.

[Question](DESIGN.md) · [Counts](record.json) · [Replay](read.py) · [Checks](test_reference.py) · [Two-colour comparison](../README.md)

## What happens on the contacts

Take a–b–j–w at 1597151118, 1597151106, 1597150785, 1597150787.
The first is observer 0. The last is the first reserve on the
[enrolled path](../../record.json). Both Level 202 surveys of release
`20261203-electric-seams-v1` supply the geometry. The receipt pins their
manifest hashes, ports and the parent receipt. This is a simulated
follow-up with calculated probabilities. A shared colour frame, initial
stocks, tuned contact exposures, selective port drives, parked faces,
sharp colour readers, repeats and disclosure of the probe results are
supplied. No exposure is inferred from a scheduler count.

Write A, B, R for the unit vectors along (−φ,1,0), (0,0,1), (1,φ,0),
where φ is the golden ratio. Each carries +1 charge third. The
[booked swap](../../../../../electric.py) S preserves every enrolled
flux on all nine colour pairs. Thus the original balancing charges work
and a common frame change leaves the swap unchanged. Use the
[contact](../../../../row_22/endpoint_exchange/README.md)
U(h) = exp(−ih(I−S)/2). Its inverse is U(2π−h).

The [port calculation](../../../../../coupled/joint_structure.py)
uses the registered complex embedding. The replay checks the following
actions exactly. Take the sign of exposure for which a π/6 pulse gives
phase exp(iπ/6) on the port's colour line.

* V is a π exposure of antipodes 1 and 2. It has signs (−,−,+).
* G is three π/6 exposures at port 1. It fixes R and sends A,B to
  (1+i)(A+B)/2 and (1+i)(B−A)/2 respectively.
* J is a π exposure of antipodes 4 and 7. It preserves the A,R plane
  with matrix [[3,4],[4,−3]]/5 and negates B.

The antipodal generators commute and their sums preserve charge.
A single G acts only on a prepared colour. In each filter apply U(h),
then V on the left stock, then the inverse contact. Equal V signs
leave the labels in place. Opposite signs give amplitudes cos h for
staying and −i sin h for swapping, times the original left sign.

Start a,b,j in R,A,B. Expose a–b through 2 asin(1/√3), swap b–j,
then apply the filter on a–b at π/4. The first split has weights
2/3 and 1/3. The filter splits only the 2/3 term. The three outcomes
below therefore have equal weight. The pair b,j holds an orthogonal
record for each colour at a. No detector reads that pair during preparation.

| Home a | Partner b | Partner j | Which probe visit can reject it? |
|---|---|---|---|
| A | B | R | j |
| B | R | A | b |
| R | B | A | neither |

Put A at w, filter j–w, and read w. Keep the word where w returns A.
For a b visit swap b and j before and after the test. Record the
rejections separately. On every retained word the joint home weights
per initial trial are (x,y,1)/3, where x and y multiply by cos² h
on j and b visits respectively. The reference survives every visit.
Including all outcomes gives (1,1,1)/3 whatever the remote choice.
Observer 0 needs the shared word to sort the records.

## What observer 0 measures

On fresh trials choose a setting independently of the word. Apply the
inverse of I, G² or G, read the colour, drive J, and read again.
These settings compare L = A, B or H = (A+B)/√2 to R. Each transition
has the same probability 16/25 given the appropriate starting colour.
The ratio of L → R to R → L counts is therefore x, y or (x+y)/2.
The reverse count is 16/75 per original trial on each arm. A common
detector gain cancels. Use the opening to check for any difference
between the two directions.

| Partner visits, angle in units of π | A ratio | B ratio | H ratio |
|---|---:|---:|---:|
| None | 1 | 1 | 1 |
| j 1/3 | 1/4 | 1 | 5/8 |
| j 1/6 | 3/4 | 1 | 7/8 |
| j 1/3, b 1/3 | 1/4 | 1/4 | 1/4 |
| j 1/3, j 1/4, b 1/4 | 1/8 | 1/2 | 5/16 |
| j 1/2 | 0 | 1 | 1/2 |

On the initial active trials the fraction u is (x+y)/2 and the signed
sum v is (0,0,(x−y)/2). The total retained fraction including the reference
is (2u+1)/3. Thus x and y in sorted order give exactly the two extremal
weights u ± |v| of the [continuation theorem](../README.md). The
[tests](test_reference.py) compare the active readings with the parent
receipt. The two partner tags encode a logical two-level purification.
The diagonal words here require no arbitrary three-level gate. This test
does not implement every possible change of analyser in the parent proof.

## Which modular differences are these?

For positive x,y the full conditional home matrix is
ρ = diag(x,y,1)/(x+y+1). Use K = −log ρ. On the A,R and B,R transitions
the commutator [K,|L⟩⟨R|] is −log(weight ratio) times |L⟩⟨R|.
The normalized active pair alone loses a common factor in x,y.
The extra level keeps both differences on the same home stock.

For the H setting the observed algebra acts on the H,R plane and
separately on the remaining line. In that frame the sharp colour
projections and J generate precisely M₂ ⊕ ℂ. The off-diagonal matrix
unit is available because the two projections on opposite sides of
J give it times 4/5. Restricting the home expectation to this algebra
deletes the cross terms to the remaining line. In order H,R,remaining
its density is diag(u,1,u)/(2u+1). The H,R commutator therefore has
gap −log u. When x differs from y, the H,R transition fails the same
eigenoperator test in the full algebra. A classical record of the setting
lets one use the direct sum of the three measured algebras. The setting
probabilities cancel within each block. At x = 0 the A transition has
no finite faithful gap. The H comparison remains finite on its restriction.

## What the controls rule out

* Two j visits at π/4 give the same ratios as one at π/3, with different
  rejected counts. Omitting V in the visit leaves all ratios one.
* Starting w in R and accepting its return gives the same active fraction
  5/8 after the first filter. The reference also loses three quarters.
  The H ratio becomes 5/2 and the inferred gap changes sign.
* Blocking J leaves the populations intact and both transition counts
  zero. A diagonal ledger alone has trivial modular action. From a sharp
  R start, two coherent J drives give zero transitions to the selected
  colour. Reading between drives gives 288/625. A classical sequence
  with the same single-drive probabilities fails that interference test.
* A classical mixture of the three tagged preparations produces the
  same local ratios. Those ratios cannot certify a pure joint preparation.
  With finite counts the log ratio requires positive lower bounds in both
  directions. For simultaneous intervals [a,b] forward and [c,d] reverse
  the gap lies in [log(c/b), log(d/a)]. Exact zeros here follow from
  the contact formula.

The stationary halving shifts all three differences by log 2 and leaves
the active gap unchanged. This measures the size of a modular difference.
To identify an elapsed time, an independently running hand must implement
the appropriate flow with a common calibration on these same observations.
The [clock test](../clock/README.md) examines that further requirement.
The reference gives no conversion to physical seconds, horizon area or Λ.

Run from the repository root. Append `--mounted` and the observations
directory to the first command to check the two release surveys.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.reference.read
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/reference
~~~
