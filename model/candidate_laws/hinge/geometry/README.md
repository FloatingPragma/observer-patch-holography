# Which geometry do the Hinge records establish?

[Hinge](../README.md) · [Scorecard](../SCORECARD.md) · [Issued archive](../issued/signed_20.json.gz) · [Actuator replay](../issued/verify.py)

**Home 0 can forecast the last three ordinary means of all twenty homes by its own write 317.** On each of the two signed openings all three contributing words of every target start in that cut's strict recorded future. A 3+1D Einstein–scalar model can represent the means and the entire journal order together. Its metric, field calibration and gravitational coupling are supplied. Both expansion and contraction fit these comparisons.

## Follow the evidence

| Question | Reading or implication | Scope |
|---|---|---|
| 2b · [Shared order](causal/README.md) | All 270,557 paired events per signed history embed with exactly the order retained by the authors. | Four linear orders suffice for the opening. No affine reduction of the fitted placement to 2+1 works. A different placement remains possible. |
| 1 and 2a · [Local packets](FIELDS.md) | The deposit and four ordinary triplets per home predict all 480 later incoming words, after normalization. A parity survives in the separated powers. | No copies needed for those local predictions. The parity is a record of the repair. Its physical charge and particle dynamics are open. |
| 2a · [Common mean field](FIELDS.md#one-static-field-for-all-twenty-homes) | A Klein–Gordon description of all twenty mean series predicts the later 160 samples across both openings. | Two different masses and radii agree. Quantum fluctuations have yet to be determined. |
| 2a and 2b · [Common curved field](curved/README.md) | Each author's early local words including copies give the same prediction. A conformal metric preserves the full order and accommodates all 320 mean readings in two separate histories. | The field profiles can interpolate arbitrary finite samples. The forecasts come from the earlier packets. |
| 2b · [Clock exclusion and forty bounds](curved/README.md#a-clock-exclusion-and-a-volume-bound) | Homes 0 and 6 count 13 and 85 writes between the same two shared events. The packet forecasts bound an integrated small-ball coefficient under the specified coupling. | Equal proper duration per write for both authors fails if the events are coincidences and 0 follows a single geodesic in that model. Neither clock calibration nor a measured spatial volume follows. |

Indices here are the **issued native authors**. A local write is one shared post. A packet tick is completion of an ordinary incoming triplet, skipping the forwarded copies. These are two observed counts. See the [phase test](../PHASE_READOUT.md) for the separate hypothesis of a common random clock. Fitted chart time, packet ordinals, page ordinals and probe proper times have no general equality in these proofs. No scheduler ordering of disjoint writes is used as evidence.

The archive contains other service comparisons. Only the opening supplies the wave samples. The later signed contacts constrain the order. None of the constructions below predicts the full quantum statistics from packet propagation.

## Where an OPH gravity premise could close

[Ball.lean](lean/Ball.lean) imports [SmallBall](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean). At a fixed observer and comparison point, take the same perturbation of small spatial balls in a normal neighborhood. Let $Z$ be the change in the rest-frame Einstein contraction, $r$ the reference proper radius and $G>0$. Work at first variation and leading curvature order, with natural entropy units. Normal-coordinate averaging gives a shell density $4\pi s^2(1-{}^{(3)}R s^2/18+\cdots)$. When the extrinsic curvature vanishes at the centre, $\delta{}^{(3)}R=2Z$. Integrating gives the fixed-radius volume change. Adding the radius compensation $-(2/r)\delta V|_r$ to the fixed-radius area variation gives the fixed-volume area change.

$$
\delta V|_r=-4\pi r^5 Z/45,\qquad
\delta A|_V=-4\pi r^4 Z/15.
$$

[StationarityReadout](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L52) supplies the balance **if** the entropy ceiling is saturated on a differentiable, two-sided, fixed-volume path. At area coefficient $1/(4G)$, the balance is $\delta A|_V=-4G\,\delta S_{\rm bulk}$. Hence

$$
\delta V|_r=(r/3)\delta A|_V=-(4Gr/3)\delta S_{\rm bulk}.
$$

A positive bulk variation under those conditions predicts a smaller volume at common proper radius. The fixed-volume comparison itself has zero volume change. The theorem `from_OPH` also gives the rest-frame Einstein relation under the full `SmallBallPremises` and the extra radius expansion. The finite sign theorem allows upper errors $e_A,e_V$ on the two residuals $\delta A+4G\delta S$ and $\delta V-r\delta A/3$. Contraction still follows if $e_V+(r/3)e_A<(4Gr/3)\delta S$. No measured Hinge ball currently supplies those premises.

The [boundary comparison and two controls](AREA.md) show which local agreements balance a detector entropy and why a physical area interpretation requires new evidence. [Ruler.lean](lean/Ruler.lean) checks a separate conditional way to test a calibration. It concerns a hypothetical family with informative fraction $q$, four conditional probabilities $p_i$, and fixed scale $L$. The assumed squared length $L^2 q\sum_i dp_i^2/(4p_i)$ gives a round patch of radius $L\sqrt q$ in square-root coordinates. To use it as a rest ball one must establish that interpretation independently. For angular radius $\chi$ put $\Phi=\sin^2\chi-\tfrac32\cot\chi(\chi-\sin\chi\cos\chi)$. Differentiating spherical area at matched volume gives $\delta A=4\pi L^2\Phi\,\delta q$. Integrating the [conformal diamond weight](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2597-L2612) across this same ball gives $4\pi L^4q^2\Phi/3$. If that weight governs a homogeneous density variation, the residual becomes

$$
\delta S_{\rm bulk}+\eta\,\delta A
 =\frac{4\pi L^2\Phi}{3}
  (2\pi L^2q^2\delta\rho+3\eta\,\delta q).
$$

For a universal positive area coefficient $\eta$ this requires $\rho=\rho_0+3\eta/(2\pi L^2q)$ on an interval. A fixed density slope fails already at $q=1/2$ and $3/4$. An assumed gain on $(1-q)/(2q)$ can satisfy the formula if $\pi L^2\,\mathrm{gain}=3\eta$. This predicts what an independent work calibration must show. Selecting that gain by matching the equation would supply the answer. The [three-count entropy certificate](../lean/Regional.lean) has a different domain. The identification of either count entropy or packet power with the required bulk source remains open.

## Repeat the checks

Run from the repository root using Python with the [issued actuator](../issued/actuator.py) dependencies, NumPy and SymPy. The first two checks require only the standard library. Keep Python assertions enabled. Omit `--check` on the curved replay to see every anchor, local cut and bound.

~~~sh
python -B -m model.candidate_laws.hinge.geometry.causal.verify
python -B -m model.candidate_laws.hinge.geometry.causal.cone
python -B -m model.candidate_laws.hinge.geometry.readings
python -B -m model.candidate_laws.hinge.geometry.continuum
python -B -m model.candidate_laws.hinge.geometry.tides
python -B -m model.candidate_laws.hinge.geometry.ruler
python -B -m model.candidate_laws.hinge.geometry.curved.replay --check
~~~

Use the [Lean project](../../../../Lean/README.md) with its dependencies built. The certificates print their axiom dependencies.

~~~sh
cd Lean
lake build ObserverPatchHolography.EinsteinBranch.SmallBall
for proof in Ball Focus Persistence Ruler
do
    lake env lean "../model/candidate_laws/hinge/geometry/lean/${proof}.lean" || exit 1
done
~~~
