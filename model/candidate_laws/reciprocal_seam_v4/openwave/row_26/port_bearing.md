# Which links can give a third direction?

**At 291–290 the two gateway choices straddle a bearing threshold.** This explains the transverse colour response on the [occupied Level 2 guide](five_chart.md). Both ends use the same polar axis. On Level 4 only 15 of the 124 enrolled links with a transverse response switch axes. The other 109 cross the bearing threshold within one chart.

[Archive and detector check](test_port_bearing.py) · [Deposited wiring](../../../reciprocal_seam/runs/manifest.json) · [Historical board generator](../../../mamenas_visser/openwave/gravity_geometry/row28_level/level202_gateway/reference/boards.py.txt)

## 2a · Comparing two reports

At each end compare a colour prepared at the gateway setting against filters for pilots 8 and 9, including their conjugates. Use aligned port labels. Let G be the signed pass table, with entry tr(Pᵢ(Pⱼ−conj Pⱼ)). In the direction defined by the pilot difference the reading at port i is

    hᵢ = (Gᵢ₈−Gᵢ₉) / √(2−2G₈₉).

For the ports in these archives, h is zero on 0,1,2,3 and 1/√(1+φ²) on 8,10, with φ=(1+√5)/2. The half difference of the two gateway reports vanishes unless exactly one end is in the second class. Such a link is called mixed below. Its absolute reading is .262865556, resolvable against zero if each normalized endpoint error is below .131. This is the raw link reading before any loop corrections.

The preparations are simulated follow-ups on the registered Level 1–4 sphere wiring, release `20261203-electric-seams-v1`, seed 2026120113. The test checks the [run index](../../../reciprocal_seam/runs/manifest.json) SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a` and each archive named there. Enrolled counts restrict mutual offers to observer 0's first-receipt component. No common clock is used.

## 1 · Why the two ends disagree

This calculation explains a choice of ports made when constructing the board. The normalized triangle centres n and m belong to that construction. Their unit-sphere chord d is distinct from any distance inferred by an observer.

The generator uses reference axis a along z unless |n_z| exceeds .9, when it uses x. Its tangent axes are e=(a×n)/|a×n| and n×e. In this frame the direction to m has components X,Y,−d/2. In particular X²+Y²=1−d²/4. Dropping the common normalization, the largest scores in the three groups of four ports are

| Ports | Best score |
|---|---|
| 0…3 | abs(X) + φ abs(Y) |
| 4…7 | abs(Y) + φd/2 |
| 8…11 | φ abs(X) + d/2 |

Here d<.36. The first group always beats the second since |X|+(φ−1)|Y| ≥ (φ−1)√(1−d²/4) > φd/2. The negative radial component favours 8 or 10 over 9 or 11. Thus 8 or 10 wins exactly when |X| exceeds the unique positive threshold T(d) satisfying

    (φ−1)T+d/2 = φ√(1−d²/4−T²).

The criterion assumes no tie between classes and no need to give up a local maximum to assign three distinct slots. Ties within one height class are harmless. On all four archives each assigned port attains a local maximum within 2×10⁻¹⁴ in the unnormalized score computation, every triple is distinct, the class margins exceed .0012 and the distance to the axis switch exceeds .00002. These are numerical checks on the deposited labels. The inequality is analytic.

If the two axes coincide, put

    sₙ = |a×n|,    sₘ = |a×m|,    A = |a·(n×m)|/d.

Then |X| equals A/sₙ at n and A/sₘ at m. **The link is mixed if and only if A lies strictly between sₙ T and sₘ T.** Its 8 or 10 end has larger |a·n|. The width of this interval is T|sₙ−sₘ| ≤ d by the reverse triangle inequality. On 291→290 the two differences A−sT are −.00989824 and +.03339700, predicting the height classes of the recorded ports 3 and 10.

If the axis changes, use each endpoint's own X. Both centres must lie within d of the |z|=.9 switch. The common-axis width bound can fail here, as the Level 2 control verifies.

| Level | All links | All mixed | All axis switches | Mixed switches | Enrolled links | Enrolled mixed | Enrolled mixed switches |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 120 | 16 | 12 | 8 | 105 | 14 | 8 |
| 2 | 480 | 32 | 24 | 8 | 409 | 25 | 7 |
| 3 | 1920 | 64 | 52 | 0 | 1671 | 56 | 0 |
| 4 | 7680 | 136 | 104 | 16 | 6789 | 124 | 15 |

As a control, transport the starting tangent axes to the other end by the minimal rotation taking n to m. Reversing the chord then changes X,Y to −X,−Y and preserves the radial component. Both ends choose the same height class. This would change the rule for selecting gateway settings. A common rotation of the existing detector frames preserves their comparisons.

## 2b · What follows for the reconstructed positions

The height of a mixed raw link stays fixed. Its root mean square over enrolled links is that height times the square root of the mixed fraction. The narrowing threshold interval explains where these links can occur. A bound on how many occur under further refinement needs control of the bearing distribution near the threshold, the axis switches and any assignment conflicts. The finite counts alone give no asymptotic law. Nor does a decreasing root mean square on links force the same trend in the extent of integrated positions.

On the occupied guide changing the shared question or the periodic mode weights leaves each gateway and the calibration table unchanged. This reader predicts the same transverse displacement at different [ordered scores](five_lapse.md). Testing physical strain needs an independent comparison sensitive to the changed preparation. The board geometry alone supplies no response of proper area.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_port_bearing.py
~~~
