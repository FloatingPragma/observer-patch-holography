# Which part of the turn is fixed by the counts?

The [four-point comparison](closed_turn.md) has the same answer for two different continuous motions between counts. A half-contact charge transfer would distinguish them. This is a calibration control on the same [ten holders and two preparations](../row_13/steady_pair.md). The continuous motion with an extra turn is a counterexample to inferring the interpolation from integer records alone.

On any active link let S exchange the labels with their electric write, D be the squared cut divided by 108, and g = π/4. Set

    h = D + g(I−S),      d = (D−SDS)/2,
    P = [I + (d−gS) / √(d²+g²)] / 2,      h′ = h + 2πP.

Since Sd = −dS, the numerator d−gS squares to d²+g². Thus P projects onto its positive sign and commutes with h. Only this link's cut changes under S. Consequently P commutes with the other cuts and all disjoint active contacts. These are local charge and exchange operators, independent of colour basis. Apply the same time-independent prescription on **every** active link. The extra factors exp(−2πiP) are identities at a whole count. Every native gate, every sweep phase and the result of every comparison using those gates alone is unchanged. The specified source generator still selects h.

For the two sweep lines take first minus second. The duration integral of the proposed generator changes by 2π times the difference of the summed pre-visit P frequencies, or −.09728406 radians per sweep. The original meter of squared cuts and odd signs would continue giving exactly its old reading at integer stops. Calling that meter the integral for h′ would be wrong.

| Forward cycle angle difference in radians | Source | Extra turn |
|---|---:|---:|
| One point per count | .021954 | .021954 |
| Two points per count | .195178 | .612066 |
| 256 points per count | .295383 | .392154 |
| Continuous limit | .295390 | .392674 |

The [check](test_closed_extension.py) multiplies the equal forward overlaps on each constant-generator segment. Closing onto the first copy instead of its returned vector multiplies by exp(iq) for sweep phase exp(−iq). In the limit the forward angle is q minus integrated generator mean. Reversing the cyclic permutation changes its sign. Independent phase choices for the stopped copies cancel. At two points per count the loop moduli exceed .39 on both source lines and fall below .011 on both alternatives, so even the low visibility of the latter is a useful control.

**A simpler distinguishing test.** On calibration copies isolate the contact between 1557806147 and 1557806144 with incoming field zero and the compensating stock parked beyond it. Start in a sharp lower–upper order and ask whether the terminal cut changes from −3 to zero in thirds of e. At half a visit, with w = √(g² + (1/24)²), the probability is (g/w)² sin²(w/2) = **.146425**. The alternative gives (g/w)² cos²(w/2) = **.850768**. A probability error below .1 separates the predictions. No guide phase reference is required. A calibrated half pulse is an additional operation. A single half pulse tests this extra turn but cannot exclude extra even numbers of turns. The fractional comparisons are simulations under specified interpolations, without an intervening native clock record.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_15.test_closed_extension
~~~
