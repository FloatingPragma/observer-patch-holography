# Can an observer predict a later reading from three interrupted experiments?

[Fold](../README.md) · [Plan](PLAN.md) · [Registered service](service.py) · [Counts](measured.json) · [Checks](test_service.py)

**2a · Observer measurements.** On Fold, an observer who reads one direction and conceals the result can leave exactly the same predictions as another who loses one bit of orientation. This gives a way to derive the predictive rank used in the [memory argument](../QUANTUM.md#which-assumptions-select-the-update) from an operational calibration. The equivalence for every blind continuation is a hypothesis about other instruments. The final law remains open.

## What sets the clock rate?

Start with the [three-home measurement](RACE.md). A hand at A learns a logarithmic phase rate from the order of records at B and C. Its controller receives neither a rate nor a source setting. The [derivation](MODULAR.md) shows why the same rule predicts how much contrast survives. Both the rate and the contrast can be checked against separate signed comparisons. The hand needs a supplied appointment. Waiting durations and the interpretation of the response cone as spacetime remain open.

**2b · Shared events.** The homes agree on the reported comparisons. The [five-home circuit](RING.md) also tests where a source was prepared. The positions in the circuit are named homes. An independent length or bearing has yet to be established.

## One erased choice

The [single-release test](DIAL.md) uses the same erasure to check whether two terminal signs can carry an exact count.
The [round trip](ECHO.md) uses two seams to test whether a retained direction made the trip or stayed with the common owner.
The [source test](SOURCE.md) distinguishes a phase change from a change that no rotation about the clock axis can explain.
The [circuit of five homes](RING.md) separates four source positions and predicts independent pair readings.
The [response cone](CONE.md) follows from the same signed filters. The [closed sequence](ROTATION.md) measures the rotation they leave behind.
The [joint detector](PAIRS.md) measures the form independently from two public signs.
The [local comparison](LOCAL.md) finds a positive norm with every previous answer retained.

Let $I$ pass one tip unchanged. The reader can continue with any registered experiment, including comparisons with other retained tips. Use three proper half turns $R_X,R_Y,R_Z$ in the tip chart. Two different ones compose to the third. Fold's [port turns](../frames.py) contain five groups of this form. We use the first in permutation order. Each nonconstant sign on a four-group is positive at the identity and one half turn, negative at the other two. Assign these three signs to the three components of a question. This is a declared calibration of the logical chart. It specifies how the controller transforms later settings on this tip. A passive renaming of a home leaves the experiment unchanged.

Write $D_i$ for reading axis $i$, passing on only a fresh signed pole along $i$ and leaving the result unavailable to the continuation. Compare it with $T_i$, a fair choice between $I$ and $R_i$ whose setting is hidden. In this experiment a separate X question on a Z helper supplies the fair sign. The controller applies the chart change to **every** later use of the first tip, including its part of a parity. The final reader receives four signs only. This is an information restriction at the reader. A home with the entire journal can distinguish the procedures.

The calibration to be tested is equality of $D_i$ and $T_i$ for the probabilities of every permitted blind continuation, on every reachable input including with other tips. Include old signs only through those inputs. In particular there can be no side channel carrying the hidden choice, the number of questions or the controller's settings. Allow compositions, independent fair mixing, fresh pole preparations, and interchange of disjoint readings. An independent test of the calibration must give the same rule for all the inputs and subsequent tests it claims to cover.

## Why this fixes the rank

No vector space for the states is needed. Identify two procedures when their event probabilities agree for all the blind tests. Take linear combinations of those probabilities. Counting the four chart choices gives
$$
 T_X+T_Y+T_Z=I+2T_Y T_X.
$$
The double choice is uniform on the four-group. Under the calibration,
$$
 p(E\mid I)=p(E\mid D_X)+p(E\mid D_Y)+p(E\mid D_Z)-2p(E\mid D_YD_X).
$$
A Y reading of either signed X pole is fair. After both cuts the outgoing tip is a fresh fair Y pole independent of the other tips. Ignoring the earlier sign leaves the other tips' marginal unchanged by interchange. This uses the fresh output condition. A hidden component that survives a supposedly destructive read could invalidate the step.

Apply the identity once to every input tip, always before the continuation. In each term every tip has now been replaced. A single cut transmits a signed pole. A double cut transmits a fair pole and discards that input. Thus the later probabilities at a fixed tuple of transmitted signs are constants independent of the original preparation. Their weights are ordinary joint sign probabilities on subsets of the original inputs, times independent coin probabilities. Each such joint probability is a linear combination of the ordinary product means by expanding the sign indicators. The constants include the response to arbitrary later comparisons of the fresh tips.

This proves rank at most $4^n$ on $n$ tips. The four poles $X,-X,Y,Z$ give independent one-tip rows and their products attain equality. Only one and two tips are needed to determine local continuations if the hypothesis includes spectator-conditioned histories. A negative coefficient above belongs to the inference. No negative probability is sampled.

For probabilities differing by at most $\epsilon$ in each single calibration, uniformly over inputs and continuations, the double comparison costs at most $2\epsilon$ by changing one operation at a time. The reconstruction then costs at most $7\epsilon$ on one tip and $42\epsilon$ on two by the sum of absolute coefficients. A few matching frequencies do not give that uniform bound.

## Does Fold meet the hypothesis?

For the installed rule, work in the aligned frame. The unread single question keeps the identity and longitudinal components of every product and kills the two transverse components. Averaging the original chart and its half turn acts identically, entry by entry with every spectator. In each recorded branch the signed pole factors from the other tips, so replacing it by a fresh copy is permitted. Future branch probabilities are linear on the **unnormalized** table by multiplying each update by its recorded sign probability. Iterating and summing over the same terminal histories proves equality for arbitrary fixed blind controllers, including feedback. This verifies the equivalence on Fold. It uses Fold's update and is separate from the implication for an unknown rule.

The physical calibration matters. A device could keep a bit saying whether the tip was replaced, ignore it during all ordinary readings and reveal it in a later registered test. Input preparations with identical product means would then be separable. The extra test would fail the calibration. The orientation group alone cannot rule this out.

## Fresh comparison

Homes 2 and 3, or 10 and 13 on the refinement, compare ZZ on two X tips. The branch has XX product positive. Intervene on the first tip only. Reset the Z helper and compare ZX on the first tip and helper. Let $s$ be that parity and $h$ the reset sign. Read $(0,4/5,3/5)$ on the helper, getting $t$. Read X on the second tip and $(3/5,4s/5,0)$ on the first. Multiply their product by $ht$. The [exact calculation](test_service.py) sums every positive branch of this registered service. Passing the tip, reading X or losing an X turn gives the positive product with certainty. The other five interventions give it half the time.

Each entry counts positive products out of 512. The reconstruction receives only the X, Y, Z and XY columns.

| Homes | X | Y | Z | XY | X turn | Y turn | Z turn | Predicted pass | Direct pass |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 512 | 258 | 239 | 253 | 512 | 252 | 271 | 503 | 512 |
| 80 | 512 | 262 | 260 | 264 | 512 | 246 | 240 | 506 | 512 |

All sixteen frequencies are within the planned simultaneous radius 0.089 of their predictions, rounding the radius upward. The inferred pass probability has radius at most five times the unrounded single radius, about 0.444. Comparing to a measured pass adds another single radius. The propagated uncertainty is wide. This panel probes one blind continuation and leaves many alternatives. The phase compensation in the last question does not measure a flight time.

The [plan](PLAN.md) fixes the input and seeds. Each SHA-256 covers the ordered binary SHA-256 digests of the full packed questions and deliveries in that order. The first release per arm also runs with reversed service. These are native Python Fold tests.

## Can the reader tell which procedure ran?

**Yes in the original panel.** The helper reset sign was positive with certainty in the single X arm and fair in the hidden X turn. The product correction cancels the effect, but the four signs offered to the reader can distinguish the procedures. The stronger calibration cannot be inferred from that panel.

The [matched service](matched.py) asks the helper X question in every arm. Repeated helper X questions fill empty places. Every history now has nine questions. The reset sign is fair and independent of the concealed choice. The chart controller alone uses the earlier coin. In the exact calculation every one of the sixteen four-sign reports has the same probability under the single reading and its paired turn. The signed reconstruction works separately on **every report**. In the pass, X and X turn arms each positive product pattern has probability 1/8, and each negative pattern is forbidden. Each of the other arms gives every pattern probability 1/16.

| Homes | X | Y | Z | XY | X turn | Y turn | Z turn | Predicted pass | Direct pass |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 2,048 | 987 | 1,014 | 1,009 | 2,048 | 998 | 1,066 | 2,031 | 2,048 |
| 80 | 2,048 | 1,055 | 1,016 | 1,030 | 2,048 | 1,033 | 1,018 | 2,059 | 2,048 |

These are positive counts out of 2,048 per arm. The [full cells](matched.json) follow lexicographic sign order, minus first. All 272 frequencies meet the registered simultaneous bound of 0.052 rounded upward. Propagating it gives a radius below 0.259 for the reconstructed fraction. The signed estimate on 80 homes exceeds one by 11/2048. It is left unclipped to expose sampling error. The digests now hash consecutive groups of 256 binary release digests, then hash the group digests in arm and seed order. The first release in each group also runs in the opposite order.

~~~sh
python -m model.candidate_laws.fold.transfer.service
python -m model.candidate_laws.fold.transfer.matched --workers 4
python -m pytest -q model/candidate_laws/fold/transfer
~~~
