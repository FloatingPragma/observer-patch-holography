# Can A3 choose the sense of the turn from repeat rates?

**Janus Normals · reversible service · 2a.** No, in the conditional experiment below. This tests a proposed choice of reference and constraints. The full A3 premise and the final law remain open.

[Response classification](README.md#integer-check) · [Calculation](orientation.py) · [Requirements](../../../candidate_laws/REQUIREMENTS.md)

## A choice made before the terminal question

Fix the two initial pages of homes 8 and 0, with oblique $p,v$ and the one-turn switches. Home 0 compares $p$ in its middle reply. Condition on that reply too. The last question from 8 is fresh and uniform. The two orientations of the [nine-line rule](README.md#which-rule-do-the-homes-run) give unit responses $R_+,R_-$ with

$$
 p\cdot R_\pm=p\cdot v,\qquad v\cdot R_\pm=(1+2\phi)/5 .
$$

Suppose these projections and the switch settings are known. Allow private mixtures of the qualifying rules before the fresh question. The identity tables found by the search have a larger second projection. At the specified projection they have zero weight. Write $\lambda$ for the remaining probability of the positive sense. The conditional mean verdict at question $q$ is

$$
 m_q=q\cdot(\lambda R_++(1-\lambda)R_-).
$$

At fixed $q$ the four sign pairs have probabilities $(1+xy\,m_q)/4$ for $x,y=\pm1$. The product gives the verdict, so it adds no independent entropy.

## What maximum randomness would select

Take the uniform sign-pair reference at every question, with equal question weights. The distance in relative entropy to that reference is $\log 4-H$, where $H$ is the mean conditional page entropy in nats. Reflection in the plane of $p,v$ permutes the question menu and exchanges the two responses. Hence $H(\lambda)=H(1-\lambda)$. Since some question distinguishes the responses, strict concavity gives the unique maximum at $1/2$. Evaluating all 120 oblique input pairs gives

| Conditional sign rule | Mean page entropy | Expected transverse score along $v\times p$ |
| --- | ---: | ---: |
| Positive | 1.195434 | +0.175244 |
| Negative | 1.195434 | −0.175244 |
| Equal private mixture | 1.253277 | 0 |

The equal mixture gains 0.057843 nats per terminal page at fixed repeat and axial readings. It loses transverse contrast. Requiring a pure response eliminates the mixture, but the two pure orientations tie. The conclusion about symmetry holds for any reflection-invariant reference with full support on these pages and reflection-invariant weights. The numerical gain uses the uniform reference.

## What the actual sender can settle

The [one-turn observations](README.md#2a--what-the-sender-sees) gave transverse means 0.18594 at 8 to 0 and 0.16824 at 4 to 12. The simultaneous intervals exclude both zero and the negative prediction. These readings were produced by a supplied positive orientation. They distinguish these three alternatives. They cannot explain why the service chose its sign.

This argument concerns the visible terminal page, with the starting pages fixed. It does not sum a contribution for every later copy, and it does not use a private sign table as an observer's entropy. A full A3 derivation needs a justified reference, compatible observer cover, constraints and weights on the realized family. One way to test an extra constraint would be to use a signed comparison already available before the terminal question, reverse it in an independent preparation and predict the change of transverse sign without recalibrating. Using this same return to set the sign would spend the prediction.

Run `python -B -m model.candidate_laws.janus_normals.rotor.orientation` from the repository root.
