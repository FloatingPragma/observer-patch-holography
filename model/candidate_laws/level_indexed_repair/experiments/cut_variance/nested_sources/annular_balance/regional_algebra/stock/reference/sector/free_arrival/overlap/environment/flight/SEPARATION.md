# Two comparisons separate the entropy change and the next trip

**2a and 2b · bounded Level 202 opening 1522.** Before the [unmarked release](README.md), let observer 2 report whether its first payer was 1. Count two kinds of coincidence on the 640 completed preparations.

* **I** requires that answer and 55’s first payer being 74.
* **J** requires that answer and 191’s third payer being 236.

On the family below, I determines the change in the middle region’s entropy. J predicts the changes in four trip probabilities. They can vary independently. These are coincidences on identified trials. The reports need no common time origin. Trial boundaries and access to the earlier books are supplied. No message was sent to collect these reports before the trip.

## Same experiment, two independent changes

Keep all 640 preparations. With donor $d$ either 0 or 3, let A fund $d$ and 4, and B also fund 9. On the next adjustment X funds 185 and Y funds 187. At each donor separately transfer absolute probability $e_d$ from AY to AX and the same amount from BX to BY. Start with any reference on this menu and keep all weights nonnegative. This preserves both funding marginals. Every working home, considered jointly with all its immediate neighbours, retains its entire prior paid record distribution under either variation.

| Prior or later reading | AX | AY | BX | BY |
|---|---:|---:|---:|---:|
| First payer at 2 | 1 | 1 | 9 | 9 |
| First payer at 55 with donor 0 | 74 | 80 | 74 | 80 |
| First payer at 55 with donor 3 | 32 | 32 | 32 | 32 |
| Third payer at 191 | 236 | 148 | 236 | 148 |
| Second payer at 226 on the trip | 191 | absent | 191 | 181 |
| First payer at 389 on the trip | 328 | 328 | 454 | 328 |
| Receipt at 226 after the first visit to 389 | 1 | 1 | 2 | 4 |

Except for 55, these rows are identical at the two donors. Numbering at 226 starts with its own first receipt after launch. The last row uses the matched passage through the intermediate books. Let E and F denote the indicated later contacts 181 and 328, and K a matched return at receipt four. For any event take its indicator on AX minus AY minus BX plus BY. The table gives the exact finite identities

$$
\Delta P(I)=e_0,\qquad
\Delta P(J)=e_0+e_3
=\Delta P(E)=\Delta P(F)=\Delta P(E\cap F)=\Delta P(K).
$$

At the uniform reference the six probabilities in displayed order have numerators **5, 4, 303, 217, 165 and 177** over 640. No fitted conversion is involved. The two independent readings are necessary in the sense that neither one alone determines the other on an open set of allowed weights. This is an implication about differences on a stated family. The trial frequencies are controlled, and the choice of statistics is retrospective.

## What can stay exactly fixed?

**Set $e_0=0$.** At donor 3 only twelve homes distinguish X and Y at fixed A or B. All twelve lie outside the 145 observers through contact depth 8. Neither 226 nor 389 is among them. Thus AX and AY have identical prior records for the entire interior and both endpoints together. So do BX and BY. Their full joint distribution stays fixed for every allowed $e_3$. Every statistic of these records, even their complete distribution, misses the change in the trip probabilities. For instance on B, 226 and 389 cannot distinguish X from Y in advance using that joint report. The return on receipt two becomes a return on receipt four. Observer 191’s third payer separates these preparations.

**Set $e_3=-e_0$.** The two donors have identical later sequences of incoming contacts at both endpoints and identical matched return numbers in each corresponding cell. Every change in the joint law of those trip reports cancels. The [middle entropy response](../pair/README.md) survives. At a uniform reference its derivative in $e_0$ is $-\ln(5/3)$, since donor 3 contributes zero. Here the probability of I changes while J stays fixed. Other reports can change too. In particular, the complete network trips differ on BY.

## What this excludes

The entire interior preparation record and both endpoints are insufficient for these trip predictions under arbitrary changes of the outside correlations. Restricting those correlations, including a larger history, or using an independently calibrated physical probe could give different results. The control establishes no failure of an exterior gravity law. It establishes the need to distinguish source information from path preparation before interpreting a return as a gravity signal. Neither trip probability is a measured angle or an elapsed time.

Run `python3 -IBS separate.py` for the [exact checks](separate.py), `python3 -IBS read.py` for the native trip comparison and `python3 -IBS ../pair/pair.py` for the entropy classes.
