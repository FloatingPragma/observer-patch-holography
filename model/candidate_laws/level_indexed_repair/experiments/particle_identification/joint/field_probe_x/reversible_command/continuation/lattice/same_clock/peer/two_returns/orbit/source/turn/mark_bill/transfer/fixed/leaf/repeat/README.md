# Two units fail the return test

**2a and 2b · Level-indexed repair v0.1.** After one unit at Y, two explanations of P’s answer agreed. After two they disagree. On the first opening P records **11** where applying the same two-path phase operation twice requires **10**. The [classical payment rule](../../../../../wheel.py) predicted the observed answer on both placements. This test excludes a repeatable relative phase as the entire effect of that grant. A separate phase degree of freedom can still be present.

[Prediction before collection](PLAN.md) · [56 releases](books.json.gz) · [Acquisition](acquire.py) · [Replay](check.py) · [Testing the preparation separately](INPUTS.md)

## The experiment

Use the [same opening and detector](../README.md#the-experiment). At the first bounded Level 202 placement, P is 662994, H is 662999 and the two openings use $g=1,3$. At the second, P is 1728332, H is 1728345 and the openings use $g=3,5$. Each $g$ is the initial grant to F after F’s eighth receipt from P. P counts intakes containing an H receipt. H counts receipts from P and keeps the latest Y receipt number. Match the ordinary direct payments in order.

After 48 admit $j$ units at Y one at a time. No payment or reading intervenes between grants. After 49 P makes one extra issue to F from its own funds, on every run. The laboratory holds $24-j$ more units until after 80. Compare each release to a second settlement with the same units admitted in a batch at each cut and the independent work order reversed. The payment words and received marks agree throughout. With zero and one unit, every word and registered mark through 80 also agrees with the [earlier releases](../books.json.gz), as do both purchase records at 68. The larger reserve is invisible to these comparisons.

P writes 1 for a payment from F at that intake and 0 otherwise. These are **P’s readings at 49 and 55**, with no information from H’s registration or the grant log.

| Opening | No early unit | One | Two if a repeated two-path phase | Two observed |
|---|---|---|---|---|
| First | 10 | 11 | 10 | **11** |
| Second | 01 | 00 | 01 | **10** |

Each row holds separately at both placements. The recorded answer at 45 distinguishes the openings, so the test can condition on it.

## What the second unit rules out

Suppose the input to the setting is common within an opening and the complete effect of one unit is a relative phase $U=Q_0+e^{i\theta}Q_1$ between complementary paths, up to a common phase. Apply the **same** operation for each unit, with the same subsequent detector and with no other indication of the number admitted. Arbitrary memory is allowed in this description. The disjoint pairs after zero and one force $\theta=\pi$ by the [finite contrast bound](../ALTERNATIVES.md#a-finite-bound-with-arbitrary-retained-memory). Then $U^2=I$ up to a common phase. The last column violates this prediction.

On the first opening even the single answer at 55 gives 0, 1, 1. Suppose the description misses each answer distribution by at most $\epsilon$ in total variation. The contrasts of zero against one and zero against two must both be at least $1-2\epsilon$. The same bound limits them by $|\sin(\theta/2)|$ and $|\sin\theta|$. The smaller is at most $\sqrt{3}/2$, by considering whether $|\cos(\theta/2)|$ is above or below $1/2$. Hence $\epsilon\ge(2-\sqrt3)/4$, about 6.7 percent. This tolerance concerns the proposed description. The measured tables are exact.

## How much can P distinguish alone?

The first opening was also run for every $j$ from zero to 24. A retrospective comparison gives the first miss starting at intake 49 as

$$51+\lceil j/2\rceil.$$

P’s twenty answers from 49 to 68 therefore distinguish **13** possibilities. Each positive odd count and the following even count give the same strip. This includes the transient.

There is a stronger implication if **one fixed unitary** $U$ represents each unit and the readout is fixed. At 51 only zero gives a miss. Purify the preparation as $\psi$ with $U$ acting trivially on the purifying register. Perfect discrimination of zero from every $j=1,\ldots,24$ gives $\langle\psi,U^j\psi\rangle=0$. By unitarity these differences make all 25 successive vectors mutually orthogonal. At least **25 distinct eigenphases on the occupied finite space** are needed, since the orbit spans at most one direction per distinct eigenvalue. This counts resources of that proposed predictor. It does not demonstrate 25 particles, frequencies or even a physical unitary.

## A prediction shared with H and both buyers

Let $a_t$ be the position decoded from P’s and H’s [last three answers](../../root/README.md#how-the-observers-identify-a-pair), and let $m_t$ be H’s latest Y number. The [payment balance](../../../../../../../../COUNTS.md#phase-response) advances by two per ordinary group, three per unit at Y and one for P’s extra issue. Twenty groups contribute zero modulo eight. On the restored steady segment $a_{68}-a_{48}=3j+1$ modulo eight. Y pays F once every third issue. Each grant permits an issue without a new receipt, giving $m_{48}-m_{68}=j$ modulo three once H hears the new sequence. The reader checks the return to the steady cycle and both congruences on every release.

Put $r_8=3(a_{68}-a_{48}-1)$ modulo eight and $r_3=m_{48}-m_{68}$ modulo three. Then $9r_8+16r_3$ gives $j$ modulo 24. The absolute numbers matter. The following first-opening readings are from placement A. Bills are fresh units needed on disposable copies to issue 360 payments each at 68.

| Early units | Position | H’s Y number | P’s bill | D’s bill |
|---:|---:|---:|---:|---:|
| 0 | 0 | 48 | 100 | 113 |
| 8 | 0 | 49 | 99 | 112 |
| 16 | 0 | 50 | 98 | 111 |
| 24 | 0 | 51 | 97 | 110 |

At both placements, in all 34 comparisons eight apart the position agrees, H’s number advances by one and each buyer saves one. For eight more units at Y the extra full turns of F and Y obey $3f=y$ and $3y=f+8$ at equal final hands and excess. Thus F makes one extra turn and Y three. P, D and Y each receive one more payment from F. The full reports distinguish zero and 24 even when both remainders agree. No calibration identifies these saved grants with excitation energy.

Run `python3 -IBS check.py` here for the independent replay of 1,089,744 working payments and 56 pairs of purchases. Run `python3 -IBu acquire.py` in the [native environment](../../../../../README.md#replay) to repeat the releases. Funding, the command and the timing of the interventions are supplied. The experiment uses the observers’ own counts throughout.
