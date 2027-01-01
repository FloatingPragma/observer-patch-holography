# Two populations rule out one proposed clock

**2a and 2b · Observer 1028 on Level 4 and observer 32674306 on both Level 202 collars.** On their second receipt the observers find a positive L result **11/20** of the time for the diluted preparation after the switch. Using the first preparation to date the switch and using each population to set its own entropy slope predicts **17/20**. Even allowing a common distribution of elapsed times cannot fit the two measurements.

## Which readings are shared?

Use the [delivered records](README.md) with two ways of enrolling trials. A uses the positive L preparation. B uses two blocks of positive L and three of negative Z. Each block contains all eight tickets. These are exact weights applied to existing records. The comparison is a test of the calibration on that census, with no new independent sampling. The detector reads the two incoming signs. The ensemble labels are used only to pool answers.

| Enrollment | Z positive in either order | L positive before | L positive after | D positive in either order |
|---|---:|---:|---:|---:|
| A | 1/4 | 1 | 1/4 | 1/2 |
| B | 1/10 | 17/20 | 11/20 | 1/2 |

Hold the relay order and detector choice fixed. Remove the twelve writing payments. Every remaining door sequence, including issues and receipts, is identical across enrollments once payloads are omitted. Even retaining the payloads at both gates, their **joint** records through the second gate credits have the same distribution. Each gate receives, pays and receives. Each of four pairs of three-entry records occurs twice per block. The gates are 24 and 102 on Level 4, 32670724 and 33360910 on the two collars.

Thus a timing rule based only on these door sequences or those paired gate records has the same distribution on A and B. This comparison provides no independent reading of the duration inside the gate intervals. The private writing orders differ and a timing variable correlated with the private preparation could affect the response.

## The tested implication

Assume the [positive representation](../PROOF.md), affine pooling and the [maximum entropy reference](../CALIBRATION.md) at the measured Z population $p$ of **each** enrollment. Test the hypothesis that the switch acts on the prepared ensemble by its modular flow for a common parameter $s$, or a common distribution of $s$ independent of the input. These are hypotheses. In the actual protocol the gates complete the preparation.

The odds $(1-p)/p$ are 3 and 9. Write $\theta=s\log 3$. The first rotation has angle $\theta$, the second $2\theta$. For B the negative Z part has constant L probability $3/4$ under this rotation. The positive L part has weight $2/5$. Thus the predictions for the switched measurements are

$$
P_A=\tfrac58+\tfrac38\cos\theta,\qquad
P_B=\tfrac7{10}+\tfrac3{20}\cos(2\theta).
$$

Matching A exactly forces $\cos\theta=-1$ on every contributing interval. Then $\cos(2\theta)=1$ and B gives 17/20. Its measured 11/20 requires the opposite sign. If separate times are allowed, the two sets of possible parameters are odd multiples of $\pi/\log 3$ and $\pi/(2\log 3)$ respectively. Their nearest separation is $\pi/(2\log 3)$. An independent common bracket narrower than this in the proposed modular units cannot contain a solution for both trials.

## How far can jitter help?

Let $x$ be the mean of $\cos\theta$. The two absolute errors are

$$
e_A=\tfrac38(1+x),\qquad
e_B=\tfrac3{10}\mathbb E[\cos^2\theta]\ \ge\ \tfrac3{10}x^2 .
$$

For $x$ between −1 and 0 the first expression increases and the lower bound decreases. Their crossing at $x=(5-\sqrt{105})/8$ is optimal, since a constant angle realizes equality and positive $x$ only raises the first error. At least one miss must be **12.9 percentage points or more**, even after choosing the best common time distribution.

## What survives?

A reference **fixed across both preparations** at odds 3 with angle $\pi$ fits both. So do separate times, or the actual classical selection of preloaded instructions. Matching the gate frequencies alone cannot establish that the time is independent of the input. The result excludes one joint choice of reference, dynamics and timing. It does not exclude a modular clock derived from an independently measured quiet region.

Run `python3 -IBS rate.py` here. The [check](rate.py) replays all 768 local comparisons, verifies the paired gate records and door histories, reconstructs the table on each mount and bounds the optimal error by exact fractions.
