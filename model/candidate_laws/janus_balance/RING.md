# Can the same interval survive a change of records?

**Yes, on a matched contact.** Both neighbours keep a position on a five-place ring. Each new comparison moves it one place forwards or backwards. Across the tested preparations that is enough to implement one common modular interval. The service never computes a logarithm. The full journal distinguishes changes that the ring forgets.

[Plan](RING_PLAN.md) · [Service](contact.py) · [Reader](contact_trial.py) · [Counts and digests](ring.json) · [Independent replay](contact_replay.py) · [Tests](test_ring.py)

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. OPH-04 and OPH-09 remain partial. The [earlier mismatch](CONTACT.md#the-interval-that-fails) between two different opening rules still holds. This comparison fixes the single opening and changes the evidence available to both neighbours.

## 1 · The change to the memory

On each paired contact the higher address retains its earlier private acceptance sign $a$. The two original signed inputs wait until the axial test. Ask on port 1 with input $a u_0$ and a fresh ticket each time. The smaller address uses $u_0$ for its ordinary comparison. Both neighbours keep every reply. Use the higher address's answers $y_1,\dots,y_n$. The sender has them in its own reports. The receiver obtains them on direct delivery.

Begin at position one. Advance one place for a positive answer and retreat one for a negative answer. Thus the position is $m\bmod 5$ for $m=1+\sum_j y_j$. Use the [same probes](CONTACT_PLAN.md) as before, now moving $k$ times that many places in the sense given by the recorded parity and sender answer. A control receives the evidence but always uses position one. One retained private sign, a position and the original registers suffice. This comparison reuses a stored classical sign. Repeated preparation from that sign is a design choice.

## 2a · Why the calibration transfers

Set $g=1/\sqrt5$ and $L=\log((1+g)/(1-g))$. Before the extra measurements $a$ has odds $\exp L$. A sharp query of the stated kind has answer probabilities $(1+yag)/2$. The reply's mask is independently oriented, its other sign is determined by the mask and answer, and the peer choice is independent. The smaller address's extra replies carry no evidence on $a$. Given $a$, fresh tickets make the successive answers independent. Consequently the likelihood ratio for the complete new records is the product of the factors $\exp(y_j L)$. The final odds are $\exp(mL)$. This calculation concerns the prefix just before the axial probe. It does not condition on later answers to the probe.

Let $s$ be the product of the two published opening masks. The [opening symmetry](CONTACT.md#1--change-one-orientation) leaves a fair common orientation independent of $a$ even with the extra reports fixed. The two retained input signs have zero means and signed product expectation $r_m=\tanh(mL/2)$ after removing $s$. In the spin product description the reference is therefore

$$
\rho_{s,m}=(I+s r_m Z\otimes Z)/4
          =\frac{\exp(s m L Z\otimes Z/2)}{4\cosh(mL/2)}.
$$

It is faithful at every finite $m$. In particular no recorded sign sequence has been discarded. The signed log ratio is linear in the **recorded evidence** even though the axial product saturates near one.

Write $\alpha=2\pi/5$ for the native turn. Calibrate once on the original single preparation $m=1$ by taking $t_*=\alpha/L$. Then at $kt_*$ the [conditional rotation](CONTACT.md#2a--what-the-modular-step-would-do) is exactly $ks\beta m\alpha$ on the receiver when the sender reads $\beta$. Reversing the roles gives the same interval. Adding $2\pi j/L$ to the calibration leaves every prediction unchanged since $km$ is an integer. A signed evidence count governs the **rate of this reference**. It is not the time spent collecting those messages.

This derives the change of question for the stated reference family from its conditional probabilities and one native calibration. The switch implements the required angle modulo five by addition. A second fit for the new groups would destroy the test. The derivation applies to any finite sequence offered by the apparatus. It gives the probabilities of the stated one-sided questions on fresh probes. It does not show uninterrupted evolution of the reference during earlier or later measurements.

## 2b · What both neighbours read

On 20 homes use all ten pairs including 0 and 1. On 80 homes use all forty including 0 and 8. Both members of each pair recover the same $m$, axial signs and probe scores from their own reports and copies. The first and last homes agree on all openings. The table gives the four-extra-question run on 80 homes, with the smaller address receiving at one change. The predicted means use only the single calibration and the signed count.

| $m$ | Pairs | Signed axial product, predicted | Recorded | $M$ | $E$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| −3 | 632 | −.8944 | −.8703 | .7184 | .2342 |
| −1 | 1,203 | −.4472 | −.4497 | .0224 | −.4298 |
| 1 | 1,826 | .4472 | .4425 | .0000 | .4611 |
| 3 | 2,452 | .8944 | .9021 | .7219 | −.3206 |
| 5 | 1,567 | .9839 | .9860 | −.4652 | .0274 |

Here $M$ is the sign product against the receiver's reset, and $E$ also multiplies by $s\beta$. The third [score](CONTACT.md#2a--what-the-modular-step-would-do) uses the sender's previous mask in place of its answer. The forecasts have the same form as on the original contact with angle $km\alpha$.

The six blocks cover 1,024 complete books. Under independent ideal tickets across pairs and releases, condition on the grouping counts. Each mean contains one score per admitted pair. Within a group the sign probabilities are the same after applying the indicated signs. Use simultaneous 95 percent radii $\sqrt{2\log(7440)/N}$ for all 186 means. Every interval contains its prediction. The largest radius was below .266 on 20 homes and .168 on 80. The score rectangles for $(M,E)$ separate all five positions in each direction on 80 homes.

**A control that can fail.** With two extra replies, for $m=-1$ the first direction gave $E=-.471$ against $+.444$ at fixed position. For $m=3$ it gave $-.272$ against $+.433$. Both directions separated both changes. At $m=1$ the two rules stayed compatible. With one extra reply at $m=0$ the two directions gave $.036$ and $.025$, excluding the ordinary one-turn prediction $.447$. All of these control comparisons use 80 homes.

**What five positions can remember.** At fixed $s$ and sender answer the five histories above require five distinct native questions. A service selecting that question deterministically from a compressed history with no other access to the replies needs at least five distinguishable positions. The register attains this bound for the movement alone. It does not replace the journal. In particular $m=5$ and $m=0$ give identical turns for every integer $k$ yet sharply different axial products. The latter was $.016$ at $m=0$. No integer repetition of the movement resolves that ambiguity.

The calibration refers to these conditional pair references. The law supplies the shared orientation, stored sign, order of probes and direction of the turn. All tested pairs are disjoint. No signal is shown to spread across successive pairs. No waiting time without new reports, field clock, proper duration, gravitational shift or particle mass has been measured.

The [next comparison](PATH.md) tests the same interval across two overlapping contacts.

## Replay

The [plan](RING_PLAN.md) fixes the seed blocks and orders. Each group in the [receipt](ring.json) lists the two axial signs and signed product, then $M,E,W$ for each probe in order. Totals are negative then positive. Each digest covers the concatenated book digests in seed order. The independent replay uses the sender's full signed sum and native permutations, checks every contact decision and delivery, and compares all three orders at the first seed in each block. The tests also evaluate the four-dimensional matrix conjugation independently.

~~~sh
python -B -m model.candidate_laws.janus_balance.ring_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_ring.py
~~~
