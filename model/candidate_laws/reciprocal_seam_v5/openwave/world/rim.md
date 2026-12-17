# Three boundary rates predict an interior charge change

**2a · A held comparison.** With the preparation below, 1106 and 1107
can predict what observer 0 and 1119 report in a separate trial.
Three rates at boundary contact 9 imply a signed hit probability
**0.06238078** at interior contact 10. The prediction uses no input
exchange angle or electric price. It tests their transfer between
contacts on a specified branch.

[Experiment](rim.py) · [Exact masses and release probabilities](rim.json) ·
[Independent checks](test_rim.py)

## Visits and preparation

Use the [15-home opening](ELIGIBILITY.md) at Level 202, job
`20261216-v5-r13952-02`, seed 2026120202, shot zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1597150000 to short names. The [shared views](frames.py) admit the
same origins. The [echo survey](../echo/README.md) places contacts
5, 6 and 9 across the [relative boundary](LENS.md) of the region within
three contacts of both 1115 and 1118. Both ends of 10 lie inside.

Use fresh simulated primary copies, all 16 offers, sharp records and
the common selection $E_4=+3$ (4096 of 16384 weight units). At contact
10, record paired incoming loads and signed field. The three bins are
$(21,0),(21,4),(11,0)$. Keep the conditional law within each bin fixed.
Changing bin weights uses supplied sampling. Only the evaluator uses the
bin labels. The boundary decoder takes three probabilities alone.

On separate copies after the 16 panel offers, isolate the tested pair with
its terminal labels, link and fixed exterior. A double prevents release
and scores a miss. All guarded starts count. At 9, oriented 1106 → 1107,
record whether the final link minus its value at release is $+3$.
Use the endpoints' first or second continuing visit. In the unread arm
record the order after one visit and discard that answer. Both orders
continue. At 10, oriented 1118 → 1119, hold out the $+4$ hit after one
visit. No simultaneous clock or intermediate reading on the coherent
arm is needed.

## What makes the prediction possible?

Let $a$ be the mass of bin 3 (two incoming singles) and $B$ count
incoming singles on both ends of the three crossings. The
[split identity](../action/completion.md#a-cut-must-count-every-exit)
gives $B=3-\mathbf1_{\rm bin\ 3}$ on every selected history. Exactly
one single reaches 785 at 6, 1106 at 9 or 1118 at 10. Contacts 5
and 9 also contribute one fixed single each.

| Bin at 10 | Mass | 54 at 9, link 0 | 51 at 10, link 0 |
|---|---:|---:|---:|
| 21, 0 | 1536 | 256 | 0 |
| 21, 4 | 1536 | 256 | 0 |
| 11, 0 | 1024 | 0 | 512 |

Of the three possible positions of the single in either 21 bin after
the two splits, only one gives two singles at 9. Half of those still
permit the exchange after 14. In the 11 bin half survive contact 12
at the other detector. Hence the eligible fractions are $(1-a)/6$
and $a/2$. The signed hit at 9 excludes a 41 input with a $+1$ jump.

For the sharp 54 input let $p$ be the one-visit transfer and
$w^2=g^2+(9χ/2)^2$. The [two-order action](../action/README.md)
gives $p=(g\sin w/w)^2$. Write $F,U,C$ for the rates at 9 after one
visit, two with unread order and two coherent visits, respectively.
A dephased hit requires exactly one hop. The coherent amplitude
contains $\sin(2w)$. Thus

$$
 F=(1-a)p/6,\quad U=2F(1-p),\quad C=4F\cos^2 w.
$$

When $F>0$, the first two rates give $p=1-U/(2F)$ and
$\langle B\rangle=2+6F/p$. At the reference the entropy of the three
bins has $dH_{10}=\ln(3/2)\,da=-6\ln(3/2)\,d(F/p)$.
This reads a specific register. Even a sharp stock count at 1106
can identify $1-a$ in this family. The pulse additionally tests the
exchange dynamics.

For positive coefficients and $0<w<π/2$, recover
$w=\arccos\sqrt{C/(4F)}$, $g=w\sqrt p/\sin w$ and
$χ=2\sqrt{w^2-g^2}/9$. Transfer both coefficients to contact 10.
The predicted hit is $a(g\sin z/z)^2/2$, where $z^2=g^2+(8χ)^2$.

| Relative bin weights | F | U | C | Held hit |
|---|---:|---:|---:|---:|
| 3, 3, 2 | .06246226 | .06249998 | .12464857 | .06238078 |
| 2, 1, 4 | .03569272 | .03571427 | .07122775 | .14258465 |
| 5, 2, 1 | .07287264 | .07291664 | .14542333 | .03119039 |

For independent errors up to $10^{-7}$ on each input probability around
the receipt, interval arithmetic gives $|δa|<4·10^{-6}$ and held error
below $2.4·10^{-5}$ in all three cases. These are sufficient resolutions
for calculated rates. Replacing $w$ by $π-w$ and scaling both prices
by $(π-w)/w$ preserves all three inputs. This predicts .06120250 on
the first held cohort, missing by more than .001. This check excludes
that lift alone.

## The complete primary list changes the boundary calibration

The isolated panel starts 1104 with its first **catalogued** load, a
double at contact 14. In the full registration it starts single.
The [full-list check](test_rim_archive.py) adds [two receiver records](rim_archive.json)
to the [indexed extract](lens_archive.md) and verifies all 39 homes
on all 28 receiver views. The two-row file has SHA-256
`43e8beb7bd079983e503bfa1ec6d2108599b26a2349ccc3b4b88e90f2c47c685`.
The check follows every earlier appointment needed for the guard,
crossings and terminal readings of both pairs. This gives 14 offers.
The starting labels specify fresh copies. The seven receivers agree
on the opening loads, without supplying internal colours.

Home 784 starts double and meets three singles at 22096, 787 and
1104 in that order. A double arrives at 1104 with probability $1/8$,
independent of the branches bringing 54 to contact 9. On those
branches contact 13 meets two singles and does nothing. At 14 a
double blocks 1107 on half its visits. Thus **15/16 survive**, compared
with **1/2** on the isolated panel. In each 21 bin, 512 units reach
9 with 54. Of these 448 survive for certain and 32 of the remaining
64 survive. This gives 480 eligible units, up from 256.

Each raw boundary rate is therefore **15/8 times** its panel value.
At the reference $(F,U,C)=(.11711674,.11718746,.23371607)$.
The ratios still determine the same prices. Use $a=1-16F/(5p)$
here, or multiply all three rates by $8/15$ before the panel inverse.
Omitting this correction gives the impossible $a=-13/32$.
The last primary visit of 1119 is still contact 12. The 512 eligible
units there have 52 in place of 51 and the same charge jump. The
held prediction remains **.06238078**. The check repeats all three
mixtures and the $10^{-7}$ input test, retaining the $2.4·10^{-5}$
held bound. This transfer assumes the native exterior frequencies
within each bin. It does not condition on the archived placement at 14.

## Two panel controls and scope

- Replace only 1106's initial 5 by positive colour 1, changing charge. All loads,
  the three masses and the count identity survive. The $+3$ rate
  vanishes. Contact 10 now has identical labels when both singles
  survive. The held rate also vanishes. The inverse correctly fails.
- Each bin contains 128 units with terminal pair 41, link 3 at 9.
  Selecting these identical inputs from the first or last bin changes
  $B$ from 3 to 2. No experiment confined to that isolated input
  can detect the change, including additional coherent visits.
  Earlier histories or other contacts may distinguish them.

**2b · Limit.** The subset, selection, retained conditional frequencies,
sharp handoff and matched exposure convention matter. These comparisons
supply neither a physical area unit nor a proper duration. They predict
a charge record on the same finite construction.

From RER run `python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.world.rim`
and `python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/world/test_rim*.py`.
