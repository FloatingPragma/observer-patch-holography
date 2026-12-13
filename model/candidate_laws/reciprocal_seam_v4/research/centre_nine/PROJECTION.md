# Can a mark at one holder replace the weak link readings?

**Only with an isolation condition.** Two simultaneous pairs already give a different four-holder load report. Its probability is **1/8** under the proposed rule with owner marks and **zero** with the [link rule](../centre/rule.py). With three pairs even all current marks, labels and electric balances together can miss which move is funded.

For a lone pair, the [one- or two-edge path](../centre/Bounds.md) has a natural mark. When the pair is adjacent, mark the endpoint carrying the credit. When it stretches over a vacant holder, leave the mark at that middle holder. The marked endpoint can move to a vacancy, leaving its mark. An unmarked weak single can move into an adjacent marked vacancy. Adjacent weak singles can relay their mark. Use the same coherent tie T on an allowed move and the identity on a refusal. Here the only mobile stocks are weak, all relevant electric moves are funded and intermediate sites are vacant. The test asks whether those local prescriptions still represent the original link rule when several pairs meet.

## One shared apparatus

Use the [same checked camera archive](README.md), release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The table lists storage rows in that inventory. The cycle runs v₀, y₀, v₁, y₁, v₂, y₂, v₀. Each xᵢ touches vᵢ. All subscripts below wrap modulo three.

| i | xᵢ | vᵢ | yᵢ | Three parked colour sites in path order from xᵢ |
|---:|---:|---:|---:|---|
| 0 | 48011982 | 48011990 | 48011987 | 48011971, 48011974, 48011966 |
| 1 | 48011985 | 48011988 | 48011986 | 48011937, 48011940, 48011938 |
| 2 | 48011979 | 48011991 | 48011992 | 48011934, 48011942, 48011939 |

These are **fresh preparations** using the enrolled contacts. For each enabled i, supply a double at xᵢ and three parked colours along its path. The colours supply three electric thirds to xᵢ. Outward from xᵢ use f = (−3,−2,−1) and z = 2f modulo six on those legs, satisfying the electric and centre incidences. All other sites are vacant initially. Give the active contacts f = z = 0 and electric reserve 9. Park everything except the stated offers. No new spacetime or time calibration enters.

Open the enabled doubles simultaneously into their vacant vᵢ. Each produces one weak stock at each end. The coin places one unit of credit at vᵢ with probability 1/2. Each ordering with each coin has probability 1/4. Give two consecutive tie offers to each enabled vᵢ toward yᵢ₋₁. These contacts are disjoint. Since T² is the conditional full exchange, vᵢ advances exactly when it has the credit. It leaves an odd link and a mark at the vacated vᵢ. The moved stock has no credit. The electric cap covers both labels.

## Two simultaneous pairs

Enable only 0 and 1. After the above offers, apply **one** tie on y₀–v₀. Read the four terminal loads on fresh trials and count the joint event

    y₂ occupied, v₁ vacant, y₀ vacant, v₀ occupied.

The first two reports require both advances, with probability 1/4. Just before the last tie the unmarked weak single at y₀ neighbours the other pair's empty marked v₀. The owner rule allows the move with probability 1/2. The link rule refuses it. The odd link from y₀ goes to v₁. The offered y₀–v₀ link is even, so its activation would require a credit the stock lacks. The four-holder test counts all releases. No intermediate coin reading or knowledge of a weak label is needed.

## Three simultaneous pairs

Enable all three. Compare the preceding schedule to a second using vᵢ→yᵢ for the two consecutive offers. At this stop read all three xᵢ as lower and all three yᵢ as upper. This event has probability 1/64 in each preparation. Count it jointly with the final test below.

At the stop the two preparations agree on **every current site label and mark**, the three opening coins, all electric readings and every reserve. The upper stocks move zero electric charge. All vᵢ are empty and marked. The difference is which alternating three cycle links carry odd parity. After the same single tie on y₀–v₀, the joint probability of the stop event and an occupied v₀ is zero on the first schedule and 1/128 on the second. Thus even a decision from the entire projected snapshot cannot predict that next load under both schedules. Retaining the trajectory or a direction at each mark would supply additional information.

This matters for [the nine-site comparison](README.md). An isolated pair can be described with one mark in this vacancy sector. Letting several pairs use each other's marks introduces new moves that can change the weak pairing and separation readings. The link-budget bound on the nine-site score cannot be transferred to that changed rule without a new proof. Neither example establishes binding of three constituents.

## Reproduce

Run this block from the repository root with `.venv/bin/python -B`. It checks every contact, the four-outcome opening, the two-pair terminal probability and the two possible last links on the three-pair stop.

```python
from fractions import Fraction as F
from itertools import pairwise, product
from model.candidate_laws.reciprocal_seam_v4.research.centre.rule import Contact, full, strict
from model.candidate_laws.reciprocal_seam_v4.research.cut_colour.study import camera

g = camera.inventory(camera.camera.load_camera())
x = [48011982, 48011985, 48011979]
v = [48011990, 48011988, 48011991]
y = [48011987, 48011986, 48011992]
tails = [(48011971, 48011974, 48011966), (48011937, 48011940, 48011938),
         (48011934, 48011942, 48011939)]
for i in range(3):
    path = (y[i-1], v[i], x[i], *tails[i])
    assert all(g.has_edge(a, b) for a, b in pairwise(path))
    assert g.has_edge(v[i], y[i])

arms = strict(Contact(6, 0, 0, 9, 0, 0))
assert len(arms) == 4 and all(a*a == F(1, 4) for *_, a in arms)

def advance(arm):
    c, side, _, _ = arm
    out = full(Contact(c.right, 0, 0, 9, 0, side))
    assert bool(out.right) == bool(side)
    return out

link = mark = F(0)
for first, second in product(arms, repeat=2):
    a, b = advance(first), advance(second)
    if not a.right or b.left:
        continue
    assert a.z == b.z == 3 and a.credit == b.credit == 0
    last = Contact(b.right, 0, 0, 9, 0, b.credit)
    w = (first[-1] * second[-1])**2
    link += w * int(full(last) != last) / 2
    mark += w / 2
assert (link, mark) == (0, F(1, 8))

selected, = (arm for arm in arms if arm[0].left == 5 and advance(arm).right == 4)
moved = advance(selected)
assert moved.f == 0 and moved.reserve == 9 and moved.credit == 0
stop = selected[-1]**6
assert stop == F(1, 64)
for z, result in ((0, 0), (moved.z, F(1, 128))):
    last = Contact(4, 0, 0, 9, z, 0)
    assert stop * int(full(last) != last) / 2 == result
```
