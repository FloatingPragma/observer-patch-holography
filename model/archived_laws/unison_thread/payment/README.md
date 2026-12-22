# Can the electric work alone weigh a lost pair?

**Two complete Thread settlements give the same first field readings.
One pair disappears in one preparation and none in the other on that
write.** A price that uses only this field comparison cannot account
for a common positive rest cost of each discrepancy.

[Plan](PLAN.md) · [Preparation and execution](run.py) ·
[Archive and seals](records/manifest.json) · [Reader](read.py) ·
[All differences](result.json) · [Tests](test_payment.py)

## 1 · A conditional comparison on the law's support

Use the L1 sphere with 80 homes. Select the first scheduled edge by
the opening ballots. It connects homes 14 and 32. Before drawing the
opening offers, prepare two doubles and two vacancies as follows.
All other loads equal one.

| Preparation | Vacancies | Doubles | Active writes | Seals at 0 and 79 |
|---|---|---|---:|---|
| A | 14, 2 | 32, 1 | 3 | 15, 15 |
| B | 0, 2 | 32, 1 | 5 | 17, 17 |
| Reversed A | 14, 2 | 32, 1 | 3 | 15, 15 |
| Reversed B | 0, 2 | 32, 1 | 5 | 17, 17 |

The [local preparation](run.py) consumes the ordinary 80 opening
draws and returns legal labels for the selected loads. It runs in
a single experiment process. Only [Shuttle's](../../unison_shuttle/law.py)
first random stream uses this wrapper. The experiment restores
Shuttle's NumPy binding when that stream is created, including a
cleanup on exceptions. All later draws retain their ordinary positions
and the hand generator is unchanged. The existing offer-order control
permutes each first pair of Gaussian errors to realize the specified
comparison sign. Their unordered values are unchanged. The matched
runs give home 14 the higher offer on edge 53. The control reverses
only this comparison. The remaining signs ensure the other charges
stay where they are through this write. All subsequent offers use
the ordinary law.

This is a **conditional support witness**. Every specified load,
ballot order and finite set of strict offer inequalities has positive
probability. Matching the noise across runs tests an exact dependence.
The four arms give no frequency estimate for ordinary starts.

The [Thread trigger](../law.py) operates throughout. The actual
Collider service supplies every repair pass. The full simulation
continues through agreement and delivery, with no hand overrides.
Every comparison, meter array and version including signs and seals
agrees with the late legal service replay for its arm. A second
execution reproduced the manifest byte for byte.

## 2a · One active write and two receiver copies

At seal, observers 0 and 79 each recover the comparison on the
first active label of each origin. They include the next opening
meters before those contacts act. Each origin counts π/(6 log 3)
per active write in the reference convention. This is the grouping
of contacts in the update. It assumes no physical simultaneity.
The comparison **across** preparations is an external experiment.

| Arm | Recorded loads at 14,32 | Pairs lost on label 1 | Active hand reads there | Edge 53 close | Two next opening readings |
|---|---|---:|---|---:|---|
| A | 02 → 11 | 1 | 14, 32 | −0.332980 | 1.209822, −1.537943 |
| B | 12 → 21 | 0 | 32 | −0.332980 | 1.209822, −1.537943 |
| Reversed A | 02 → 11 | 1 | 14, 32 | −0.172292 | 1.370509, −1.377255 |
| Reversed B | 12 → 12 | 0 | none | −1.172292 | 0.370509, −2.377255 |

In A and B all 120 gains and **all 768 meter values** match exactly.
The meter comparison covers 240 opening readings, 168 loop components,
120 closes and 240 next openings. Both receiver copies give the same
result. The gains vanish except for +1 at edge 53. Identical links at
opening and identical gains determine the same first field step in
[the connection](../../unison_loom/connection.py). The two preparations
also share the same detector errors. In the reversed pair the gain,
close and both next opening values on edge 53 differ by one. The
reversal changes the opening link between the two panels. Compare
A with B **within** each panel.

## 2b · An exact bound on the payment rule

Let a common additive stock give the double and vacancy excesses
$m_+$ and $m_-$ over a single. Allow any one price $W$ determined by
the matched field readings and gains on this cut. If no other account
pays or receives work, the two balances would require $W=m_++m_-$
and $W=0$. Thus

$$
\max(|W-(m_++m_-)|,|W|)\ \ge\ |m_++m_-|/2.
$$

For equal positive excesses $m$, one arm must miss by at least $m$.
Under the [transfer-first kinetic convention](../../unison_loom/ACTION.md#work-and-stability)
the opening electric value is zero, so the gain costs $1/12$ in both
arms. This convention sets units and omits the subsequent loop kick.
The bound does not depend on that specific convention.

The actual transactions and hand read masks **do** distinguish the
arms. A detector using these, later records, another energy reservoir
or a position-dependent interaction could return different prices.
This extends the [additive stock bound](../SOURCE.md) to a common
field payment on this cut. It does not exclude a conserved extended
energy or establish gravitational mass. Compare the [ordinary Shuttle
work test](../../unison_shuttle/balance/README.md) and [different
routes losing the same pair](../../unison_shuttle/exchange/README.md).

## Repeat from the repository root

The first two commands use the archived deliveries. The remaining
commands need the [pinned Collider checkout](../REPLAY.md).

~~~sh
python -m model.candidate_laws.unison_thread.payment.read | cmp - model/candidate_laws/unison_thread/payment/result.json
python -m pytest -q model/candidate_laws/unison_thread/payment
work=$(mktemp -d)
python -m model.candidate_laws.unison_thread.payment.run ../large-defect-collider "$work/records"
cmp "$work/records/manifest.json" model/candidate_laws/unison_thread/payment/records/manifest.json
~~~
