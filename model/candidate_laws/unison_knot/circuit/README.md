# A vacancy returns within one write

**All twenty homes recover their original loads. Five transfers
cost 5/12 in the calibrated field account.** Blocking the first
transfer leaves the same loads with zero cost. A change in energy
assigned to the loads alone cannot pay for both.

20 December 2026 · [Plan](PLAN.md) · [Acquisition](acquire.py) ·
[Receipts](receipts.json) · [Deliveries](deliveries.npz) ·
[Reader](read.py) · [Measurements](read.json) · [Tests](test_circuit.py)

## 1 · The path

On two full L0 [Knot](../law.py) runs, put the vacancy at 0 and a
double at 12. Supply the ballot and first offers in the plan. Only
the offer from 0 to 1 changes between runs. Release all controls
after the first opening. Every subsequent write uses the ordinary
law. The blocked run settled after 10 active writes and the circuit
after 15. Both reproduced under opposite service. All twenty
recipients agreed on the active records in each run.

Home 0 counts $\pi/(6\ln3)$ per active write. It records these
contacts in order on its first write.

| Setting | With 1 | With 4 | With 6 | Transfer path |
|---|---:|---:|---:|---|
| Blocked | 10 | 10 | 10 | None |
| Enabled | 12 | 28 | 10 | 0 → 1 → 2 → 3 → 4 → 0 |

Word 12 gives the vacancy to a single neighbour and 28 takes it
back. Homes 1 through 4 each record 28 followed by 12.
Their signs on that write are −, +, −, +. The blocked run has no
first-write signs. The whole load vector agrees. The histories differ.

## 2a · A second reading at 0

The first contrasts give full turns. The initial links are therefore
identity, the loop force vanishes and the incoming electric level is
zero. Subtract the blocked reading with matched errors. The first
electric changes at 0 are +1 toward 1, −1 toward 4 and zero toward
6. The next ring reading tests the effect of those transfers.

For signed sum $z$ around a ring the [field drift](../../unison_loom/ACTION.md)
predicts trace shifts $3(e^{iz/9}-1)$ and $2(e^{-iz/6}-1)$.
Ring 0 has $z=5$. Home 0 records shifts of −0.45118 + 1.58225i
and −0.65518 − 1.48035i. Across 30 electric components and 48 real
ring components the largest error is below $6\times10^{-15}$.
This precision comes from cancelling matched noise across two
laboratory runs. The local write count gives no physical travel speed.

## 2b · What the shared records exclude

After delivery, observer 0 can check both ends of all thirty
contacts. Five unit gains give $\sum f^2/12=5/12$ on this opening.
The [source-first and midpoint costs](../../unison_loom/ACTION.md#work-and-stability)
both equal the kinetic gain because the first force is zero. The
measured potential change from the real traces is +0.32098029.
The field gain is +0.73764696. Both are zero in the blocked arm.

Let $L$ denote the entire labelled load vector. Any fixed energy
$F(L)$ has zero change around the circuit, even if it couples
different homes. Even allowing a different function at each end
gives the same payment in both arms. The field requires different
amounts. The controlled source, detector, reset, hand and memory
accounts remain open. The result concerns one write of this
candidate. The final law and a physical energy calibration remain
unknown.

## Keep the read fixed

[Two routes returning the same hand](DETOUR.md) control for
the different read and reset counts here. A later transfer on
a previously used link can cancel the first work difference.

## Reproduce from the repository root

~~~sh
p=model.candidate_laws.unison_knot.circuit
python -B -m "$p.read"
python -B -m pytest -q --noconftest -o consider_namespace_packages=true model/candidate_laws/unison_knot/circuit
python -B -m "$p.acquire" ../large-defect-collider
~~~

The last command runs the pinned Collider on every forward pass
and compares the new settlements with the saved deliveries.
