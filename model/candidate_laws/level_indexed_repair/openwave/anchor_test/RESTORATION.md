# Can more funding recover W’s job and restore the apparatus?

**2a · OW-02.** On the two [guarded changes](README.md), no finite continuation after the pair’s fixed probes can both deliver W’s job and restore the stated blank endpoint. The ordinary repair does both. The obstruction holds for any nonnegative funding locations, amounts and timing on either receipt priority. The choice of endpoint matters.

## The comparison

For each rule use its own blank with both probes, two grants at M, one at K, then one each at A and B. Clear each stage. The target consists of working holdings, ready doors and next service lane. Require W (32674310) to record a receipt from M (32674307) then one from K (32674309), and 32674305 to record W’s payment. On the pair, begin at the cleared cut immediately after both probes. The ordinary pair already delivered M’s payment. One grant at K then two at M reach the target. Neither guarded pair has delivered M’s payment at the cut.

Let R be 32674328, N be 32674335, X be 32674317, Y be 32676882 and Z be 32674332. Both Y and Z must remain vacant. The [original opening](../../experiments/particle_identification/energy/rest_pair/acquire.py#L41-L82) starts those working stations empty. Neither receives in the blank or the two probed pairs. Z is absent from the compact [restoration archive](../../experiments/particle_identification/energy/rest_pair/reset.json.gz). The [wider full-turn records](../../experiments/particle_identification/energy/rest_pair/standard.json.gz) match every shared contact and supply actual receipts on separate copies. Three grants at 32674318 lead to X paying Y. Three at N lead to N paying Z. Both receiving stations retain a unit. Neither is a collector.

## Why a larger budget cannot help

M, R and N already hold one unit each and must finish with one each. A working payer always retains one. The vacancy guard therefore prevents even simultaneous arrivals from changing these three ready doors. Each station’s issues follow its cyclic door order. If the initial and target doors are $d,t$, its issue count must be congruent to $t-d$ modulo three. It must issue at least as many units as it receives, since it starts and ends full and extra grants cannot be negative.

Start with the first issue count at M that includes a payment to W and reaches M’s target door. Count how many of these payments go to R. Round R’s issue count up from that many to the required residue. Repeat for N. Any larger counts preserve the following mandatory prefixes.

| Vacancy rule | M must first pay | R must first pay | N must first pay |
|---|---|---|---|
| Backward | W, 32676868, R | N, M, X | B, Z, R |
| Forward | R, W, 32676868, R | X, N, M, X | B, Z, R |

Either direction requires N to fill Z. A later payment cannot empty Z. The backward rule also forces X to fill Y because X already holds one and its next customer is Y. The forward rule starts X empty, so this second argument is unnecessary. The contradiction uses just the required holdings and doors at the indicated stations. The [local retention and first-recipient proof](JobPrice.lean) supplies the invariant. The residue argument here extends it to arbitrary further issues.

## Control and scope

Drop the requirement that M pay W. On the backward pair give one grant each to W and 32676868 together. On the forward pair give one each to W and M together. Clear, grant one at K and clear again. **Both reach the exact blank endpoint and 32674305 hears W.** W hears only K. The missing bilateral ticket is what distinguishes these apparent successes.

Run `python3 -IBS restoration.py` here. The [checker](restoration.py) uses [collision.py](collision.py) with both original compressed archives, verifies the two independent working receipts and computes the obligatory prefixes on both priorities. This is a retrospective finite implication. It concerns the specific target, the fixed pair preparation, the two vacancy-guarded changes and W’s stated job. It gives no exclusion for a different common target, interventions before the probe cut, direct withdrawals or an unguarded change. It does not identify the funded work with an electron’s physical rest energy.
