# A fair placement from the preceding strict write

**2a · Observer 0 receives either weak stock with probability ½ given its
presence at 16.** This uses one earlier collar coin on the same trial
and a granted exchange. No second source of randomness is needed.

[Exact table](coin.json) · [Replay](coin.py) · [Checks](test_coin.py)

Use the [fresh strict trial](../../SPEC.md#three-terminal-comparisons)
on Level 1, release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The deposited contacts A = 16→12 and B = 0→16 have priorities 6 and
25. These give order only. Supply loads (2,0,0) at (12,16,0) in place
of the archived (2,1,0), both fluxes +3 in thirds and the same exterior.
Hold other contacts and the field step idle.

1. At A the completed strict write has two private collar answers c=0,1.
   For **each** c the amplitudes on (stock at 16, stock at 12, A) are
   +½ on (4,5,3) and −½ on (5,4,0). Thus c is fair even conditional on
   either stock. The signed contrast −2 is constant. Supply a
   [private coin read](../../../reciprocal_seam/SPEC.md#declared-construction)
   at 16. A sealed load journal alone gives no such answer.
2. At the next shared B appointment the primary comparison leaves 0
   vacant and 16 occupied. At a further matched appointment, if c=1
   book a full exchange including the link shift. Otherwise wait.
   Read occupancy and stock at 0 and compare B with its reverse at 16.
   Keep all attempts. The result assumes every request is granted,
   including permission to move the formed partner.

The four equally weighted terminal rows give vacancy, neutral upper and
charged lower at 0 with probabilities ½, ¼ and ¼. Only the lower changes
B, from 3 to 0. The mean change in B²/108 is −1/48 in generator units.
Preparation, collar access, timing and controller costs are additional.
Refusing every request leaves 0 vacant.

**Control.** Book instead when A=3. Occupancy remains ½, but only the
upper moves. Charge at 0 and both readings on B now agree exactly with
refusal. Reading A identifies the stock and destroys order coherence.
On separate copies omit the booking and release for four continuing
counts A,B,A,B. The lower reply at 0 is .316510024 after either coin
answer alone and .435447837 after an unread A mark. Absolute probability
errors below .05 separate these calculated rates.

The coin covers this conditional comparison only. All 20 odd primary
inputs lack a coin of their own. The [general controller](../../FOUNDATIONS.md#a-comparison-that-restores-fair-ties)
supplies a separate trial. The primary tie obstruction stands.

Replay from RER with
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.repair_comparison.coin`.
