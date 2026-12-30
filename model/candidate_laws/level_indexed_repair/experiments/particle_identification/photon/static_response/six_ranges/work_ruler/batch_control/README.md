# Can the single-grant calibration identify the boundary from a batch purchase?

**The nearest of the three restored-cycle calibrations says “all six neighbours forward” on every one of 24 batch panels.** It identifies that mounting eight times and misidentifies the others sixteen times. No tested dose separates all three with this rule. At each dose the [batch survey](../../work/README.md) supplies 15 squared work ranges from six separately funded buyers. The reading compared here is the shape of this vector, allowing an arbitrary positive common gain for each panel.

### How the comparison is scored

For the three boundary settings, take the [earlier restored cycles](../../../README.md) where each source grant travels alone. Apply the same four-term squared range to their exact per-door responses. Call one such template $t$, and let $x$ be a batch panel. Score it by the largest relative error among the 15 entries after selecting the best common gain,

$$
e(t,x)=\min_{g>0}\max_i\left|g\,t_i/x_i-1\right|.
$$

Writing $l=\min_i t_i/x_i$, $h=\max_i t_i/x_i$, the optimum equates the two extreme errors, giving $g=2/(h+l)$ and $e=(h-l)/(h+l)$. All entries are positive. This rule is retrospective. All templates attaining the lowest error share the classification; no tie occurred.

| Actual starting condition | Dose per buyer | Levels | Winning template | Exactly proportional to the winner? |
| --- | --- | --- | --- | --- |
| All six exterior neighbours vacant | 24, 48, 96, 192 | Complete 1 and bounded 202 | All six forwarding, 8/8 | No |
| Only exterior neighbour 0 occupied | 24, 48, 96, 192 | Complete 1 and bounded 202 | All six forwarding, 8/8 | No |
| All six exterior neighbours occupied | 24, 48, 96, 192 | Complete 1 and bounded 202 | All six forwarding, 8/8 | No |

Across all panels even the winning relative error is between $439/22945$ and $149/2932$ (about **1.91%–5.08%**). The [separate full-turn purchase](../README.md) used branches 0, 1 and 3 returning and tested two catcher prices. That independently recorded case is outside this three-template menu.

### An initially vacant neighbour can return a payment

On the bounded Level 202 batch with all six exterior neighbours initially vacant and 24 grants at source **32670721**, exterior neighbour **32670726** first receives twice from that source. It pays 32670725, receives a third time from the source, then pays **back to 32670721**. The source’s own thirteenth journal entry confirms the return. With individually cleared single grants and restored vacant catchers, a grant arriving there stops and the next trial again starts with the vacancy. The laboratory changed the funding schedule and which holdings survive until the next payment. This explains why transferring a boundary calibration between the two protocols needs a check.

Run `python3 -IBS read.py` to reconstruct both sets of ranges, pair the witness’s return ticket and reproduce all 24 classifications. The result tests this specific gain-adjusted rule on these doses. It neither excludes other observers’ decoders nor assigns an electric force to a work-range reading.
