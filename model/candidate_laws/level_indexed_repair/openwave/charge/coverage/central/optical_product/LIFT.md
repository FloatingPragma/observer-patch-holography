# Which signed readings preserve the optical residue?

**2a, 2b · A conditional five-unit bound.** Suppose the ten workers’ real signed readings, in the optical calibration with T = +1, are integers and reduce modulo three to the earlier compact-support meter. Require the same agreement on each exterior payment and ready-door increment. Then at least one of K and J has magnitude **five** or greater. The earlier bound from the ten-worker records alone was four. Compatibility of these two instruments on electric charge remains a physical premise. [Ten-worker calibration](../../../../../experiments/particle_identification/photon/charged_target/converted_pair/EXTENDED.md) · [Seven-worker receiver comparison](README.md)

The calibrated family has exterior gains $L=a$, $R=21-a$ and worker readings $K=a/3$, $J=8-a/3$. The earlier oriented meter gives 2 at K (32674318). At E (32674313), the three payees in door order have residues 0, 2 and 1. K and M carry the last two. J (32674328) lies outside the earlier meter’s prespecified support. Its zero residue also follows from P’s full turn to Z, K and J, since Z and K contribute 1 and 2. [Original calibration](../../../../../experiments/particle_identification/charge/read.py)

Consequently $a=6+9n$, $K=2+3n$, $J=6-3n$ for integer $n$. These values suffice at all ten workers, nine exterior recipients and 30 working door increments. For $n\le0$, J is at least six. For $n\ge1$, K is at least five. The least possible maximum occurs only at $n=1$. Requiring both private outlet gains to be nonnegative leaves two alternatives.

| L, R | K, J | Retained and delivered when J pays P | Three K grants minus three J grants |
|---|---|---|---:|
| 6, 15 | 2, 6 | 3, 3 | −12 |
| 15, 6 | 5, 3 | 0, 3 | +6 |

Across all **72** recorded releases and every compatible $n$, the only first door carrying the entire nonzero deposit is J→P at $a=15$. It occurs in six archived exposures. Both candidate wirings give zero modulo three at J and P, so the residue cannot identify that complete transfer. [Paid releases](../../../../../experiments/particle_identification/photon/charged_target/converted_pair/first_handoff.json.gz) · [Exact checker](lift.py)

**Deciding comparison.** The three-grant K and J arms have identical closing worker prices and different exterior receipts. An independently calibrated signed-work meter applied to those arms would distinguish −12 from +6. Reweighting the existing receipts simply implements the chosen calibration. If D is independently identified with one electron charge and a common electrical gain applies, the five-unit bound becomes five electron charges at one worker. Product number and electric coupling remain open. Run `python3 -IBS lift.py` here. Check the [real-valued proof](CompatibleLift.lean) from the repository’s Lean directory with `lake env lean /absolute/path/to/CompatibleLift.lean`.
