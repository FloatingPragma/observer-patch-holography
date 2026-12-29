# Can two sources be tested separately at the same aperture?

Yes. Twelve grants pay for science transfers from the same eight homes on every run. Changing which homes pay early switches the **signed current** while preserving every home’s total paid load. At contact cut eight the observers pair each outgoing ticket with its receipt and count the net crossings early and late. Their reading is half the difference. The preparation supplies the two windows and sixteen equally weighted placements. Each probe identifies its own launch from its local journal and pairs its outgoing ticket with the receiving home’s entry. [Registered preparations and forecasts](PLAN.md) · [Archived journals](books.json.gz)

| Variance at cut eight, in squared ticket units | Baseline | Core alone | Annulus alone | Both | Core reversed alone | Reversed core and annulus |
|---|---:|---:|---:|---:|---:|---:|
| Opening 1504 | 0 | 1 | 5/2 | 7/2 | 1 | 11/2 |
| Opening 1500 | 0 | 1 | 0 | 1 | 1 | 1 |

For each placement on both bounded Level 202 openings, subtract the matched baseline from each reading. The two separately switched currents sum to the independently acquired joint current, including when home 4 swaps its early and late timing. On 1504 the ordinary pair has covariance zero. Reversing home 4 leaves the two marginal distributions intact and raises covariance to one. On 1500 the annular switch contributes a constant +1. The baseline current is zero on both openings. All 64 joint histories reproduce the earlier joint journals byte for byte in their decoded payloads. [Independent current and probe readings](readings.json)

**Does a probe also move inward by the sum of those effects?** At home 43 on 1504 the probe’s first recipient was one contact layer inward on 10, 15, 10 and 10 of the 16 placements, respectively, for the baseline, core alone, annulus alone and both. The additive prediction for this binary reading fails at five specific placements. At home 41 on the same opening it holds at all sixteen. Each probe spends its own reserved ticket between the two source windows. The table measures currents at one contact aperture. Recovering inward free motion at a measured radius, or a lensing prediction from a physically weighed source, still requires an implication from those same observer readings.

**How far does the variance result extend?** The four core donors at homes 0, 2, 4 and 6 each leave a signed reading. On 1504 their separate covariances with the annulus are 0, +1/4, −1/2 and +1/4. These are retrospective comparisons of the donors in the core-only arm against the separately switched annulus. This experiment switches whole groups. There are no single-donor intervention arms.

The annular homes distinguish only three prior joint receipt histories. Let a deterministic reader of those histories return x, y and z. Home 2's centered readings sum to (0, 1, −1) in the three classes and home 4’s sum to (4, −1, −3). Equal exposure gives sixteen times the two covariances as y−z and 4x−y−3z. Both can vanish only when x=y=z. Accordingly, the zero covariance of the entire core and a varying annulus cannot extend to every individual core mark on these preparation records, at any funding budget. [Finite implication](Subsources.lean)

Run `python3 -ISB read.py` for a standard-library replay of all 192 histories. Run `python acquire.py` with the simulator environment to regenerate and compare the journals. From the repository’s Lean directory, `lake env lean <path-to-Subsources.lean>` checks the class implication.
