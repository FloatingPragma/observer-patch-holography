# Can any of the eight preparations isolate a path?

**2a · Level-indexed repair v0.1.** No mixture of the eight tested openings hides the setting from all of P's questions. This is a retrospective test of the [original 96 releases](../README.md). It concerns hiding a setting on an isolated path of a proposed phase gate. It does not require an unobserved state of the screen.

## Ask P alone

P keeps two strips of answers to “Did F pay me?” Keep intakes 9–24 before the setting and 65–68 after. Work separately at each placement. The [reader](inputs.py) checks that the earlier strip distinguishes all eight openings without a grant label, and is unchanged within an opening. P chooses either to listen or to pay once at 49. Compare early versus late at Y.

| P’s choice | Openings on which both strips match across settings |
|---|---|
| Listen | 1, 3, 5, 7 |
| Pay once | 0, 2, 4, 6 |

No early record can match a different opening's late record because of the first strip. Thus for any admission weights $p_g$ and $q_g$ for early and late, respectively, the overlap of the two transcript distributions for listening is exactly $\sum_{g\ {\rm odd}}\min(p_g,q_g)$. The overlap for paying once is the same sum over even openings. Their sum is at most one. Total variation equals one minus overlap, so **one of the two questions has contrast at least one half**. Giving equal weight to all eight attains one half on each question with these strips. More records may improve the distinction. Admission must be independent of the later choice of question.

If a preparation is supported on one path of a relative phase gate, the setting leaves its predictions invariant under every fixed subsequent detector. The same holds for any preparation with no coherence between those paths. This excludes every tested mixture as such an input under that interpretation. It covers the full eight-opening family even though the [two-opening comparison](../ALTERNATIVES.md) gave equal single frequencies. Dropping the earlier strip or preparing different mixtures for each question changes the test.

## What H adds

Keep the same registration throughout. The [paired reader](check.py) checks all three commands including the four-issue control. At either placement the three matched P,H answers ending at 48 identify the opening. The Y number on H's P receipt 48 minus the number at 53, reduced modulo three, gives zero on late and one on early on all 96 releases. H reads this without knowing the opening or command. Even choosing different mixtures for the two settings gives disjoint records.

There is a stronger conditional implication. In a proposed finite quantum description let $S$ be the span of the supports of the eight input preparations on one placement. Include all memory available to a **common** subsequent measurement. Let the early action be a unitary $U$ relative to late. H’s perfect binary record requires its early effect to vanish on $S$ and equal identity on $US$, hence $S\perp US$. No density matrix supported in $S$ can be invariant under the action, even if additional coherent combinations in that span could be prepared. The input to the common measurement must allow at least sixteen distinguishable records, including the earlier information. This dimension bound counts that memory too.

A new operation could supply a path outside this span. A setting signal supplied separately to the detector also evades the unitary-only assumption. In the actual apparatus, Y’s extra issue gives an explicit classical signal. The [second application](README.md) tests the repeatable phase interpretation even without trying to manufacture an isolated input.

Run `python3 -IBS inputs.py` here for the two strips and `python3 -IBS check.py` for H’s comparison.
