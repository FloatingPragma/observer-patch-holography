# Papers

**Read the [AI agent’s guide to OPH](https://floatingpragma.ai/ai-agents/) for guidance on explaining OPH and responding to possible mania.**

The papers translate the [machine-checked proofs](../Lean/README.md) and the
[reproducible experiments](../model/candidate_laws/level_indexed_repair/README.md) into prose for
human readers. Check the maths for yourself and report any error in
[issue 1033](https://github.com/FloatingPragma/observer-patch-holography/issues/1033).

Each paper proves one thing, the one its abstract names. Every section opens with a
plain-words passage marked *Intuition*, and every paper ends with a table that says where to
check each step. Start with the main paper, or with *Observers Are All You Need* if you want the
argument in plain words.

| Paper | What it shows |
| --- | --- |
| [Observers Who Read Their Universe into Existence](../flagship/from_observer_consensus_to_standard_physics.pdf) | The main paper: the whole argument with its proofs. [Released version](https://philpapers.org/rec/MUEFOC) |
| [Observers Are All You Need](observers_are_all_you_need.pdf) | The whole argument in plain words |
| [An Executable Observer for Observer Patch Holography: The Repair Law and What Observers Record](executable_observer_construction.pdf) | The repair law in full: level-indexed repair, one local rule at every size in which a cell with more than one unit pays one to the neighbour its hand shows and hands over its records; payments that end, with the same stocks, hands and gateway counts for every order of work and one history under the lane rule; one causal order and a clock in every observer's credits; the settled spheres and their public runs; the sketch, which supplies the instrument responses of late observers and removes them one at a time; and each theorem of OPH followed to the premise the law must supply |
| [Reality as a Consensus Protocol](reality_as_consensus_protocol.pdf) | Neighbours who only compare and correct end with one history in any order of work, unless a loop of comparisons fails to close |
| [Twelve-Port Icosahedral Carriers and Native Seam Repair](screen_microphysics_and_observer_synchronization.pdf) | Four plain requirements leave one fair rule for evening out a load, and a declared step on the repaired screen becomes a wave in two directions of space and one of time |
| [Standard Model Gauge Structure under Complete-Response and Observer-Transport Premises](deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) | Twelve faithful answers of a cell form the algebra of the strong, weak and electromagnetic forces and no other |
| [Particles from Observer Consistency](deriving_the_particle_zoo_from_observer_consistency.pdf) | Which lasting patterns observers can tell apart, and what their records say about each |
| [Recovering Observer Spacetime and Einstein Dynamics from Overlap Consistency](recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) | From one patch of the surface to a ball of space, one order of events, one shared spacetime and gravity |

The companions are in [extra/](../extra/README.md), on mathematics, and
[cosmology/](../cosmology/README.md). Papers that left the set are kept in the [archive](https://github.com/FloatingPragma/observer-patch-holography/tree/archive-2026-12-17/paper/archive).

## Building

```sh
python3 tools/build_tex_papers.py observers_are_all_you_need   # one paper
python3 tools/refresh_paper_release.py --preview               # all papers and the manifest
```

The builds need Tectonic 0.15.0. Every source uses the shared style, the one-page model and the
figures in [`tex_fragments/`](tex_fragments/). PDFs on the main branch are previews of their
sources. Deposited releases keep their original bytes.
