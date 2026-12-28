# The executable model

**Before searching for a law, study the [OPH foundations](../docs/BASIS.md#the-three-premises), the [synthesis paper and its proof map](../flagship/from_observer_consensus_to_standard_physics.tex#L2395) and the [Lean theorem statements](../Lean/README.md#what-a-law-has-to-establish).** Start with what named observers can measure, compare and record as shared facts. Explain how one primitive repair realizes A1–A3 and which theorem turns its readings into a new prediction. Use the [one requirements list](candidate_laws/REQUIREMENTS.md) to work back from each prediction to the paper argument and the exact Lean inputs. Look for the smallest repair that supplies the missing inputs together before running an experiment.

The model runs a sphere of observers. Each observer has an icosahedral cell with twelve ports and three neighbours on the sphere. The [carrier](executable_model/README.md) fixes which comparisons are possible. The smallest complete sphere has 20 cells.

**Level-indexed repair is the official OPH reference law.** A cell with more than one unit pays one to the neighbour its hand shows and hands over its records. The payer and receiver can identify the same payment in their own books. A proposed physical description must predict measurements they can compare. [Runnable law](candidate_laws/level_indexed_repair/README.md) · [OpenWave scorecard](candidate_laws/level_indexed_repair/SCORECARD.md#openwave-standing) · [Settled spheres and data](https://floatingpragma.ai/experiments/) · [Proofs and supplied premises](../paper/executable_observer_construction.pdf)

**The [common scorecard](candidate_laws/SCORECARD.md) requires one law to derive quantum measurement, gauge symmetry, quantum fields on a relativistic 3+1D geometry and Einstein gravity.** On the repair law the odds of a click enter through a supplied ensemble, and the twelve-port response is an installed instrument. To establish the probability rule and the update, derive them from the delivered repair records on a settled sphere. Use those same records to establish the premises of the field, geometry and gravity theorems on that law. [Executable-model paper](../paper/executable_observer_construction.pdf)

[**Repair laws, criteria and results →**](candidate_laws/README.md)

## Run it

From the repository root, with Python 3.10 or later and a C11 compiler, settle the smallest complete sphere under level-indexed repair and read Ada’s journal.

```sh
python -m pip install -r requirements.txt
python -m model
python -m model.candidate_laws.level_indexed_repair --level 0 --placement 12 --journal Ada
```

`python -m model` checks the [Level 0 and Level 1 records](candidate_laws/level_indexed_repair/fixtures/README.md) against the released histories. Add `--all` to check all eleven ordinary runs. Repeat the journal command with `--journal Bea` to compare the other observer’s entries. Use `python -m model carrier` to check the wiring.

Use `python -m model janus` to replay the four stored [Janus](candidate_laws/janus/README.md) runs. The [Janus replay](candidate_laws/janus/replay.py) settles the 20- and 80-home spheres under three orders of ready work and compares every book, clock and received seal.

## Try a different law

```sh
python -m model run --list
python -m model run janus --level 0 --seed 321 --observer 6
python -m model run model/executable_model/example.py
```

[Copy the example and change its rule](executable_model/RUN.md). The experiment command returns the selected observer’s records as JSON. It assigns no score.

[Replay precision and clocks](REFERENCE.md#replay-precision) · [Reference records](candidate_laws/level_indexed_repair/fixtures/release.json) · [Janus records](candidate_laws/janus/records/results.json)

## Cosmological carrier and calibrated postdictions

`python -m model cosmology` evaluates a [separate Level 202 calculation](REFERENCE.md#the-level-202-sphere) with a supplied horizon interpretation.

## Executable model authors

Bernhard Mueller, Mario Poneder, Jinwook Kim, Daniel Ari Friedman, Brieuc de La Fournière and Stig Norland.

[An Executable Observer](../paper/executable_observer_construction.pdf) · [Audit](REFERENCE.md#reading-an-audit) · [AI agent’s guide](https://floatingpragma.ai/ai-agents/)
