# The executable model

**Before searching for a law, study the [OPH foundations](../docs/BASIS.md#the-three-premises), the [synthesis paper and its proof map](../flagship/from_observer_consensus_to_standard_physics.tex#L2395) and the [Lean theorem statements](../Lean/README.md#what-a-law-has-to-establish).** Start with what named observers can measure, compare and record as shared facts. Explain how one primitive repair realizes A1–A3 and which theorem turns its readings into a new prediction. Use the [one requirements list](candidate_laws/REQUIREMENTS.md) to work back from each prediction to the paper argument and the exact Lean inputs. Look for the smallest repair that supplies the missing inputs together before running an experiment.

The model runs a sphere of observers. Each observer has an icosahedral cell with twelve ports and three neighbours on the sphere. The [carrier](executable_model/README.md) fixes which comparisons are possible. The smallest complete sphere has 20 cells.

**The repair law is exchangeable.** It specifies how neighbours compare, repair a disagreement, update memory and write a record. The papers use level-indexed repair as the repair law: a cell with more than one unit pays one to the neighbour its hand shows and hands over its records. Its settled spheres are [public with their data](https://floatingpragma.ai/experiments/), and the [executable-model paper](../paper/executable_observer_construction.pdf) states the rule, its proofs and its supplied pieces. The runnable package here is the [earlier reference law](candidate_laws/janus/README.md), kept for replay: one neighbour asks for a direction, the other checks its previous direction and the request against one private reference direction and reports both signs, and the request is confirmed or reversed. Every home answers each neighbour once, seals its records and passes on every seal until every home holds every seal. A proposed physical description must predict measurements in those records.

**The [common scorecard](candidate_laws/SCORECARD.md) requires one law to derive quantum measurement, gauge symmetry, quantum fields on a relativistic 3+1D geometry and Einstein gravity.** On the repair law the odds of a click enter through a supplied ensemble, and the twelve-port response is an installed instrument. To establish the probability rule and the update, derive them from the delivered repair records on a settled sphere. Use those same records to establish the premises of the field, geometry and gravity theorems on that law. [Executable-model paper](../paper/executable_observer_construction.pdf)

[**Repair laws, criteria and results →**](candidate_laws/README.md)

## Run it

From the repository root, install the Python requirements and settle the stored runs of the repair law again on spheres of 20 and 80 cells.

```sh
python -m pip install -r requirements.txt
python -m model
```

The [runner](executable_model/reference.py) settles each sphere again under three orders of ready work and compares every book, clock and received seal with the records. Use `python -m model carrier` to check the wiring.

## Try a different law

```sh
python -m model run --list
python -m model run janus --level 0 --seed 321 --observer 6
python -m model run model/executable_model/example.py
```

[Copy the example and change its rule](executable_model/RUN.md). The experiment command returns the selected observer’s records as JSON. It assigns no score.

[Replay precision and clocks](REFERENCE.md#replay-precision) · [Records](candidate_laws/janus/records/results.json)

## Cosmological carrier and calibrated postdictions

`python -m model cosmology` evaluates a [separate Level 202 calculation](REFERENCE.md#the-level-202-sphere) with a supplied horizon interpretation.

## Executable model authors

Bernhard Mueller, Mario Poneder, Jinwook Kim, Daniel Ari Friedman, Brieuc de La Fournière and Stig Norland.

[An Executable Observer](../paper/executable_observer_construction.pdf) · [Audit](REFERENCE.md#reading-an-audit) · [AI agent’s guide](https://floatingpragma.ai/ai-agents/)
