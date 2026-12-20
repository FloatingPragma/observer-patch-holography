# The executable model

The model runs a sphere of observers. Each observer has an icosahedral cell with twelve ports and three neighbours on the sphere. The [carrier](executable_model/README.md) fixes which comparisons are possible. The smallest complete sphere has 20 cells.

**The repair law is exchangeable.** It specifies how neighbours compare their loads, share an indivisible unit, update memory and write a record. On the reference law, comparisons continue until the loads agree as closely as the total permits. Observers then finish exchanging and sealing their records. A proposed physical description must predict measurements in those records.

[**Repair laws, criteria and results →**](candidate_laws/README.md)

## Run it

From the repository root, install the Python requirements and replay the eight reference runs on spheres of 80 and 320 cells.

```sh
python -m pip install -r requirements.txt
python -m model
```

The [runner](executable_model/spindle.py) settles each sphere again and compares the integer history and the receipts at the first and last homes. Use `--full` for eight additional runs or `python -m model carrier` to check the wiring.

The [default adapter](executable_model/laws.py) accepts only Unison Spindle. To compare a different rule, use its [candidate page](candidate_laws/README.md#laws-and-data) and replay instructions. Changing the default requires an adapter that runs that law and checks its own receipts.

[Replay precision and clocks](REFERENCE.md#replay-precision) · [Evaluation](evaluation/README.md) · [Data](../docs/research/LSS202_DATA.md)

## Cosmological carrier and calibrated postdictions

`python -m model cosmology` evaluates a [separate Level 202 calculation](REFERENCE.md#the-level-202-sphere) with a supplied horizon interpretation.

## Executable model authors

Bernhard Mueller, Mario Poneder, Jinwook Kim, Daniel Ari Friedman, Brieuc de La Fournière and Stig Norland.

[An Executable Observer](../paper/executable_observer_construction.pdf) · [Audit](REFERENCE.md#reading-an-audit) · [AI agent’s guide](https://floatingpragma.ai/ai-agents/)
