# OpenWave Row 1 · Charge quantization

**Prepared submission draft · HOLD for filing.** The Level 202 replay and the finite proof establish that the tested Reciprocal Seam release carries one whole charge. The draft is ready to read and replay. Full-credit filing requires a confirmatory run and a decision by the owner on the exact proposed candidate revision. [Draft submission](PR.md) · [Review checklist](CHECKLIST.md) · [Candidate pin](PIN.md)

## What is a prospectively registered run?

Publish the test plan **before measuring a new case**. Write down which version of the law will run, how to pick an unused source, what the observers will measure, which controls will run, and exactly what will count as a pass or a failure. Record the plan and its input checksums in Git and register the OpenWave task before running it. Then run the agreed test and keep every outcome. [Proposed test plan](TASK_DRAFT.md) · [Project filing rules, Gate G1](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#9-filing-gates)

For Row 1, the plan picks a qualifying release from a fresh Level 202 seed or an independently held-out slice. The observers should measure one whole charge at the departure stop, then at the arrival stop, using two differently shaped boundaries at each. Two simultaneous sharp half charges on a balanced native release would fail the test. The controls check whether the meters can actually distinguish that outcome. This would test the comparison on a source selected without knowing its measurements in advance. The recorded Level 202 case is already known. Its replay verifies the original result and the Lean proof establishes the conditional finite implication.

## Reproduce the evidence

From this directory:

```sh
LC_ALL=C shasum -a 256 -c SHA256SUMS
python3 -I -B headline.py
```

The offline check recomputes the boundary sums and changed-interaction comparison from the compact [receipts](data/). The [method note](METHOD_NOTE.md#replay) gives the full electric replay, archive authentication and Lean commands. [Beginner explanation on the Atlas](https://floatingpragma.ai/experiments/reciprocal-seam-row-1.html)
