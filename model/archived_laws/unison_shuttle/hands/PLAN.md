# Which free turn predicts the recorded signs?

**2a · Hand signs.** Use the twelve [quiet starts](../quiet/sample/manifest.json).
Use every active sign on writes 1 through 22 at homes 0 and
319 after final delivery. Count their matching copies once.
Use the actual slots and signed outcomes, and the two offers'
difference. Reserve all measured hand signs until scoring.
Keep the short window fixed for numerical stability.

Compare nominal Spindle with the Loom turn, no free turn,
half a free turn and an identity link on every exchange.
Also check an extra whole revolution on the fast branch,
at full and half duration. Report conditional log likelihood
differences and the nominal log loss relative to its predicted
mean and standard deviation. A log advantage above
log(12 × 5 / 0.01) challenges that alternative on that history.
Report moved signs separately as a diagnostic.

**2b · Clock interpretation.** One active write uses reference
modular interval π/(6 log 3). A fractional duration is a model
comparison. No measured free interval lies between active writes.
