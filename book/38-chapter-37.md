# 37. Why Does Anything Try to Persist?

The rabbits came from the market and their urine was wrong.

Claude Bernard tells the story in a book he published in 1865, and the detail he leads with is the one that was sitting in front of him: the urine in the tray was clear, and it was acid. Rabbits eat grass. A grass eater's urine is cloudy and alkaline, and it had been cloudy and alkaline in every rabbit that had ever come through the laboratory. These animals were producing the urine of a cat.

He guessed they had not been fed for some time. He gave them grass, and within hours the urine went cloudy and alkaline. He took the grass away. It turned clear and acid again. Then he fed rabbits cold boiled beef, which a rabbit will eat if there is nothing else on offer, and for as long as the beef kept arriving the urine stayed clear and acid, exactly as it had while the animals were starving.

Fasting and a meat diet produce the same rabbit. A rabbit that has stopped eating is a carnivore. The meat it is eating is the rabbit.

The urine is the smallest part of this. What the fasting animal was defending is the composition of the fluid its cells sit in: the sugar in it, the salt, the water, the acid, the heat. Cut the supply from outside and those quantities hold. They hold because the liver dismantles the animal in order to hold them. Bernard proved that the liver manufactures sugar rather than merely storing it by washing a freshly removed dog's liver until no sugar could be found in it, leaving it overnight, and finding it full of sugar in the morning. That was 1855. He had pure glycogen out of liver tissue by 1857.

Repair happens by itself. Two readings disagree, an observer works out a move and commits it, the disagreement drops, and nothing anywhere wants anything: chapter six ran one net from all two thousand and forty-eight of its starting states to a standstill on exactly that, and no observer in any of those runs was trying to get anywhere. A rabbit interrupts that pattern. It holds a set of numbers fixed at its own expense and goes on holding them until it has nothing left to spend. Why does anything do that, what exactly is it spending, and what does the spending buy that nothing else buys?

## The internal environment

Bernard had a name for that fluid. He had been using it since 1854 and he set it out in the 1865 book, *Introduction to the Study of Experimental Medicine*: the internal environment, the *milieu intérieur*. His claim about it was blunt. A complex animal does not live in the air or the sea. It lives inside a fluid it manufactures and defends. The liberty of a warm-blooded animal to walk out into weather that would kill a fish is bought entirely by how tightly that fluid is held.

In lectures published in 1878, the year he died, he compressed the program into one line: the constancy of the internal environment is the condition of a free and independent life. A creature whose insides track its outsides is at the mercy of its outsides. Every degree of independence from the weather is paid for by an equal amount of work done indoors. Bernard's rabbits were buying independence from having eaten. The currency was their own tissue.

The explanation available at the time was a vital principle: living matter has a property, dead matter lacks it, and the property is why the numbers hold. Bernard spent a career refusing that. His position was that the constancy is produced by machinery, that a physiologist's job is to find the machinery, and that the machinery obeys the same determinism as a furnace or a barometer.

The word everybody uses arrived sixty-one years after the book. In May 1926 a volume was published in Paris for Charles Richet's jubilee, edited by A. Pettit, in an edition of five hundred copies. Walter Cannon, professor of physiology at Harvard, contributed a paper to it called "Physiological regulation of normal states: some tentative postulates concerning biological homeostatics." In that paper he gave the steady states of the body's fluid matrix the name **homeostasis**.

Cannon had come to the subject by watching the thing fail. He went to France with Base Hospital No. 5, a unit of Harvard clinicians, moved forward to a casualty clearing station run by the British, and spent the war on wound shock: men whose blood pressure fell and kept falling, whose blood turned acid, and who died with their injuries dressed and their wounds clean. He carried on the work in William Bayliss's laboratory in London and at the American laboratory in Dijon, and published *Traumatic Shock* in 1923. The list of quantities he assembled afterward as the ones a body holds steady, temperature and water and salt and sugar and oxygen and blood calcium, is a list of the readings he had watched go.

Cannon explained the choice six years later in *The Wisdom of the Body*. Equilibrium was taken: it had acquired an exact meaning for simple physico-chemical states in closed systems where known forces balance, and the coordinated business of brain and nerves and heart and lungs and kidneys holding a mammal's blood where it belongs is a different kind of thing. "The word does not imply something set and immobile, a stagnation," he wrote. It means a condition that varies and comes out roughly constant anyway.

## A symmetry with a payer

Chapter five settled what a symmetry is: a change that leaves a named invariant alone, which makes it the claim that part of your description was never physical.

Homeostasis has that exact shape. The shape is easy to fill in. Name the invariant: the concentration of sugar in the rabbit's internal fluid. Name the change: everything that happens to a rabbit across a day, being fed, not being fed, running, sitting in a cold room. The reading comes out the same, and it goes on coming out the same while the animal producing it is being eaten to produce it.

The symmetries of the earlier chapters arrive free of charge. The laws not caring where you stand costs nobody anything: move the apparatus a meter to the left and the same numbers come out. Move a rabbit from fed to fasting and the same number comes out because a liver was taken apart to produce it.

So there are two ways for a reading to be invariant, two different physical situations under one word. In the first, the invariance is a property of the world's laws. The observer has nothing to do with it. In the second, the invariance is manufactured by a bounded observer out of its own capacity, continuously, for as long as it can afford the outlay. What the vital principle was tracking is the outlay.

The outlay has to continue while the surrounding conditions keep changing. Neighbors update shared boundaries, and a living pattern has to answer every update, at a rate set by its own clock. Bernard's rabbits paid in liver, and a calorimeter around the cage reads what they paid as heat.

Chapter thirty-five put the two kinds in order. The free invariances are the first round of selection, on layer 1, what one static rule cannot erase: the conserved totals, whatever leftover those totals force, the records every comparison confirms. Nothing pays for them. They last because no repair can take them away. The paid invariances belong to the second round, on layer 2. A rabbit is a composite observer that stays selected by spending, out of a capacity of its own, what nothing in the first round ever had to spend.

## A patch is an observer

That sentence leans on the word observer. A rabbit is no cell of the screen. On this book's account it is a patch of a very great number of them, and the native observers in that patch have no choice, no goal and no budget. Each runs the fixed rule on its own seams, and nothing in a cell is trying to keep a rabbit alive. So what entitles a patch of them to be called an observer, with a history of its own?

A theorem does, and it is short. Take journals that pass on their news at every round, as the sketch of the repair law does, and pool the journals of every cell in a patch into one journal. After k rounds the pooled journal holds exactly the cells within k contacts of some cell of the patch, each with its own first reading: the ball of contacts around the patch. A round counts exchanges of news and is no elapsed time. In each round it keeps its entries and adds what the neighbors of the patch held one round before, which is the rule of a single journal. Two patches give the same reading for every cell they both hold, after any numbers of rounds. And the union of two patches is a patch, whose pooled journal is the union of the two. All four parts are proved and [checked in Lean](https://github.com/FloatingPragma/observer-patch-holography/blob/main/Lean/Geometry/PatchObserver.lean).

Picture a group of scribes who keep one common notebook. Each of them hears from one door further away every round, so the common notebook does too, and it covers everything within that many doors of the group. Every note is a copy of what its source first wrote, so two groups that both know a cell have the same note about it. Put two groups together and their notebooks add up. Seen from outside, the group keeps its history the way a single scribe does, from a wider starting point.

So a star, a bacterium or a person, taken as a patch of very many cells, keeps a history by the same rule as one cell, and agrees with every other patch about everything both have recorded. That is what makes the observers of layer 2 observers. The theorem gives the patch a history and gives it nothing else. Whatever a rabbit does with its history, the holding and the spending and the choosing, is a fact about how that patch is organized, and the rest of this chapter is about the organization.

## What a living thing is

A rabbit has to keep the temperature of its body, the chemistry of its blood and a great deal else within limits. Everybody outside sees only part of this work. Chapter eleven made the same distinction between shared records and what a particular observer holds privately. The term fiber described the set of arrangements consistent with the readings everyone can check. One way to ask what keeps an organism viable is to ask whether what it presents to its surroundings can be supported by some arrangement inside it.

A bounded observer persists when the reading on its seams keeps having a consistent extension. At every point along its own record time there is a world that carries what it publishes. It is spending to keep that true.

Bounded homeostatic persistence is the criterion for a living pattern: maintenance under disturbance, paid for out of a finite budget.

Chapter five's invariants survived something done to a system from outside: a rotation, a shift, a relabeling. This one survives the system's own running. A rabbit is whatever a rabbit's metabolism leaves alone while it takes everything else apart.

The rabbit makes the point about fibers by itself. Across a week without food almost everything about its interior changes: the liver empties, the fat goes, the mass falls by a fraction anybody can measure on a kitchen scale. What it publishes holds. The animal is traveling an enormous distance inside the set of states that produce one reading. The traveling is what the reading costs.

Stone persists too. Nothing inside a stone is spending to make that happen. Leave a stone alone and its readings sit where they sit. Leave a rabbit alone for a week and its readings walk off, because holding them where Bernard found them was work, and the work stopped. When the entries on an observer's seams stop having any consistent extension, the fiber is empty, and repair does what repair does: the surrounding patches redistribute until the record closes again, with the boundary of the thing that was doing the spending drawn somewhere else. Every atom is where it was a minute earlier. The reading is what stopped.

## Two budgets, and what a policy is

Chapter nine found two kinds of repair and separated them by who pays. In the first, an observer rewrites its own patch so that its reading matches what the seam says: the capacity spent is the observer's own, nothing outside the patch changes, and the boundary record comes out of the transaction saying what it said going in. In the second, the boundary record itself is rewritten so that both sides read something new, and the capacity spent sits on the overlap, owned by neither observer alone.

A living thing, a composite observer of layer 2, chooses between those two at every event, out of a finite budget. The rule it chooses by is its **policy**, and running a policy is the whole of behavior. There is nothing else in the word. An organism, a firm, a thermostat and a bacterium each run one: how much to spend bringing themselves into line with what the world reports, and how much to spend on changing what the world reports.

In 1972 Howard Berg and Douglas Brown built a microscope that chased bacteria. Rather than hold the field of view fixed and watch a cell swim out of it, the instrument moved to keep one *Escherichia coli* centered and recorded how far it had to move, which gave them the three-dimensional track of a single cell. The results went into *Nature* that year, volume 239, pages 500 to 504.

A cell swims in nearly straight lines, which they called runs, interrupted by brief episodes of jittering in place, which they called twiddles, after which it sets off in a direction unrelated to the one it came in on. In plain water that is a random walk. Put a gradient of something edible across the chamber and exactly one thing changes: a run that happens to be pointed up the gradient goes on longer. Runs pointed the wrong way come out at ordinary length. The cell has no steering at all. It has a brake. It declines to apply the brake while things are improving.

A bacterium cannot read a gradient across its own body, because the difference in concentration between its two ends is far below the noise of molecules arriving at random. Robert Macnab and Daniel Koshland showed what it does instead, in the *Proceedings of the National Academy of Sciences* in September 1972. They built an apparatus that mixed a cell suspension abruptly out of one uniform concentration into another, so that the population experienced a change in time with no gradient in space anywhere in the vessel. The cells responded anyway. A sudden drop set them tumbling, a sudden rise sent them swimming smoothly, and what the bacterium is reading is therefore its own record: what the seam says against what the seam was saying a moment ago.

Both budgets are open to that cell, and it uses both. It can retune its own detectors, and it does: after a step up in attractant, the receptors are chemically modified until the same concentration stops counting as news and the tumbling rate comes back to where it started. That is capacity spent inside the boundary. The sugar in the chamber is precisely where it was. Or it can swim, which puts its boundary against a different piece of the world, so that the entry on that boundary comes out different because the boundary is elsewhere.

Swimming is expensive in the only currency the cell has. The flagellar motor is turned by ions falling across the membrane, and that gradient is the same one the cell draws on to build everything else it builds, so a run is charged to the account that would otherwise have bought the next protein.

A company faces the identical pair. It can work on the product, which is capacity spent inside the boundary and leaves what the market says untouched on the day. Or it can buy entries in the shared account that customers, competitors and regulators all read from, which is what an advertising campaign is. Both are expensive and both are ordinary, and the two come out of different accounts: a firm that does more of the first does not thereby obtain any of the second.

A bacterium declining to tumble and a company buying billboards are the same move at different scales under different budgets.

## Four states

Strip the arrangement to the smallest thing on which the two budgets can be told apart at all.

Take an observer with two registers, each holding one bit. One of them sits on the overlap: it is the shared record, the entry a neighbor can read. The other is private. What it holds is a flag, set when the observer's own state fails to match what the shared record says and clear when it matches. Four states in total, of which two are consistent, being the two values of the shared record with the flag clear.

Two moves exist. The private move clears the flag and touches the shared record not at all, which is self-repair in its smallest possible form: the observer bringing itself into line with what the seam says. The network move writes the shared record, so that what both sides read comes out different.

A rule for picking moves, step after step, possibly at random, is a scheduler. Constrain it three ways, all of them constraints of the kind a local repair carries anyway: it never increases the mismatch, it writes at most one register per step, and it spends at most one unit of capacity per step. Two sub-families inside that class do different things. A self-update-only scheduler never writes the shared register. A network-update-only scheduler never writes the private one.

Start in a consistent state, with the shared record holding one of its two values. Ask for the other one: the state in which the shared record holds the opposite value and the flag is clear.

Three facts hold about that target, on a system with four states in it.

A self-update-only scheduler never arrives. The failure has nothing to do with budget or patience. From every consistent start, over any number of steps, for every member of that sub-family, the probability of arrival is zero.

An explicit network-update-only scheduler arrives with probability one.

The third fact prices the other two. Any scheduler in the class, whatever its rule, that has a positive probability of arriving writes the shared register somewhere along the way. A positive chance of getting there costs at least one shared write. There is no arrangement of the private budget that supplies it.

The reason for the first of the three is one line. It is chapter five's word doing the work. A private move leaves the shared register alone. Compose any number of moves that each leave a quantity alone and the quantity is left alone, so the value of the shared register is an invariant of the whole self-update-only sub-family, and every state that sub-family can reach carries the value it started with. The size of the budget never appears in that argument, which is why enlarging the budget does nothing to the conclusion. The private register can be cleared, set, cleared again and read any number of times, and the neighbor reading the seam sees the entry it saw at the beginning.

The two budgets do not buy the same things. The demonstration fits on four states, which matters more than a large example would, because a system with four states has nowhere for an inefficiency to hide. The gap between the budgets is not a shortfall in the private one that a larger private budget would cover. There is a class of outcome that self-repair does not reach at any size. The only thing that reaches it is expenditure on the record two observers hold jointly.

Every living thing that persists by spending therefore runs into that class. Bernard's rabbit can convert its own body into blood sugar for days and hold the internal environment at the value he measured, and the entry on the seam between the rabbit and the room, which is that there is nothing in the room to eat, comes through unaltered. A bacterium that has finished retuning its receptors reads zero mismatch while sitting in a patch of water with no food in it. Perfect internal adjustment and starvation are compatible states. A policy that spends only on the first arrives reliably at the second.

The company gets the same result with the accounts written out. A firm can spend a decade making its product better and arrive at a market that has heard nothing about it, because what the market holds is an entry the firm never wrote to, and that entry carries the value it carried before. Which is why the workshop and the billboard both exist, and why every firm has to decide how to divide its budget between them.

## The entry is one entry

An entry on a seam is one entry. It is read by both patches, owned by neither, and holds a single value at a time.

Two observers spending on the same entry are spending against each other. Whatever stands written there when the spending stops is what both of them have to live with. Each brings a finite budget to the argument. A bacterium in a gradient is in that position with respect to every other bacterium in the same drop of water, which is why the gradient it is climbing is partly a record of what the others have taken out of it.

That is a competition, and it is settled by which pattern goes on having a consistent extension afterward. Under it lies a floor with no competition in it, older than anything with a flagellum. On layer 1 nothing spends and nothing has offspring: the native observers run one fixed rule, and what lasts there is what repair cannot remove. Spending, policies and the contest over a shared entry begin with the patterns of layer 2, on the laws that floor left standing.