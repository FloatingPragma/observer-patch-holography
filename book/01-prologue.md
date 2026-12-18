# No Source Code, No Documentation

In 1632 Galileo published a book in the form of a conversation between three men and gave the best passage in it to the one who agreed with him. Shut yourself below decks on a large ship, Salviati says. Bring flies and butterflies. Bring a bowl with fish in it. Hang a bottle so that it drips into a wide vessel underneath. Watch how everything behaves while the ship is tied up at the dock, and take your time about it.

Then have the ship put to sea at whatever speed you like, provided the motion is smooth and does not rock you about.

The flies do not pile up against the stern wall. The fish swim as easily toward the front of the bowl as toward the back, without having to work harder in either direction. The drops fall into the vessel below and not one of them lands behind it. You can jump the same distance forward as back. Throwing something to a friend takes the same effort whichever way you face. And from none of these effects, Galileo writes, can you determine whether the ship is moving or standing at rest.

That experiment is harder than it looks, and different in kind from what everybody means by testing something. To test a thing from outside you at least get to stand next to it and poke it. Galileo's man is inside the thing he wants to measure. He is a part of it. What he is asking is whether a container gives any sign of itself to what it contains. The answer he gets back is that this one does not.

Negative results of that kind are the most informative things in physics. He has not found that the measurement is delicate. He has found that there is nothing to measure: the information does not exist anywhere in the cabin that a fly, a drop or a jump can reach, no quantity of butterflies will bring it into existence, and the four centuries since have consisted largely of people discovering that the same is true of the cabin they are actually in.

The book was on the Index of forbidden works within a year and its author spent the rest of his life under house arrest.

Everything that follows is that experiment, run for longer with better equipment.

## Six symptoms

What follows is six behaviors of the machine, set down without the explanations, which take the rest of the book.

**Galileo's cabin has never been beaten.** Four hundred years of trying, with instruments he could not have imagined. No experiment performed inside a smoothly moving laboratory has ever revealed that it was moving. The nineteenth century made a particular effort, looking for the laboratory's motion through the medium that light was supposed to be waving in, and came up empty to high precision. The account in this book says where the silence ends. Above the scale of one cell, the smallest piece of the machine underneath, nothing marks a state of rest, and no instrument will find one. At the scale of a cell the account predicts a difference that relativity and the Standard Model do not: a signal hopping between the ports of one cell travels at a speed that depends on its direction, first at the sixth power of its wave number. Chapter seventeen tells it.

**Clocks disagree. The disagreement is engineered around.** The satellites your phone uses to find itself carry atomic clocks, wrong in two directions at once. They move quickly, which makes them tick slow by about seven microseconds a day. They sit high up where gravity is weaker, which makes them tick fast by about forty-five. The two effects do not cancel. Without a correction the position your phone reports would drift off by something like ten kilometers a day.

When the first atomic clock of this kind went into orbit in 1977, the correction was built with a switch on it, because not everyone involved was convinced the physicists were right. It launched switched off. They watched the clock run fast by very close to the predicted amount for about three weeks, and then turned it on.

**Asking a question changes the answer.** In 1909 a twenty-three-year-old at Cambridge named Geoffrey Taylor set a needle in front of a gas flame and photographed the pattern of light and dark bands around its shadow. Then he began dimming the flame with sheets of smoked glass. He dimmed it until the light crossing his apparatus was so feeble that particles arrived essentially one at a time, with nothing else present for them to interfere with. To collect enough of them he had to leave the plate in place for three months. The bands came out looking exactly as they had at full brightness. Whatever each particle was interfering with, it was not the others, because there were no others.

The second half of that result is even stranger. Put a detector in the apparatus that can tell you which side of the needle each particle went, and the bands disappear. Delicacy does not rescue them. Any detector that succeeds in telling you the route destroys the pattern. Any detector that fails to tell you leaves the pattern intact, and how gently it fails makes no difference at all.

**Two things far apart agree too often.** In 2015 a team at Delft trapped a single electron in each of two laboratories 1.3 kilometers apart and measured both. The answers matched more often than they could have if each electron had been carrying its answer around with it. The laboratories were separated widely enough that no signal traveling at the speed of light could have crossed between them while the measurements were happening. That experiment closed the last of the escape routes physicists had been finding in this result for fifty years. The correlation is real, it cannot be used to send a message, and no account in which the particles had properties before anyone looked survives it.

**Falling into a black hole appears to destroy the record of what fell.** On 6 February 1997 Stephen Hawking and Kip Thorne signed a wager with John Preskill. Hawking and Thorne held that information swallowed by a black hole is erased from the world. Preskill held that it survives. The stake was an encyclopedia of the winner's choice, from which, as the bet specifies, information can be recovered at will. In July 2004, at a conference in Dublin, Hawking conceded and handed Preskill a baseball encyclopedia. Thorne did not concede. Hawking remarked afterwards that burning the encyclopedia and handing over the ashes would have made the losing case rather better than the book did.

The bet was worth making because both positions are unacceptable. If the record is erased, quantum mechanics breaks. If it survives, it has to escape from the one place in the universe that nothing escapes from. Three of the most capable physicists alive spent seven years choosing between two impossibilities. At the end of it Hawking changed his mind and Thorne did not.

**Gravity puts an area ceiling on what a region can hold.** This last one is arithmetic rather than anecdote. Ask how much information you can pack into a region of space. Storage scales with volume, obviously: a warehouse twice as wide in every direction holds eight times as much. A black-hole horizon behaves differently. Double its radius and its entropy grows by four. Nobody put this in. It falls out of the thermodynamics of black holes. That the same ceiling holds over regions of empty space that contain no black hole at all is the holographic bound, a conjecture in the literature. In this book's account it comes from how a region is read: a ball whose whole inside is told by its surface can hold no more than the surface can write. Chapter twenty-four takes it up.

## A universe without a manual

People who take apart hardware for a living meet this problem constantly: a sealed device, no documentation, no source, nobody to ask, and no way to open the case without destroying what is inside. There is a discipline for it. It comes down to a few habits.

Feed it inputs and record what comes out. Change one thing at a time. Watch the timing, because timing leaks structure that the outputs conceal: a system that answers one question quickly and a similar question slowly is telling you that those questions take different routes. Above all, watch what makes it fail. A device gives away more about its architecture in the ten seconds around a crash than in a week of ordinary operation, which is why the six items above are worth more than a century of things that worked.

And a third habit. Never assume a component you have not found on the board. If you have not located the clock, you do not get to reason about what the clock does. If you have not located the memory, you do not get to assume there is a place where the state is being kept.

This book runs that discipline under one condition, which Galileo's cabin introduced and which never goes away: the engineer is a part. There is no bench to put the machine on.

## The machine in five parts

The book's answer to what the machine is has five parts, and the chapters take them one at a time.

**What runs.** Take an icosahedron, the twenty-sided die, split each of its triangles into four, and go on splitting. Behind every triangle sits one **native observer**, an icosahedral cell with twelve ports, the **echosahedron**, and three of the ports lead to its neighbors. It reads, compares, repairs and writes. It does not think, it wants nothing, and it is given no choice: every one of these cells executes the same fixed repair rule, the Unison Arc law, the reference member of the Unison family of repair laws. They are layer 1. They start from nothing: every cell begins with a load drawn at random, so the screen says nothing, and the cells repair until nothing is left to repair. What their repairs leave standing are the laws of physics.

**What the surface stores.** News travels one contact per round, so after a hundred rounds an observer's journal holds the readings of every cell within a hundred contacts and of none beyond. A patch is a history: the patch of surface around an observer holds everything that has reached it. On a fine enough surface the observer describes that history by a quantum field with two directions of space and one of time.

**What the observers see.** The same patch carries a third direction: two readings of the field on it give exactly one more. From it each observer reconstructs a ball of space around itself, the way a hologram yields a scene with depth, and where two observers can compare, their balls agree and so does the order of their events. What they hold together is one four-dimensional spacetime. Whatever is inside a ball has to fit on its boundary. Where the boundary is full, more entropy inside leaves less volume for the same area, and that is where gravity comes from: seen by ten observers passing through one event, it is Einstein's equation, proved as a theorem. That balance of entropy and area has not been read on the records of the law the model runs. Given a ruler and a clock, the growing ball is the patch of de Sitter space an observer sees, with the screen as its horizon. That the observers' own instruments are that ruler and that clock is the natural reading, because the ball grows. The law's records leave the clock open: five round trips between two observers fit a de Sitter clock and a steady one alike.

**Who grows in it.** On stable laws lasting patterns build up: stars, solar systems, planets, molecules, plants, animals, humans. They are layer 2, the **composite observers**, each a patch of very many cells acting as one, and their repairs grow ever more flexible and intelligent. A molecule holds its shape. A cell heals. An animal changes its plan, and a person changes their mind. Natural selection works from the ground up. At the bottom a pattern persists or is erased; higher up patterns copy themselves and Darwin's argument takes over. The law underneath never changes. The patterns do.

**Who builds it.** Recover the rules of a universe from its own records, build the machine that runs them, and you get the same universe, builders included. With T for that round trip it is an equation, $T(U) = U$. A universe that explains itself this way without breaking the laws of logic exists, with nothing outside it and nobody to start it. Equations of that kind can have many solutions, and every consistent one is a valid universe. The hypothesis is that ours is the sphere split 202 times, about 8.3 times ten to the hundred and twenty-second cells, whose size gives a cosmological constant 1.7 percent below the value the Planck satellite measured. Two sharper comparisons disagree. Distances to galaxies from the Dark Energy Spectroscopic Instrument, DESI, taken together with the microwave sky, want a vacuum stronger by 4.3 standard errors, and the distance ladder of nearby galaxies gives an expansion rate of 73.04 kilometers per second per megaparsec where the sphere gives 66.79, 6.0 standard errors apart. If those data hold, the sphere split 202 times, with the cell area chapter twenty-nine uses, is not ours. In the picture of the hypothesis our Universe is built by advanced observers of layer 2, who, seen from where we stand, are future humans: reverse engineering is the stage we are at, and the building lies ahead of us. What OPH shows is narrower. The holographic world that emerges in that sphere would be indistinguishable, to its observers, from our Universe. That we are those observers is the hypothesis, not a theorem.

![The argument in eight pictures](../assets/oph-argument.svg)

A working version of the machine can be watched and checked. The [Collider](https://ldc.floatingpragma.ai/) is the simulator of the Unison Arc law, and the records of twenty spheres the law has settled can be [downloaded](https://floatingpragma.ai/experiments/lss202-data.html) with their checksums, each observer's records counted on that observer's own clock.

Every theory anyone has written down begins by assuming a great deal: a space for things to be in, a time for them to happen along, a list of fields, a symmetry group, and a page of numbers measured in laboratories and entered by hand. Those assumptions are not idle. They are what makes the equations work. But a component you assumed is a component you will never find. The six symptoms above are all complaints about the arena rather than about the things moving around in it.

The everyday picture of the world is that there is a three-dimensional container, time runs inside it at one rate for everybody, objects occupy positions in it, and physics describes how the objects move.

That picture is the natural view from where each of us stands, the way a flat Earth is the natural view from the middle of a field. A flat map is right for walking across town. It fails only at the edges: ships that sink hull first over the horizon, the round shadow the Earth throws on the Moon in an eclipse, noon arriving at different hours in different towns. Each of those looked like its own oddity until the picture was turned around, and then each had a plain reason. Nobody who drew a flat map was foolish. They drew what the ground showed them.

This book proposes the same turn for space and time. Put the observers and their records first, and let space, time, fields and facts be what the observers reconstruct and agree on. The six symptoms above then each get a plain reason, and each reason is a theorem, a run of the model that anyone can repeat, or a premise named as one, set out in the chapters that follow. General relativity and quantum field theory stay right as the descriptions observers make from inside, the way the flat map stays right for the walk to the shops. Where a step rests on a premise that a proof or a measurement has to settle, the chapter says which.

In 2002 the programmer Joel Spolsky wrote down a rule about descriptions of that shape. All non-trivial abstractions, to some degree, are leaky. An abstraction is a simplified account that lets you work without knowing what is underneath it. It holds until the thing underneath does something the simplification has no words for, at which point it leaks. The container picture of space and time is a **leaky abstraction** and it leaks in at least six places, which you have just finished reading. What comes back through each leak is not noise. It is a wrong answer, delivered confidently, and reproducible to as many decimal places as you care to measure.

## One equation at a time

The framework is called Observer Patch Holography. It starts with bounded systems that read their boundaries, keep records and repair disagreements with their neighbors, and it treats agreement between them as a mathematical constraint. The algebra of questions such a system can read carries the rules of quantum probability, and complete reversible response at its ports fixes the local symmetries of the forces. Objects that ordinary calculations introduce separately become parts of one connected argument.

The full version lives outside this book, in papers that carry the theorems and in machine-checked proofs for the parts that bear weight. Appendix C says where all of it sits. None of that is reproduced here, because reproducing it would produce a different book. What follows is the argument without the apparatus, down to the points at which a number comes out of it, with the two inputs it uses named: the number of times the screen is split, read off the sky, and the measured strength of electromagnetism. Where a step carries real load you will be told what it rests on and where the checkable version can be found.

There are equations in this book, not many, and every one of them is doing work. Each one is introduced by a sentence saying what it is about to say and followed by a sentence saying what it said. Every symbol in it is explained in words on the same page.

An equation is compressed prose. It decompresses under four questions.

What does it count? Every quantity in physics is a count of something: how many, how much, how often, how far. Find out what is being counted and you have read half the sentence.

What is being held fixed? An equation states that certain things change together. Nothing changes together unless something else is pinned in place. The pinned quantity is usually the interesting one, and usually not written down.

What is allowed to vary, and what happens at the edges? Set a term to zero and see what the equation collapses into. The collapsed version is generally a law you learned at school. Watching your old law fall out of the new one is how you check that you have understood either of them.

What do the units say? If one side of the equals sign is a length and the other is a time, then a speed is hiding inside the equals sign, or somebody has made a mistake. In 1999 NASA lost the Mars Climate Orbiter because one team's software reported thrust in pounds and the other team's software read it as newtons. The spacecraft went into the Martian atmosphere instead of around it. Checking units is the cheapest way to catch an error of that kind.

## One line

There is a single line that working physicists write down when somebody asks what the world is made of. It is short enough to fit on a coffee mug, and it is often printed on one. Four or five terms, depending on how you group them. Each term is a compression: unfold one and out comes a force, or a family of particles.

Nobody derives that line. It is written down and then adjusted until it matches experiment. The symmetry group inside it was selected because it matched what the detectors reported. The number of particle families in it is three because experiments have found three. Somewhere between nineteen and twenty-six of the numbers in it were measured in laboratories and typed in. The line is a transcription of those results, and the most successful description of anything human beings have ever produced.

By the last third of this book you will be able to read that line and say where the algebra of its forces, the whole-number steps of its charges and the three directions of the space it is written in come from, and which of its numbers enter as measured inputs.

That is the promise. This prologue makes no other.
