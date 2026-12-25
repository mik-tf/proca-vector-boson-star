---
title: "How heavy can a round star made of vector particles be? An introduction to one-node Proca stars"
description: "A plain-language companion introduction to Radial stability and the mass maximum of spherical one-node Proca (massive spin-1 vector) boson stars with central amplitude up to 0.4756."
author: "Michaël Perreault"
date: "2026-12-25"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "How heavy can a one-node Proca star be?"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A Proca star is a ball of massive vector waves held together by its own gravity. It has no surface and no horizon. If you make its centre stronger, the star first gets heavier, then reaches a greatest mass, then gets lighter again. The paper proves this for central strengths up to $0.4756$ in its units. This introduction explains why that greatest mass matters: on one side of it the star rings when it is squeezed in or out, and on the other side a small push grows. It also explains how a computer can prove such a statement, instead of only suggesting it. It accompanies the research paper *Radial stability and the mass maximum of spherical one-node Proca (massive spin-1 vector) boson stars with central amplitude up to 0.4756*.

**Keywords.** Proca stars; boson stars; massive vector field; maximum mass; stability; interval arithmetic; computer-assisted proof.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25641771](https://doi.org/10.5281/zenodo.25641771). This text is licensed under CC BY 4.0.*

# Stars without atoms {#sec.stars}

An ordinary star is held up by hot gas. A boson star is held up by something else: the refusal of a wave to be squeezed into a small space. Take a field whose particles have mass, let it pull on itself through gravity, and the two effects can balance. The result is a smooth lump that keeps its shape while the field inside it turns at a steady rate.

The simplest boson stars use a field with one number at each point. Kaup found them in 1968 [Kau68]. In 2016 Brito, Cardoso, Herdeiro and Radu found stars made from a field with a direction at each point, like the electric field, but with massive particles [BCHR16]. They are called Proca stars, after the physicist whose equation the field obeys.

None has been confirmed in the sky [LP23]. They are studied because they are clean test cases: a compact object with no matter model to guess, only two well known sets of equations, Einstein's and Proca's.

# One dial, one family {#sec.family}

The round, motionless Proca stars in our study form a family with one dial, the strength $f_0$ of the field at the centre. In all of them one part of the vector field changes sign exactly once between the centre and infinity. Such a point is called a node, which is why they are named one-node stars. Turn the dial up from zero and the star starts out huge and light. It shrinks and gains mass. Then the mass stops growing and begins to fall, although the centre keeps getting stronger.

![Mass of the star against the strength of the field at its centre. Stars on the solid part ring when they are squeezed; on the dashed part a small push grows.](fig_tipping_point.png)

<!-- audio-description
A single curve of stellar mass against central field strength. It rises steeply from zero, reaches a rounded peak marked with a circle labelled tipping point, heaviest star, and then falls slowly. The part before the peak is solid and labelled stable, the part after it is dashed and labelled unstable.
-->

The peak in Figure 1 is the heaviest star of the family. The paper proves that its mass lies between $1.0581152$ and $1.0581159$, in the natural unit for this problem, the square of the Planck mass divided by the particle mass. Earlier computations gave about $1.058$ [BCHR16]. The new point is that the bracket is a theorem: the true value cannot lie outside it.

The lighter the particle, the heavier the star can be. This is why such stars are discussed at every size, from asteroid masses to the giants at the centres of galaxies [LP23].

# Why the peak is a tipping point {#sec.tipping}

Picture a marble in a bowl. Push it, and it rolls back and forth. Now flatten the bowl slowly until it becomes a dome. The same push sends the marble away for good. In between there is one moment when the surface is flat, and the marble stays wherever you put it.

A star behaves the same way when it is squeezed evenly from all sides. Its natural vibrations have squared frequencies. A positive one means ringing. A negative one means that the disturbance grows instead, faster and faster. A change from one to the other needs a moment when a squared frequency is exactly zero.

At the peak that moment occurs. Near the top of the curve, two neighbouring stars have almost the same mass and the same number of particles. The star can be moved toward its neighbour at no cost, just like the marble on the flat surface.

This picture is old and convincing, but it is not a proof. It does not say that nothing else goes wrong elsewhere on the curve. It does not say in which direction the change happens. The paper proves three things for all central strengths up to $0.4756$:

1. there is an unbroken curve of stars, and its mass has one peak and no other turning point;
2. before the peak, every squared frequency is positive;
3. after the peak, exactly one is negative, so small disturbances of that one kind grow exponentially.

So the heaviest star marks the exact border between the stable stars and the unstable ones.

# Counting instead of computing {#sec.counting}

Finding all vibration frequencies of all stars on a curve would be hopeless. The paper counts the negative ones instead.

A guitar string shows the idea. Its lowest note has no resting point between the ends, the next note has one, the next has two. The number of resting points tells you how many lower notes exist, without measuring any pitch. For the star, the same principle says that the number of growing disturbances equals the number of times a certain function crosses zero between the centre and infinity.

A Proca star vibrates in two linked ways at once, so the function is a small determinant and not a single wave. The paper finds a short formula for it. The determinant measures how the mass inside each radius and the field at that radius change from one star to a slightly different one. So the stars themselves, compared with their neighbours, carry the answer. Before the peak this function never crosses zero. After the peak it crosses once.

# How a computer can prove something {#sec.method}

A computer normally rounds. A long calculation with rounding gives good evidence, but no certainty. Interval arithmetic changes this. Every number is replaced by a lower and an upper bound, and every step rounds the lower one down and the upper one up. The true value is always trapped between them.

There are also infinitely many stars on the curve, and a computer can only treat finitely many cases. So the curve is cut into 39 adjoining pieces, and each piece is handled as a whole: the program carries a formula in the dial setting, together with a bound on its error. One more piece of theory covers the far region that stretches to infinity.

The hardest place is the peak itself, where the frequency passes through zero. No amount of precision can show that a number is exactly zero. The way around it is to prove that the slope of the mass is falling through the whole critical piece. Then the slope vanishes once and only once, and a separate argument shows that a frequency can vanish only there. The count before is zero, the count after is one, and the change happens at the peak.

# Trusting the check {#sec.trust}

The program is written in plain C and uses only addition, subtraction, multiplication and division from the processor, with the rounding direction set by hand. It calls no library functions for the mathematics. Because every rounding goes in a known direction, the bounds it returns are rigorous.

The limits of the result matter as well. The proof concerns disturbances that keep the star round. Other work found that a deformed Proca star can have lower energy than the round one [HRSSC24], so a round star that passes this test can still fail others. The proof also stops at the central strength $0.4756$, and it treats small disturbances, not the full collapse that follows a large one.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Richard Brito, Vitor Cardoso, Carlos A. R. Herdeiro and Eugen Radu, whose discovery of these stars in *Proca Stars: gravitating Bose-Einstein condensates of massive spin 1 particles*, Phys. Lett. B 752 [BCHR16], led us to the family of solutions on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full statements, proofs, enclosures and the commands that repeat the computation are in the research paper *Radial stability and the mass maximum of spherical one-node Proca (massive spin-1 vector) boson stars with central amplitude up to 0.4756*.

# References {#sec.references .unnumbered}

**[BCHR16]** R. Brito, V. Cardoso, C. A. R. Herdeiro, and E. Radu, *Proca Stars: gravitating Bose-Einstein condensates of massive spin 1 particles*, Phys. Lett. B **752** (2016), 291-295, arXiv:1508.05395.

**[HRSSC24]** C. A. R. Herdeiro, E. Radu, N. Sanchis-Gual, N. M. Santos, and E. dos Santos Costa Filho, *The non-spherical ground state of Proca stars*, Phys. Lett. B **852** (2024), 138595, arXiv:2311.14800.

**[Kau68]** D. J. Kaup, *Klein-Gordon Geon*, Phys. Rev. **172** (1968), 1331-1342, doi:10.1103/PhysRev.172.1331.

**[LP23]** S. L. Liebling and C. Palenzuela, *Dynamical boson stars*, Living Rev. Relativ. **26** (2023), 1, doi:10.1007/s41114-023-00043-4, arXiv:1202.5809.
