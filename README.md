# Uniform short-interval counts for sequences avoiding consecutive sums

**Partial result on [Erdős problem 839](https://www.erdosproblems.com/839)** · Fernando Moreno Ruiz · 21 December 2026

[Read the proof (7-page PDF)](output/pdf/uniform.pdf) · [LaTeX source](uniform.tex) · [Finite checks](experiments/)

An admissible sequence is a strictly increasing list of positive integers in which no term equals a sum of two or more consecutive earlier terms. The last summand can occur anywhere before the target.

## Result

For every fixed $\beta>0$ there is one infinite admissible sequence $A$ and a constant $C_\beta$ such that, for every sufficiently large real $x$,

$$
x^{\exp(-\beta\sqrt{\log\log x})}\le y\le x
\quad\Longrightarrow\quad
\#(A\cap[x,x+y))\ge y\exp(-C_\beta\sqrt{\log\log x}).
$$

Any finite admissible prefix can be prescribed. In particular we get both

$$
a_n\le n\exp(C\sqrt{\log\log n})
\qquad\text{and}\qquad
a_{n+1}-a_n=a_n^{o(1)}.
$$

Thus every fixed positive power of $x$ eventually exceeds the shortest length covered by the theorem. The counting factor in the lower bound still tends to zero. The example itself has natural and logarithmic density zero. **Both questions of Erdős remain open** in this work.

## How the proof works

[DotCSV's construction](https://erdosproblemaday.com/submission/7beev2) gives an almost logarithmic lower bound for the reciprocal sum. Its separated stages can leave polynomial gaps. We use its centre colouring, packet congruence, layouts and prefix code. The required external lemma is precisely equation (6) in §3 there, proved using §2.

* Each surviving block contributes the same number of representatives. We vary the locations of the compressed packets so a specified centre is unlikely to occur at a prescribed rank.
* This gives simultaneous control over strings of each length starting in any interval. A congruence restricts the lengths, making the local number of forbidden targets small.
* Every cell keeps a positive fraction of its sites. Three periodic stage labels suffice to assemble the infinite sequence without losing control at stage boundaries.

For comparison, [Davis and Codex](https://github.com/1337isnot1337/solved-conjectures/blob/a62f5522b4893984045b9672925790c37d841258/research/erdos-839-consecutive-sums/geometric-blocks.md) obtained strong local estimates on selected ranges. The quantifier here is **every sufficiently large starting point**. See [the original questions](https://hrj.episciences.org/125/pdf#page=9) and the [problem tracker](https://erdosproblemaday.com/problem/839).

## Reproduce the checks

Use Python 3.10 or later with assertions enabled. All four programs use only the standard library.

```sh
python3 -B experiments/check_packets.py
python3 -B experiments/check_stages.py
python3 -B experiments/independent.py
python3 -B experiments/adversarial.py
```

[Expected output](experiments/expected.txt) is included. The packet check computes the rank probabilities exactly by counting whole runs of sites, even when the block has more than a quadrillion sites. It also forces a collision of 30,619 terms in a small model with full residue labels, then checks that the exclusion rule removes that particular collision. The stage check exhausts all sums for a 146-term example and two controls. The independent checker reconstructs both experiments and exhausts all feasible sums in the collision example. The adversarial checks include controls with deliberately correlated choices of rank and a displaced representative. The scripts illustrate separate mechanisms. The existence proof is mathematical and uses no computational assumption.

To typeset the note with Tectonic, run

```sh
mkdir -p output/pdf
tectonic -o output/pdf uniform.tex
```

## Attribution and review

Fernando Moreno Ruiz initiated the investigation and requested publication under his name. OpenAI Codex (GPT-6) and collaborating AI agents developed the argument, composed the manuscript, ran the checks and carried out independent adversarial readings. The result relies on the cited mathematical input. No human peer review, Lean verification or guarantee of priority is claimed.
