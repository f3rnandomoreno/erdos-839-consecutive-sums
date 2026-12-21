# Uniform short-interval counts for sequences avoiding consecutive sums

**Partial result on [Erdős problem 839](https://www.erdosproblems.com/839)** · Fernando Moreno Ruiz · Revised 21 December 2026

[Revised proof (PDF)](output/pdf/uniform.pdf) · [LaTeX source](uniform.tex) · [Finite checks](experiments/)

An admissible sequence is a strictly increasing list of positive integers in which no term equals a sum of two or more consecutive earlier terms. The last summand can occur anywhere before the target.

## Result

For every fixed $\beta>0$ there is one infinite admissible sequence $A$ and a constant $C_\beta$ such that, for every sufficiently large real $x$,

$$
x^{\exp(-\beta\sqrt{\log\log x})}\le y\le x
\quad\Longrightarrow\quad
\#(A\cap[x,x+y))\ge y\exp(-C_\beta\sqrt{\log\log x}).
$$

Any finite admissible prefix can be prescribed. The constant depends only on the chosen exponent parameter. The starting threshold may depend on the prefix as well. In particular we get both

$$
a_n\le n\exp(C\sqrt{\log\log n})
\qquad\text{and}\qquad
a_{n+1}-a_n=a_n^{o(1)}.
$$

Thus every fixed positive power of $x$ eventually exceeds the shortest length covered by the theorem. The counting factor in the lower bound still tends to zero. The example itself has natural and logarithmic density zero. **Both questions of Erdős remain open** in this work.

## What changed after the first review

The [first review](https://erdosproblemaday.com/submission/ejkrew) identified two steps needing further checking. The statement of Theorem 1 is unchanged. The revised manuscript gives all the arguments, including the centre-colouring input, and includes a worked block. In the revised PDF, see pages 3–5 for the rank estimate and example, 5–6 for the deterministic selection, 7–9 for its use in an infinite sequence, and 9–11 for the colouring proof.

* **Lemma 2, rank probabilities.** A specified singleton rank fixes a value of a floor of an affine function. A direct count of integer inputs bounds its mass. Missing centres contribute zero to every defined rank. For a block with $T=81$, the three choices are equally likely and the full sum of maximal rank probabilities is $20{,}725{,}798$ over $43{,}046{,}721$ sites. The proof tabulates every period, with separate columns of data for the centre, sides and gap.
* **Lemma 3, simultaneous bounds.** Fix the cell layout. Each previously chosen start determines the block and rank at the far end of a string of prescribed length. When a new destination block is reached, average over just that block. For every history the average of each test's next rational factor is at most one. Choose a value keeping the sum of all the products from increasing. This replaces the earlier dependency graph, exponential moments and union bound. Taking logarithms at the end yields the estimate simultaneously over lengths and ranges.
* **Sections 4 and 5, uniformity.** Earlier cells determine the forbidden set before the next layout is selected. The bounds hold uniformly over these choices. The proof now gives explicit constants in the physical count, accounts for the label alphabet and checks the shortest permitted length after any fixed prefix dilation.
* **Appendix A, centre colouring.** The appendix derives the theorem in [DotCSV, §§2–3, (6)](https://erdosproblemaday.com/submission/7beev2). It uses DotCSV's digit reduction, two squared moments and lifting scheme. The revised proof uses constant coefficients of Laurent polynomials and a roots-of-unity estimate for separation. Every bound on the number of colours is included.

## Context and credit

[DotCSV's construction](https://erdosproblemaday.com/submission/7beev2) gives an almost logarithmic lower bound for the reciprocal sum. Its separated stages can leave polynomial gaps. We also use its packet congruence, layouts and prefix code. [Davis and Codex](https://github.com/1337isnot1337/solved-conjectures/blob/a62f5522b4893984045b9672925790c37d841258/research/erdos-839-consecutive-sums/geometric-blocks.md) obtained strong local estimates on selected ranges. See [the original questions](https://hrj.episciences.org/125/pdf#page=9) and the [problem tracker](https://erdosproblemaday.com/problem/839).

The contribution here is a uniform count at **every sufficiently large starting point**, including across stage boundaries. Equal sizes in surviving blocks allow us to vary ranks while controlling the number of forbidden targets in each cell. Three periodic stage labels suffice to assemble the infinite sequence.

## Reproduce the finite checks

From the repository root, use Python 3.10 or later with assertions enabled. All six programs use only the standard library. The following commands compare the combined output with [expected.txt](experiments/expected.txt).

```sh
(
  set -e
  python3 -B experiments/check_packets.py
  python3 -B experiments/check_stages.py
  python3 -B experiments/independent.py
  python3 -B experiments/adversarial.py
  python3 -B experiments/check_selection.py
  python3 -B experiments/check_colours.py
) | diff -u experiments/expected.txt -
```

The two new checks can also be run separately.

* [check_selection.py](experiments/check_selection.py) reconstructs the worked block from packet lists. It groups intervals where every centre rank is either missing or the site offset plus a fixed shift. For four surviving blocks with different layouts and intervening deletions, it enumerates all 81 choices and checks the conditional inequalities at all 40 partial histories. The 27 lengths with possible matches and ten ranges give 270 tests. Other lengths have zero matches and their factors are always at most one. Products are evaluated as exact fractions. A control copies the same choice between aligned blocks and violates the one-block average bound.
* [check_colours.py](experiments/check_colours.py) computes the two Laurent moments with integers. It exhausts the nontrivial solutions of the linear congruence with equal interval records for three small parameter sets. Two of these give 232 and 1,458 failures at the requested precisions before adding the other colour data, and zero afterwards. The third gives no nontrivial coarse solutions, so an additional two-digit example at $p=81$ exercises that case. The lifting check covers 1,062,882 choices of the common low residue and two high residues for both packet lengths combined at $p=3$, $d=8$.

The original rank test and the worked block use different layouts. With $T=81$, [check_packets.py](experiments/check_packets.py) and [independent.py](experiments/independent.py) start the block at 1,234,567 with phase 1. This gives 39 candidates and rank mass 21,788,707. The worked block starts at 13 with phase 0, giving 40 candidates and mass 20,725,798. Both have 32,417,901 representatives. The mass can depend on the layout.

The original four checks cover exact rank masses in larger blocks, a forced 30,619-term collision removed by the exclusion rule, all sums for a 146-term stage example, an independent reconstruction and adversarial controls. These computations illustrate finite mechanisms. The existence proof is mathematical and uses no computational assumption.

To typeset the note with Tectonic, run

```sh
mkdir -p output/pdf
tectonic -o output/pdf uniform.tex
```

## Attribution and review

Fernando Moreno Ruiz initiated the investigation and requested publication under his name. OpenAI Codex (GPT-6) and collaborating AI agents developed the argument, composed the manuscript, ran the checks and carried out adversarial readings. No human peer review, Lean verification or guarantee of priority is claimed.
