# Rather's three-prime zero-divisor problem

The main source is `note.tex`. The note proves strict interior log-concavity
and unimodality for the independence polynomial of the graph on the nonzero
zero divisors of `Z/(pqr)Z`, for every prime triple `p < q < r`.
It gives the exact independence number and proves the same coefficient
properties for every product of three finite fields, including repeated sizes.
The six-class support-graph theorem holds for all positive integer parameters.
For prime triples it also gives the leading coefficient (one or two), the next
coefficient, and the endpoint coefficient-ratio annulus.

## Build the note

Use Tectonic 0.17.0:

```sh
tectonic --untrusted note.tex
```

Alternatively, use a LaTeX installation containing `amsmath`, `amssymb`,
`amsthm`, `booktabs`, `array`, `geometry`, `fontenc`, `lmodern`, and `hyperref`:

```sh
pdflatex -no-shell-escape note.tex
pdflatex -no-shell-escape note.tex
```

The bibliography is included in the main source. No external images, data,
bibliography file, or shell-escape commands are required.

## Exact finite checks

Python 3.10 or later and its standard library suffice:

```sh
python3 verify.py --output reproduced-verification.json
python3 -c "from pathlib import Path; assert Path('reproduced-verification.json').read_bytes() == Path('verification.json').read_bytes()"
```

The checker uses integer and rational arithmetic. It checks the nine-point
table, a coefficientwise polynomial identity for the density bound, normalized
curvature for degrees 9 through 50, coefficient inequalities for the stated
364 integer triples, all eleven exceptional parameter triples in the written
proof, the leading coefficients and ratio endpoints for all 84 prime triples
drawn from 2, 3, 5, 7, 11, 13, 17, 19 and 23, and independence polynomials counted
directly from the residue graphs of moduli 30, 42, 70 and 105 and five products
of prime fields. The exact ranges and results are
in `verification.json`. The universal conclusions have written proofs in the
note; the finite examples illustrate those conclusions.

## Lean statement coverage

[RatherProblemOne.lean at its fixed revision](https://raw.githubusercontent.com/the-omega-institute/trureturing/c32da3e50d3e2ab4bcb1c5e77875f4f22aad7d1a/D5/S3/Combinatorics/Graph/ZeroDivisor/RatherProblemOne.lean)
contains the following declarations in the namespace
`D5.S3.Combinatorics.Graph.ZeroDivisor`:

- `RatherProblemOne.rather_problem_one`: weak log-concavity, global weak unimodality, the positive coefficient prefix and zero tail, and the attained independence number, for every prime triple.
- `NativeCoefficients.coefficients_three_domains`: strict interior log-concavity, a positive prefix and zero tail for products of three finite integral domains with ordered cardinalities `q1 <= q2 <= q3`, `q2 >= 3`, `q3 >= 5`.
- `Support.independencePolynomial_three_coordinates`: the exact counting polynomial for products of three finite integral domains.
- `NormalizedCurvature.normalized_second_difference`: the exact second-difference identity, which also gives nonnegativity.
- `NormalizedCurvature.normalized_second_difference_bound`: the uniform upper bound for normalized curvature.

The theorem for all positive integer support-class sizes, the unrestricted
three-field corollary, the leading-coefficient and coefficient-ratio formulas,
and the exact multiplicity `a(b+c)` of the zero `x=-1` for every positive
parameter triple have written proofs in the note.
The three small polynomials and eight low-index rows exhaust the exceptional
parameters; their arithmetic is listed in `verification.json`.
The same support partition gives exactly four maximal independent sets.
For the prime-triple independent domination polynomial it reproduces
Rather's 2024 non-unimodality and exact weak log-concavity criterion.

## Sources and license

The posing source is Bilal Ahmad Rather,
[arXiv:2606.04789v1](https://arxiv.org/abs/2606.04789v1), Problem 1, printed page 24;
its Theorem 4.1 is on printed pages 18–20.
The three-field independence-number formula is already Theorem 5, printed
page 7, of Alikhani and Mirvakili,
[arXiv:1301.1452v1](https://arxiv.org/abs/1301.1452v1) (2013).
The additional theorem concerns strict log-concavity, including all repeated
field sizes, rather than a new formula for the independence number.
The comparison with well-covered graphs refers to Hoang, Levit, Mandrescu and
Pham, [arXiv:2409.00827v2](https://arxiv.org/abs/2409.00827v2), Theorem 3.3,
published in *Discrete Mathematics* 349 (2026), no. 8, article 115109,
[doi:10.1016/j.disc.2026.115109](https://doi.org/10.1016/j.disc.2026.115109).
Except at `(1,1,1)`, these support graphs contain an induced claw, so
Chudnovsky and Seymour's real-rootedness theorem for claw-free graphs
(Theorem 1.1, [doi:10.1016/j.jctb.2006.06.001](https://doi.org/10.1016/j.jctb.2006.06.001))
does not apply.
The independent-domination comparison cites Rather,
[arXiv:2401.02559v1](https://arxiv.org/abs/2401.02559v1), Proposition 2.5,
printed pages 8–9. This counts maximal independent sets rather than all
independent sets and is not a proof of the source's Problem 1.

Haobo Ma (ChronoAI Pte Ltd, Singapore), followed by Wenlin Zhang
(National University of Singapore; ChronoAI Pte Ltd, Singapore).
Copyright 2026. The note and accompanying scientific materials are licensed
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
