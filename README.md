# Sharp bounds for independent approximations on arbitrary sets of cycles and prime factors

Robin Gounder and Samuel Schmidt · 15 December 2026 · [v1.0.0](https://github.com/Kohze/cycles-and-prime-factors/releases/tag/v1.0.0)

[Read the paper](Gounder-Schmidt-Cycles-and-Prime-Factors.pdf) or [open the XeLaTeX source](selectors.tex).

## Results

The question is how accurately independent counts describe just the coordinates observed. At each size one may choose any deterministic subset.

* **Theorem 1** treats cycles of a uniform permutation and irreducible factors of a uniform monic polynomial over a finite field. The independent model has probability Z of exceeding the available size. The total variation distance is at least Z. The upper bound has leading logarithm log Z and two explicit correction terms. Both coefficients are sharp for permutations and for the estimate uniform over finite fields. The first is also sharp for each fixed field.
* **Theorem 2** treats prime valuations of a uniform positive integer up to X. A fractional-part correction accounts for rounding, which matters even for one prime. The first upper coefficient is sharp even along sets of primes whose reciprocal sums tend to zero.
* **Theorem 3** uses divisibility discrepancies up to a finite level. It gives an independent product tail bound with sharp leading correction and sharp individual discrepancy coefficients for interval supports. There is a separate prime-power term when local laws omit intermediate values. The proof uses no independence assumption on the actual observations.

The independent models and the initial interval problem have a substantial history. [Arratia and Tavaré](https://arxiv.org/abs/1308.3279) give identities for arbitrary coordinate subsets. [Tenenbaum](https://tenenb.perso.math.cnrs.fr/PPP/EK.pdf) obtains finer results for initial prime intervals in important ranges. [Chen, Jaramillo and Yang](https://doi.org/10.30757/ALEA.v20-27) treat general prime sets and nonuniform samples under additional hypotheses. Section 1 compares the sieve theorem with [Gorodetsky's Theorem 2.3](https://arxiv.org/abs/2608.14190v1).

## Reproduce the checks

Use Python 3.9 or later with assertions enabled. [verify.py](verify.py) needs only the standard library. The [recorded output](checks.txt) was produced with CPython 3.11.5.

```sh
python -B verify.py
```

The program enumerates permutations through size eight, monic polynomials through degree five over fields of orders 2, 3, 5 and 7, and all 31,500 combinations of a nonempty subset of the first six primes and an integer upper bound through 500. It checks factorial moments for cycles and **distinct** linear factors, and compares exact distances and rounding terms for integers. It also checks the truncated Bernoulli construction and the individual discrepancy weights by rational arithmetic. The finite computations do not formally verify the asymptotic arguments.

## Build the paper

Use XeLaTeX with Times New Roman and the LaTeX packages `geometry`, `amsmath`, `amsthm`, `booktabs`, `newtxmath`, `fontspec`, `microtype` and `hyperref`.

```sh
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error selectors.tex
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error selectors.tex
```

The bibliography is in the source. The build produces `selectors.pdf`.
