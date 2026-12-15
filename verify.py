"""Finite checks for Sharp bounds for independent approximations.

All comparisons are exact. Use Python >= 3.9 without -O.
"""

from collections import Counter
from fractions import Fraction as R
from itertools import product, permutations, combinations
from math import prod, factorial, comb

if not __debug__:
    raise RuntimeError("Enable assertions.")


def powerset(seq):
    return [s for k in range(len(seq) + 1) for s in combinations(seq, k)]


def cycle_type(perm):
    seen = set()
    counts = [0] * len(perm)
    for i in perm:
        if i not in seen:
            length = 0
            while i not in seen:
                seen.add(i)
                i = perm[i]
                length += 1
            counts[length - 1] += 1
    return tuple(counts)


def falling(n, k):
    return prod(range(n - k + 1, n + 1))


def cycles():
    total = moments = 0
    for n in range(1, 9):
        counts = Counter(cycle_type(p) for p in permutations(range(n)))
        total += sum(counts.values())
        for a in product(*(range(2 + n // i) for i in range(1, n + 1))):
            if sum((i + 1) * v for i, v in enumerate(a)) > n + 2:
                continue
            actual = sum(
                x * prod(falling(v, k) for v, k in zip(t, a)) for t, x in counts.items()
            )
            denom = prod((i + 1) ** k for i, k in enumerate(a))
            fits = sum((i + 1) * v for i, v in enumerate(a)) <= n
            assert actual * denom == factorial(n) * fits
            moments += 1
    return total, moments


def polynomial_checks():
    # Coefficients in ascending order. Test each monic polynomial,
    # including those with repeated factors, by direct evaluation.
    cases = checks = 0
    for q in (2, 3, 5, 7):
        for n in range(1, 6):
            counts = Counter()
            for a in product(range(q), repeat=n):
                f = a + (1,)
                roots = sum(
                    sum(c * pow(x, i, q) for i, c in enumerate(f)) % q == 0
                    for x in range(q)
                )
                counts[roots] += 1
                cases += 1
            for j in range(q + 2):
                empirical = R(
                    sum(falling(v, j) * num for v, num in counts.items()), q**n
                )
                assert empirical == (R(falling(q, j), q**j) if j <= n else 0)
                checks += 1
    return cases, checks


def integer_checks():
    # Work with probabilities multiplied by X times a common denominator.
    # A growing interval updates the selected part at each step.
    tests = 0
    lo, hi = None, None
    for P in powerset([2, 3, 5, 7, 11, 13])[1:]:
        b = prod(R(p - 1, p) for p in P)
        counts = Counter()
        for X in range(1, 501):
            free = X
            for p in P:
                while free % p == 0:
                    free //= p
            counts[X // free] += 1
            # All supported m <= X occur at n=m.
            D = prod(p ** max(i for i in range(10) if p ** i <= X) for p in P)
            den = D * X * b.denominator
            weights = {m: X * (D // m) * b.numerator for m in counts}
            tail = den - sum(weights.values())
            tv = tail + sum(
                max(0, w - D * b.denominator * counts[m]) for m, w in weights.items()
            )
            Z = den - D * b.numerator * sum(X // m for m in counts)
            F = tail + D * b.numerator * len(counts)
            assert 0 < tail <= Z <= F <= den and tail <= tv <= den
            # Independently sum every realized threshold event.
            assert Z == tail + sum(w * (X % m) // X for m, w in weights.items())
            if len(P) == 1:
                p = P[0]
                if D == X:
                    assert tv == Z == tail and F == Z * (1 + (p - 1) * len(counts))
                if D * p == X + 1:
                    assert tv == tail
            row = (R(tv, Z), X, P)
            lo = min(lo, row) if lo else row
            hi = max(hi, row) if hi else row
            tests += 1
    return tests, lo, hi


def sieve():
    # Inclusion moments of the hard-truncated Bernoulli construction.
    P = (11, 13, 17, 19, 23, 29)
    S = powerset(P)
    assert prod(R(p + 1, p) for p in P) < 2
    checks = 0
    for X in sorted({prod(a) for a in S}):
        mass = {a: R(int(prod(a) <= X), prod(a)) for a in S}
        for p in P:
            for a in S:
                if p not in a:
                    mass[a] -= mass[tuple(sorted((*a, p)))]
        assert min(mass.values()) >= 0 and sum(mass.values()) == 1
        for a in S:
            assert sum(v for s, v in mass.items() if set(a) <= set(s)) == R(
                int(prod(a) <= X), prod(a)
            )
            checks += 1
    return checks


def coefficient():
    # Perturb the last two atoms at each coordinate by a tensor difference.
    comparisons = 0
    for e in product(range(1, 5), repeat=3):
        cube = {
            tuple(a - b for a, b in zip(e, v)): (-1) ** sum(v)
            for v in product((0, 1), repeat=3)
        }
        assert sum(cube.values()) == 0 and sum(map(abs, cube.values())) == 8
        for t in product(*(range(j + 2) for j in e)):
            diff = sum(b for v, b in cube.items() if all(x >= y for x, y in zip(v, t)))
            assert diff == int(t == e)
            comparisons += 1
    return comparisons


if __name__ == "__main__":
    print("Permutations and joint factorial moments", cycles())
    print("Monic polynomials and distinct linear factor moments", polynomial_checks())
    print("Integer cases and extreme (d/Z, X, primes)", integer_checks())
    print("Truncated inclusion tests", sieve())
    print("Discrepancy weight tests", coefficient())
