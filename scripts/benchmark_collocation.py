#!/usr/bin/env python3
"""Inputs of examples/collocation_benchmark.rs; see docs/collocation-benchmarks.md.

    benchmark_collocation.py DIRECTORY [--digits 20]

writes one JSON file for every synthetic system, whose solution at the end of the
way is known in closed form, and for the 12- and 27-integral systems of
docs/performance.md, in the format of scripts/benchmark_de.py. Standard library
and exact fractions only.
"""
import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import json
from pathlib import Path
import random

import benchmark_de


def multiply(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def value(p, x):
    result = Q(0)
    for c in reversed(p):
        result = result * x + c
    return result


def slope(p):
    return [k * c for k, c in enumerate(p)][1:] or [Q(0)]


def solve(t, b):
    """(det t, b t^-1) by exact elimination."""
    n = len(t)
    rows = [[t[j][i] for j in range(n)] + [b[j][i] for j in range(len(b))] for i in range(n)]
    det = Q(1)
    for c in range(n):
        pivot = next(i for i in range(c, n) if rows[i][c])
        if pivot != c:
            rows[c], rows[pivot], det = rows[pivot], rows[c], -det
        det *= rows[c][c]
        head = [x / rows[c][c] for x in rows[c]]
        rows = [head if i == c else [x - row[c] * y for x, y in zip(row, head)]
                for i, row in enumerate(rows)]
    return det, [[rows[i][n + j] for i in range(n)] for j in range(len(b))]


def interpolate(points, values):
    """Coefficients of the polynomial through the points (Newton)."""
    divided = list(values)
    for k in range(1, len(points)):
        for i in range(len(points) - 1, k - 1, -1):
            divided[i] = (divided[i] - divided[i - 1]) / (points[i] - points[i - k])
    result = [Q(0)]
    for x, c in zip(reversed(points), reversed(divided)):
        result = multiply(result, [-x, Q(1)])
        result[0] += c
    while len(result) > 1 and not result[-1]:
        result.pop()
    return result


def text(p):
    return "+".join(f"({c})*eta^{k}" for k, c in enumerate(p) if c) or "0"


def decimal(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def synthetic(name, n, degree, near, seed, a=Q(-1, 2), b=Q(13, 5)):
    """Y = T(x) f with f_c = ((x-a)/-a)^p_c ((b-x)/b)^q_c: the zeros of det T are
    poles of the matrix and not of the solution. A place r in `near` gives a pair
    of them at the distance 1/100 from the way at x = r."""
    source = random.Random(seed)
    number = lambda size: Q(source.randint(-99, 99), 100) * size
    powers = [(number(1), number(1)) for _ in range(n)]
    legendre = [[Q(1)], [Q(-1), Q(2)]]
    for k in range(1, degree):
        next_one = [(2 * k + 1) * c for c in multiply([Q(-1), Q(2)], legendre[k])]
        for i, c in enumerate(legendre[k - 1]):
            next_one[i] -= k * c
        legendre.append([c / (k + 1) for c in next_one])
    mixing = []
    for _ in range(n):
        row = []
        for j in range(n):
            p = [Q(0)] * (degree + 1)
            for q in legendre[:degree + 1]:
                factor = number(1)
                for k, c in enumerate(q):
                    p[k] += factor * c
            if j < len(near):
                p = multiply(p, [near[j] ** 2 + Q(1, 10000), -2 * near[j], Q(1)])
            row.append(p)
        mixing.append(row)
    # A = (T' (x-a)(x-b) + T diag(p (x-b) + q (x-a))) adj T / ((x-a)(x-b) det T)
    size = n * degree + 2 * len(near)
    points, dets, numerators = [], [], []
    k = 0
    while len(points) < size + 3:
        x = Q(k, 7) - 5
        k += 1
        t = [[value(p, x) for p in row] for row in mixing]
        d = [[value(slope(p), x) * (x - a) * (x - b) + t[i][j] *
              (powers[j][0] * (x - b) + powers[j][1] * (x - a))
              for j, p in enumerate(row)] for i, row in enumerate(mixing)]
        try:
            det, quotient = solve(t, d)
        except StopIteration:
            continue
        points.append(x)
        dets.append(det)
        numerators.append([[det * v for v in row] for row in quotient])
    det = interpolate(points, dets)
    assert len(det) == size + 1
    denominator = f"((eta-({a}))*(eta-({b}))*({text(det)}))"
    matrix = [[f"({text(interpolate(points, [m[i][j] for m in numerators]))})/{denominator}"
               for j in range(n)] for i in range(n)]

    def solution(x):
        with localcontext() as context:
            context.prec = 120
            f = [((decimal((a - x) / a)).ln() * decimal(p) +
                  (decimal((b - x) / b)).ln() * decimal(q)).exp() for p, q in powers]
            return [[str(sum(decimal(value(p, x)) * y for p, y in zip(row, f))), "0"]
                    for row in mixing]
    return {"name": name, "false_poles": size, "matrix": matrix, "epsilon": "0",
            "start": ["0", "0"], "end": ["1", "0"], "boundary": solution(Q(0)),
            "exact": solution(Q(1)),
            "walls": [["a", f"eta-({a})"], ["b", f"eta-({b})"]]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--digits", type=int, default=20)
    args = parser.parse_args()
    near = [Q(3, 10), Q(1, 2), Q(4, 5), Q(9, 10)]
    cases = [synthetic("synthetic-00", 6, 0, [], 1), synthetic("synthetic-12", 6, 2, [], 2),
             synthetic("synthetic-36", 6, 6, [], 3), synthetic("synthetic-52", 4, 11, near, 4)]
    cases += [case for case in benchmark_de.workloads() if case["name"] == "upstream_12_master"]
    cases.append(benchmark_de.custom_case(
        benchmark_de.FIXTURES / "paper27-eta-eps-1-2700.json"))
    args.directory.mkdir(parents=True, exist_ok=True)
    for case in cases:
        case.update(digits=args.digits, order=80)
        path = args.directory / (case["name"] + ".json")
        path.write_text(json.dumps(case, indent=1) + "\n")
        print(path)


if __name__ == "__main__":
    main()
