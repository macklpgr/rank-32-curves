"""Recheck ICARM curve/{9196,9197}.json from https://elliptic-rank.icarm.cloud.

No external packages. The only inputs used are the curve coefficients and point
coordinates submitted by FNacc on 2026-12-27. Computes lower bounds only.

After completing the square, (2y+a1*x+a3)^2 = f(x). No root mod an odd
prime rules out rational 2-torsion by the rational root theorem. For a good
odd prime p and root r of f modulo p, the square class of x-r gives the
usual two-descent character. Indeed, lift r to a p-adic root by Hensel.
The three x-coordinates on a nonvertical secant or tangent have product
of their differences from that root equal to a square (evaluate f minus
the squared line at the root, then divide by -4). Vertical lines give two
equal x-coordinates and the identity. Thus the square class is additive
on rational points. Taking the Legendre symbol of the p-adic unit part
stays additive. We use only characters where every input difference has
valuation zero. Full column rank then gives independence modulo 2, and
the absence of rational 2-torsion lets us divide any integral relation
by powers of 2 until some coefficient is odd, a contradiction.
"""
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json


def verify(path):
    data = json.loads(path.read_text())
    a1, a2, a3, a4, a6 = map(int, data["ainvs"])
    points = [(Fraction(x), Fraction(y)) for x, y in data["points"]]
    b2, b4, b6 = a1*a1 + 4*a2, a1*a3 + 2*a4, a3*a3 + 4*a6
    c4 = b2*b2 - 24*b4
    c6 = -b2**3 + 36*b2*b4 - 216*b6
    disc = (c4**3 - c6**2)//1728

    def f(x):
        return ((4*x + b2)*x + 2*b4)*x + b6

    if disc == 0 or len(points) != 32:
        raise ValueError("Expect a nonsingular curve with 32 listed points")
    if any((2*y + a1*x + a3)**2 != f(x) for x,y in points):
        raise ValueError("Point off curve")

    basis, labels, rootless = {}, [], None
    for p in range(3, 5000, 2):
        if disc % p == 0 or any(p % d == 0 for d in range(3, isqrt(p)+1, 2)):
            continue
        roots = [r for r in range(p) if f(r) % p == 0]
        if not roots:
            rootless = rootless or p
            continue
        if any(x.denominator % p == 0 for x,y in points):
            continue
        xs = [x.numerator * pow(x.denominator, -1, p) % p for x,y in points]
        for r in roots:
            if r in xs:
                continue
            row = sum(1 << i for i,x in enumerate(xs) if pow(x-r, (p-1)//2, p) == p-1)
            while row:
                pivot = row.bit_length() - 1
                if pivot not in basis:
                    basis[pivot] = row
                    labels.append((p,r))
                    break
                row ^= basis[pivot]
        if rootless and len(basis) == len(points):
            print(f"{path.stem}: 32 points, no 2-torsion by p={rootless}, "
                  f"matrix rank 32 over F2, Mordell–Weil rank >= 32")
            print(f"  (prime, root) labels {labels}")
            return
    raise ValueError("Insufficient characters")


if __name__ == "__main__":
    for curve in ("9196", "9197"):
        verify(Path(__file__).with_name(curve + ".json"))
