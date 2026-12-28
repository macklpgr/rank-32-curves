"""Compare GP and Jacobi pairings after an exact change of basis."""

from pathlib import Path
import json
import re
import sys

HERE = Path(__file__).resolve().parent


def require(test):
    if not test:
        raise ArithmeticError("Artin pairing cross-check failed")


def extract(s, pattern):
    return re.findall("^" + pattern + " (.*)$", s, re.M)


def rank(L):
    piv = {}
    for v in L:
        while v:
            at = v.bit_length()
            if at not in piv:
                piv[at] = v
                break
            v ^= piv[at]
    return len(piv)


def compare(gp, jac):
    for j, k in enumerate([9196, 9197]):
        basis = json.loads(extract(gp, "masks")[j])
        rows = json.loads(extract(gp, "rows")[j])
        annihilator = int(extract(gp, "annihilator")[j])
        expected_cols = [int(x, 16) for x in extract(jac, "Artin columns")[j].split()]
        jac_basis = [int(x, 16) for x in extract(jac, "virtual-unit masks")[j].split()]
        jac_kernel = int(
            extract(jac, r"quadratic characters vanishing on Cl\[2\] if sharp")[j], 16
        )
        n, m = (24, 25) if k == 9196 else (18, 20)
        require(
            len(rows) == n
            and rank(rows) == n - 1
            and all(v.bit_length() <= m for v in rows)
        )
        require(
            len(basis)
            == len(jac_basis)
            == len(expected_cols)
            == rank(basis)
            == rank(jac_basis)
            == m
        )
        require(annihilator == jac_kernel and 0 < annihilator < 2**n)
        piv = {}
        for a, b in enumerate(basis):
            out = sum(((v >> a) & 1) << i for i, v in enumerate(rows))
            while b:
                bit = b.bit_length()
                if bit not in piv:
                    piv[bit] = (b, out)
                    break
                t, c = piv[bit]
                b ^= t
                out ^= c
        for b, expected in zip(jac_basis, expected_cols):
            out = 0
            while b:
                t, c = piv[b.bit_length()]
                b ^= t
                out ^= c
            require(out == expected and not (annihilator & out).bit_count() % 2)
        print(
            k,
            n * m,
            "matrix entries agree, rank",
            rank(rows),
            "annihilator",
            f"{annihilator:06x}",
        )


if __name__ == "__main__":
    gp = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "pairings.txt"
    jac = (
        Path(sys.argv[2])
        if len(sys.argv) > 2
        else HERE.parent / "upper" / "artin-results.txt"
    )
    compare(gp.read_text(), jac.read_text())
