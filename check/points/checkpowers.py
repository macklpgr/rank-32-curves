"""Independent replay using recorded principal ideals and GP exceptional values."""

from exceptions import audit, UPPER, HERE, TRANSFORM
from compare import rank
from math import gcd, isqrt
from collections import defaultdict, Counter
import json
import gzip


def primes(L):
    t = bytearray([1]) * (L + 1)
    t[0:2] = bytes(2)
    for a in range(2, isqrt(L) + 1):
        if t[a]:
            t[2 * a :: a] = bytes(L // a - 1)
    return t


def witness(k):
    path = UPPER / f"icarm{k}.witness.json.gz"
    if not path.exists():
        path = HERE.parent / "descent" / path.name
    with gzip.open(path, "rt") as stream:
        rows = json.load(stream)["relations"]
    with gzip.open(UPPER / f"full-{k}.txt.gz", "rt") as stream:
        next(stream)
        co = bytes.fromhex(next(stream))
        assert len(co) == 2 * len(rows)
        for j, x in enumerate(rows):
            c = int.from_bytes(co[2 * j : 2 * j + 2], "little")
            if c:
                yield c, x
        for line in stream:
            c, x = line.split()
            yield int(c), x


def check(k):
    labels, poly, tests, sign = audit(k, False)
    a0, a1, a2, a3 = poly
    A, H = TRANSFORM[k]
    u0, u1, u2 = sign
    n, d = (2, 4) if k == 9196 else (3, 8)
    if k == 9197:
        data = json.loads((HERE.parent / "9197.json").read_text())
        a1e, a2e, a3e, C, D = map(int, data["ainvs"])
        assert (a1e, a2e, a3e) == (0, 0, 0) and C < 0 < D and -4 * C**3 > 27 * D**2
        signs = [0] * n

        def sign_mask(a, b):
            # a - b*alpha = (b/A)*(A*a/b+H-theta).
            if not b:
                return 7 if a < 0 else 0
            h = A * a + b * H
            t = (h**3 + C * h * b * b + D * b**3) * b
            assert t
            if t < 0:
                s = 7 if h * b < 0 else 4
            else:
                s = 6 if h * b < 0 or 3 * h * h + C * b * b < 0 else 0
            return s ^ (7 if A * b < 0 else 0)

    assert len(tests) == n
    L = 1 << 23
    prime = primes(L + 10000)
    for p, r in tests:
        assert L < p <= L + 10000 and prime[p] and p % 4 == 1 and (p, r) in labels
    vals = defaultdict(int)
    free = defaultdict(int)
    residues = [[1] * n for _ in tests]
    total, work, seen = 0, 0, 0
    for code, line in witness(k):
        seen += 1
        coeff = [(code >> (4 * j)) & 15 for j in range(n)]
        assert 0 < code < 16 ** n and max(coeff) < d
        # Pack the 2 or 3 nonnegative sums in independent 40-bit lanes.
        mult = sum(q << (40 * j) for j, q in enumerate(coeff))
        if line[:2] == "f:":
            a, b = int(line[2:]), 0
            assert 2 <= a < L and prime[a]
            free[a] += mult
            work += 3
        else:
            ab, fac = line.split(":")
            a, b = map(int, ab.split(","))
            assert gcd(a, b) == 1
            v = abs(a3 * a**3 + a2 * a * a * b + a1 * a * b * b + a0 * b**3)
            assert v > 0
            for s in fac.split(","):
                if not s:
                    continue
                p = int(s, 16)
                assert 2 <= p < L and prime[p]
                v, rem = divmod(v, p)
                assert rem == 0
                r = a * pow(b, -1, p) % p if b % p else p
                vals[p * L + r] += mult
                work += 1
            assert v == 1
            total += mult
        if k == 9197:
            sigbits = sign_mask(a, b)
            for j, q in enumerate(coeff):
                if q % 2:
                    signs[j] ^= sigbits
        for t, (p, r) in enumerate(tests):
            z = (a - b * r) % p
            assert z
            for j, q in enumerate(coeff):
                if q:
                    residues[t][j] = residues[t][j] * pow(z, q, p) % p
    assert (d - 1) * (work + seen) < 2**40
    # Ensure every prime above each rational principal row is included,
    # independently of the roots routine used in the original verifier.
    for p, r in labels:
        if p < L:
            vals.setdefault(p * L + r, 0)
    count = Counter()
    active = [0] * n
    out = [0] * n
    norm = 1
    for label, packed in vals.items():
        p, r = divmod(label, L)
        if (p, r) in labels:
            ram, v, bit = labels[p, r]
        else:
            assert p > 349 and r < p and (a3 * r**3 + a2 * r * r + a1 * r + a0) % p == 0
            assert (3 * a3 * r * r + 2 * a2 * r + a1) % p and A % p
            ram, v = 1, 0
            theta = (A * r + H) % p
            t = (u0 + theta * (u1 + theta * u2)) % p
            assert t
            bit = int(pow(t, (p - 1) // 2, p) == p - 1)
        count[p] += ram
        if v < 0:
            norm *= p ** (-v)
        for j in range(n):
            shift = 40 * j
            m = (1 << 40) - 1
            e = (
                ((packed >> shift) & m)
                + ram * ((free.get(p, 0) >> shift) & m)
                + min(0, v) * ((total >> shift) & m)
            )
            assert e % d == 0
            if e // d % 2:
                active[j] += 1
                out[j] ^= bit
    assert norm == abs(a3) and all(count[p] == 3 for p in free)
    sig = [
        sum(int(pow(z, (p - 1) // 2, p) == p - 1) << j for j, z in enumerate(row))
        for (p, r), row in zip(tests, residues)
    ]
    print(
        "rows",
        seen,
        "power",
        d,
        "odd valuations",
        active,
        "characters",
        [(-1) ** s for s in out],
    )
    print("residues", residues, "signatures", sig)
    assert out == [1] * n and rank(sig) == n
    if k == 9197:
        unit_signs = {0, 7}
        for s in signs[1:]:
            unit_signs |= {z ^ s ^ signs[0] for z in unit_signs}
        assert signs == [7, 0, 1] and unit_signs == {0, 1, 6, 7}
        print(
            "negative embedding masks",
            signs,
            "unit sign span if sharp",
            sorted(unit_signs),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    for k in [9196, 9197]:
        check(k)
