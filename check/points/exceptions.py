"""Audit all exceptional projective labels for the high-power certificates."""

from pathlib import Path
import gzip
import json
import re
import sys
import subprocess
import shutil
from fractions import Fraction as Q
from math import isqrt

HERE = Path(__file__).resolve().parent
UPPER = HERE.parent / "upper"
GP = (
    sys.argv[1]
    if len(sys.argv) > 1
    else shutil.which("gp") or str(HERE.parent / "descent" / "gp-bin" / "gp")
)
TRANSFORM = {
    9196: (16055033006053795146032640, 2488939090889364210501283352322380),
    9197: (-511373581464225887504506500, 124165683561980914201027409619267),
}


def setup(k):
    data = json.loads((HERE.parent / f"{k}.json").read_text())
    path = UPPER / f"icarm{k}.witness.json.gz"
    if not path.exists():
        path = HERE.parent / "descent" / path.name
    with gzip.open(path, "rt") as f:
        poly = list(map(int, json.load(f)["field"]["poly"]))
    with gzip.open(UPPER / f"full-{k}.txt.gz", "rt") as f:
        tests = json.loads(next(f))
    ell = list(map(int, data["ainvs"]))
    bad = list(map(int, data["bad_primes"]))
    pts = [tuple(map(Q, q)) for q in data["points"]]
    a, b, c, d, e = ell
    if k == 9196:
        B, C, D = a * a + 4 * b, 8 * (a * c + 2 * d), 16 * (c * c + 4 * e)
        pts = [(4 * x, 4 * (2 * y + a * x + c)) for x, y in pts]
    else:
        B, C, D = 0, d, e
    X, Y = zip(*pts)
    assert all(
        y * y == ((x + B) * x + C) * x + D
        and isqrt(x.denominator) ** 2 == x.denominator
        for x, y in pts
    )
    masks = re.findall(
        "^kernel masks (.*)$",
        (HERE.parent / "certificates" / "checked.txt").read_text(),
        re.M,
    )
    left = int(
        re.findall("^annihilator ([0-9]+)$", (HERE / "pairings.txt").read_text(), re.M)[
            k - 9196
        ]
    )
    mask = 0
    for j, h in enumerate(masks[k - 9196].split()):
        if (left >> j) & 1:
            mask ^= int(h, 16)
    qx = "[" + ",".join(map(str, X)) + "]"
    qy = [abs(y.numerator) for y in Y]
    A, H = TRANSFORM[k]
    # Reduce u(theta) to a quadratic in theta over the integers.
    c0, c1, c2 = 1, 0, 0
    for j, x in enumerate(X):
        if (mask >> j) & 1:
            n, t = x.numerator, x.denominator
            c0, c1, c2 = (
                n * c0 + t * D * c2,
                n * c1 - t * c0 + t * C * c2,
                n * c2 - t * c1 + t * B * c2,
            )
    return (
        f"default(nbthreads,1);B={B};C={C};D={D};A={A};H={H};bad={bad};poly={poly};tests={tests};X={qx};Y={qy};mask={mask};\n",
        poly,
        tests,
        mask,
        bad,
        (c0, c1, c2),
    )


def audit(k, show=True):
    command, poly, tests, mask, bad, chi = setup(k)
    proc = subprocess.run(
        [GP, "-fq", "-s", "128000000"],
        input=command + (HERE / "exceptions.gp").read_text() + "\nsample()\n",
        capture_output=True,
        text=True,
        check=True,
    )
    if proc.stderr:
        raise ValueError(proc.stderr)
    labels = {}
    for line in proc.stdout.splitlines():
        p, r, e, v, b = map(int, line.split())
        assert (p, r) not in labels
        labels[p, r] = (e, v, b)
    assert labels
    req = f"from powers import getchi\nchi=getchi({k})\nfor p,r in {list(labels)}:print(p,r,chi(p,r))\n"
    result = subprocess.run(
        [sys.executable, "-B", "-c", req], capture_output=True, text=True, cwd=UPPER
    )
    if result.stderr or result.returncode:
        raise ValueError(result.stderr)
    want = {}
    for line in result.stdout.splitlines():
        p, r, b = map(int, line.split())
        want[p, r] = b
    print("curve", k, "mask", hex(mask), "labels", len(labels))
    for (p, r), (e, v, b) in sorted(labels.items()):
        if (show and p in bad) or b != want[p, r]:
            print(
                p, r, "ramification", e, "v(alpha)", v, "bit", b, "formula", want[p, r]
            )
    assert {key: t[2] for key, t in labels.items()} == want
    assert all((p, r) in labels for p, r in tests)
    print(k, "all exceptional labels agree")
    return labels, poly, tests, chi


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    for k in (9196, 9197):
        audit(k)
