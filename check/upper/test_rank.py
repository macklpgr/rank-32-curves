"""Compare rank.cpp with scalar elimination on reproducible small inputs."""
from array import array
from random import Random
import subprocess


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()-1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def test(n, m, s, k, seed, density):
    rng = Random(seed)
    ops = [(rng.randrange(n),rng.randrange(n)) for _ in range(n//2)]
    sel = [rng.randrange(n) for _ in range(k)]
    raw = array('I', [n,m,s,len(ops),k])
    rows = []
    for _ in range(n):
        idx = [rng.randrange(m) for _ in range(rng.randrange(density+1))] if m else []
        raw.extend([len(idx), *idx])
        mask = 0
        for j in idx:
            mask ^= 1<<j
        rows.append(mask)
    for a,b in ops:
        raw.extend([a,b])
        rows[a] ^= rows[b]
    raw.extend(sel)
    R = [rows[a] for a in sel]
    full, large = rank(R), rank(x>>s for x in R)
    lines = subprocess.run(['./rank'], input=raw.tobytes(), check=True,
                           capture_output=True).stdout.decode().splitlines()
    expected = [full, large, s-full+large]
    free = list(map(int,lines[1].split()))
    if (list(map(int,lines[0].split())) != expected or len(free) != expected[2]
        or any(not 0<=x<s for x in free) or rank(R+[1<<j for j in free]) != full+len(free)):
        raise ValueError(seed, expected, lines)


if __name__ == '__main__':
    for seed in range(120):
        rng = Random(seed)
        m = rng.choice([0,1,7,63,64,65,128,201,257])
        test(rng.randint(1,400),m,rng.choice([0,rng.randint(0,m),m]),
             rng.choice([0,1,63,64,65,127,128,129,300]),seed,rng.choice([3,80,300]))
    print('120 rank and complement comparisons passed')
