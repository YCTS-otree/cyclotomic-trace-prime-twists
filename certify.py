"""Build or check one common local witness per admissible sign pair, and the dyadic signs."""
import argparse
import gzip
import json
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = HERE / "local-witnesses.json.gz"
SIGNS = tuple(product((-1, 1), repeat=2))
DYADIC = {(1, 1): 1, (3, 1): 1, (5, 5): -1, (1, 3): 1,
          (5, 7): -1, (7, 5): -1, (3, 7): -1, (7, 3): 1}


def g(t):
    return 1 + (t-1)*t*(t*t-4)


def trace(y, h):
    if h == 1:
        return y, 1
    z = y*y-2
    if h == 2:
        return z, 2*y
    assert h == 4
    return z*z-2, 4*y*z


def allows(y, h, p, pair):
    t, ds = trace(y, h)
    if g(t) % p == g(-t) % p == 0:
        return False
    for s, sign in zip((t, -t), pair):
        value = g(s) % p
        if value:
            if pow(value, (p-1)//2, p) != sign % p:
                return False
        elif (4*s**3-3*s*s-8*s+4)*ds % p == 0:
            return False
    return True


def domains():
    for p in range(7, 4601):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        for h in (1, 2, 4):
            yield p, h


def canonical(rows):
    return json.dumps(rows, separators=(",", ":")).encode("ascii")


def make():
    rows = []
    for p, h in domains():
        residues = [next((y for y in range(p) if allows(y,h,p,pair)), None)
                    for pair in SIGNS]
        rows.append([p, h, residues])
    FILE.write_bytes(gzip.compress(canonical(rows), mtime=0))


def dyadic_test():
    def unit(t):
        i,j=t.as_integer_ratio()
        e=0
        if i==0:
            raise ValueError("zero has no odd part")
        while i%2==0:
            i//=2
            e+=1
        while j%2==0:
            j//=2
            e-=1
        return e, i*pow(j,-1,8)%8
    def two(a):
        return -1 if a in (3,5) else 1
    found={}
    for denominator in (1, 2, 4, 8, 16):
        for i in range(1, 33):
            t=Fraction(i, denominator)
            a,b=unit(g(t))[1],unit(g(-t))[1]
            e,u=unit(t)
            dyadic=(-1)**(((a-1)//2*((u-1)//2)+e*((a*a-1)//8))%2)
            sign=two(a)*dyadic
            assert sign==DYADIC[(a,b)]
            found[(a,b)]=sign
    assert found==DYADIC


def split_signatures(p):
    def permits(value, sign):
        character = pow(value % p, (p-1)//2, p)
        return character in (0, sign % p)
    return {(a, b) for a, b in product((-1, 1), repeat=2)
            if any(permits(g(y), 1) and permits(g(-y), a)
                   and permits(g(2-y*y), b) for y in range(p))}


def check():
    rows=json.loads(gzip.decompress(FILE.read_bytes()))
    assert [(p,h) for p,h,_ in rows]==list(domains())
    passed=0
    for p,h,residues in rows:
        assert len(residues)==4
        for pair,y in zip(SIGNS,residues):
            if y is None:
                assert p==7 and (pair[0]!=pair[1] or h!=1 and pair!= (1,1))
                assert all(not allows(z,h,p,pair) for z in range(p))
            else:
                assert 0<=y<p and allows(y,h,p,pair)
                passed+=1
    assert (len(rows),passed)==(1857,7420)
    dyadic_test()
    for p in (13, 17, 19, 37, 53):
        assert split_signatures(p) == {(1, 1), (-1, 1), (-1, -1)}
    assert (30 - Fraction(15, 2) * Fraction(3, 4)**5)/30 == Fraction(3853, 4096)
    print("1857 prime-height domains; 7420 lifted sign witnesses; all eight dyadic Brauer signs.")
    print("Five coprime-split character tables; relative lower Hasse-failure density 3853/4096.")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build",action="store_true",help="recompute and save the full certificate")
    if parser.parse_args().build:
        make()
    check()
