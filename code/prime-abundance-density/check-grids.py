"""Compare grid programs against direct subset enumeration with exact masses."""
from fractions import Fraction
from itertools import product
from math import isqrt, prod
from pathlib import Path
from subprocess import check_output
import sys

SCALE = 2**60

def read_output(raw):
    header, *rows = [tuple(map(int, line.split())) for line in raw.splitlines()]
    cutoff, grid, count, first, *explicit_error = header
    assert len(rows) == grid + 2 - first
    assert all(a >= c and b >= d for (a, b), (c, d) in zip(rows, rows[1:]))
    return (cutoff, grid, count, first), explicit_error[0] if explicit_error else 2 * count, rows

def exact_models(cutoff, grid):
    primes = [p for p in range(2, cutoff+1) if all(p % i for i in range(2, isqrt(p)+1))]
    denominator = prod(primes)
    masses = [dict(), dict()]
    shifts = [(grid//p, (grid+p-1)//p) for p in primes]
    for present in product((False, True), repeat=len(primes)):
        numerator = prod(1 if chosen else p-1 for chosen, p in zip(present, primes))
        for model, distribution in enumerate(masses):
            total = sum(shift[model] for chosen, shift in zip(present, shifts) if chosen)
            distribution[total] = distribution.get(total, 0) + numerator
    for distribution in masses:
        assert sum(distribution.values()) == denominator
    return len(primes), [
        tuple(Fraction(sum(w for total, w in d.items() if total >= k), denominator)
              for d in masses)
        for k in range(1, grid+2)
    ]

def tiny():
    for cutoff, grid in [(2,2), (7,13), (17,7), (31,16), (37,2), (41,11), (43,21), (53,2)]:
        count, exact = exact_models(cutoff, grid)
        for executable in ('grid', 'grouped'):
            args = [f'./{executable}', str(cutoff), str(grid), '1']
            h, error, rows = read_output(check_output(args,text=True))
            assert h == (cutoff, grid, count, 1)
            differences = (Fraction(SCALE)*probability-numerator
                           for target, reported in zip(exact,rows)
                           for probability,numerator in zip(target,reported))
            differences = list(differences)
            assert all(0 <= e <= error for e in differences), (args, error, min(differences), max(differences))
            print(executable, cutoff, grid, count, len(rows)*2, error, float(max(differences)))

def compare(first, second):
    h1,e1,r1=read_output(Path(first).read_text())
    h2,e2,r2=read_output(Path(second).read_text())
    assert h1 == h2
    differences = [abs(x-y) for row1,row2 in zip(r1,r2) for x,y in zip(row1,row2)]
    assert all(error <= e1+e2 for error in differences)
    print(f'{len(differences)} values: max difference {max(differences)}, allowed {e1+e2} ({e1}+{e2})')

if __name__ == '__main__':
    tiny() if len(sys.argv)==1 else compare(*sys.argv[1:])
