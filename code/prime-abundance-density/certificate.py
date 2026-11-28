"""Bound the infinite prime sum from the integer grid computed by grid.c."""
import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from math import isqrt

Q = 1 << 60
W = 1 << 56
SUBDIVISIONS = 16
MAX_TAIL = 48

def ceil_div(a, b):
    return -(-a // b)

def upper_mean(cutoff):
    """Return a rational upper bound for cutoff times the tail mean."""
    top = 210 * ceil_div(min(128*cutoff, max(8*cutoff, 4000000)), 210)
    composite = bytearray(top + 1)
    for p in range(2, isqrt(top) + 1):
        if not composite[p]:
            composite[p*p:top+1:p] = bytes([1]) * ((top-p*p)//p+1)
    scale = 10**14
    total = sum(ceil_div(scale*cutoff, p*p) for p in range(cutoff+1, top+1) if not composite[p])
    return Fraction(total, scale) + 48*Fraction(cutoff, top*top) + 48*Fraction(cutoff, 210*top)

def upper_survival(step, mean):
    if step == 0:
        return W
    x = Fraction(step, SUBDIVISIONS)
    exponent = Fraction(7,4)*mean
    assert 0 < exponent < 1
    mgf_minus_one = exponent/(1-exponent)
    exp_minus_one = (1+x/256)**256-1
    probability = min(Fraction(1),mean/x,mgf_minus_one/exp_minus_one)
    return ceil_div(W*probability.numerator,probability.denominator)

def compute(path):
    with Path(path).open() as source:
        header = list(map(int, source.readline().split()))
        cutoff, grid, primes, first = header[:4]
        error = header[4] if len(header)==5 else 2*primes
        rows = [tuple(map(int, line.split())) for line in source]
    assert len(rows) == grid+2-first
    assert all(len(row)==2 and 0 <= row[0] <= row[1] <= Q for row in rows)
    assert all(a[0]>=b[0] and a[1]>=b[1] for a,b in zip(rows,rows[1:]))
    def above(k):
        return rows[k-first][1]

    mean = upper_mean(cutoff)
    last = SUBDIVISIONS*MAX_TAIL
    def deficit(step):
        return ceil_div(step*grid,SUBDIVISIONS*cutoff)
    assert first <= grid-deficit(last) and grid-deficit(last)>=1
    lower = Fraction(rows[grid+1-first][0],Q)
    upper = (above(grid)+error) * W
    for j in range(last):
        low = max(1, deficit(j))
        high = deficit(j+1)-1
        if high < low:
            continue
        # For V in [grid-high, grid-low] the scaled deficit is at least j/16.
        units = above(grid-high) - above(grid-low+1) + error
        upper += units * upper_survival(j,mean)
    upper += Q*upper_survival(last,mean)
    return lower,Fraction(upper,Q*W),mean

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('grid')
    args = parser.parse_args()
    lower,upper,mean = compute(args.grid)
    with localcontext() as ctx:
        ctx.prec=30
        for label,v in [('tail_mean_times_cutoff',mean),('lower',lower),('upper',upper),('width',upper-lower)]:
            print(label,v,Decimal(v.numerator)/Decimal(v.denominator))
