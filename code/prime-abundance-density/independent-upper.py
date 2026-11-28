"""Upper bound built from an ungrouped upper-rounded middle-prime distribution."""
import array
from fractions import Fraction as F
from math import isqrt,prod
from pathlib import Path
import sys

R,P,CAP,Q=12000000,2000000,2400000,1<<56
SMALL=(2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61)
def ceil(x):
    return -(-x.numerator//x.denominator)
def proof(path):
    mid=array.array('Q')
    with Path(path).open('rb') as f:
        mid.fromfile(f,CAP+1)
        assert f.read(1)==b''
    if sys.byteorder!='little':
        mid.byteswap()
    assert mid[0]==Q and all(b<=a for a,b in zip(mid,mid[1:]))
    assert tuple(i for i in range(2,62) if all(i%d for d in range(2,isqrt(i)+1))) == SMALL
    small_mean_bound=sum(ceil(F(61*10**9,i*i)) for i in range(62,61001)
                         if all(i%d for d in range(2,isqrt(i)+1)))/F(10**9)+F(61,61000)
    assert small_mean_bound<F(1,4)
    mid_cap=ceil(Q*F(3,8)**26)
    cutoff_window=8*P//30030*30030
    sieve=bytearray(b'\x01')*(cutoff_window+1)
    sieve[:2]=b'\x00\x00'
    for p in range(2,isqrt(cutoff_window)+1):
        if sieve[p]:
            sieve[p*p::p]=bytes((cutoff_window-p*p)//p+1)
    finite=F(0)
    for start in range(P,cutoff_window,P//16):
        end=min(start+P//16,cutoff_window)
        finite+=F(P*sieve.count(1,start+1,end+1),start**2)
    assert sum(1 for j in range(30030) if all(j%p for p in (2,3,5,7,11,13)))==5760
    beta=finite+P*(F(5760,cutoff_window**2)+F(5760,30030*cutoff_window))
    assert beta<F(1,10)
    # Exact pattern weights share the product of the small primes as denominator.
    cases=[(0,1)]
    for p in SMALL:
        shift=(R+p-1)//p
        cases=[(j,w*(p-1)) for j,w in cases]+[(j+shift,w) for j,w in cases]
    den=prod(SMALL)
    assert sum(w for j,w in cases)==den
    last=48*(R//P)
    outside_low=sum(w for j,w in cases if j<R-last-CAP)
    outside_high=sum(w for j,w in cases if j>=R)
    base=outside_low*mid_cap+outside_high*Q
    active=[(j,w) for j,w in cases if R-last-CAP<=j<R]
    def finite_upper(k):
        num=base+sum(w*(Q if k-j<=0 else mid[k-j] if k-j<=CAP else mid_cap)
                     for j,w in active)
        return F(num,Q*den)
    b0=F(1)
    upper=F(0)
    for d in range(1,last+1):
        x=F(d*P,R)
        # e^x >= (1+x/128)^128. Round the tail bound upward to scale Q.
        bound=min(F(1),F(1,10)/x,F(1,4)/((1+x/128)**128-1))
        b=F(ceil(Q*bound),Q)
        assert b<=b0
        upper+=(b0-b)*finite_upper(R-d)
        b0=b
    upper+=b0
    return upper
if __name__=='__main__':
    v=proof(sys.argv[1])
    print('independent upper',v,'outward decimal',F(ceil(v*10**12),10**12))
    assert v<F(4202,100000)
