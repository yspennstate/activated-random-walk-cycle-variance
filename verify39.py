"""Cross-check the cycle tables and the two-particle formula. No packages."""
import csv
from fractions import Fraction as F
from collections import defaultdict
from math import isfinite
from pathlib import Path


def single(L,p,q):
    # Solve (2(p+q)I-qA) k = 2p delta_0 by exact elimination.
    a = [[F(2*(p+q)*(i==j)-q*((i-j)%L in (1,L-1))) for j in range(L)]
         + [F(2*p*(i==0))] for i in range(L)]
    for i in range(L):
        u = a[i][i]
        assert u>0
        a[i] = [z/u for z in a[i]]
        for j in range(L):
            if j!=i:
                a[j] = [x-a[j][i]*y for x,y in zip(a[j],a[i])]
    k = [r[-1] for r in a]
    assert sum(k)==1 and min(k)>0
    assert all(2*(p+q)*k[i]-q*(k[i-1]+k[(i+1)%L]) == 2*p*(i==0)
               for i in range(L))
    return k


def relative(L,p,q):
    k = single(L,p,q)
    kk = [sum(k[x]*k[(y-x)%L] for x in range(L)) for y in range(L)]
    u = k[0] - kk[0]
    assert u>0
    g = [1+(a-b)/u for a,b in zip(kk,k)]
    assert g[0]==0 and sum(g)==L and min(g)==0
    return g


def main():
    assert __debug__
    root = Path(__file__).resolve().parent
    a = {}
    cases = defaultdict(set)
    pairs = 0
    for row in csv.DictReader((root/'exact39.csv').read_text().splitlines()):
        z = {k:F(v) for k,v in row.items()}
        L,N,p,q,d = key = tuple(int(z[k]) for k in ('L','N','p','q','length'))
        assert key not in a
        a[key]=z
        assert z['covariance_X_D']==z['h_length']-z['h0']
        assert z['variance_X']==N*F(d,L)*(1-F(d,L))
        assert z['variance_Y']==z['variance_X']+2*z['covariance_X_D']+z['second_D']
        cases[key[:4]].add(d)
        if N==2:
            g=relative(L,p,q)
            target = F(2,L**2)*sum(g[(i-j)%L]-1 for i in range(d) for j in range(d))
            assert target==z['variance_Y']-z['variance_X']
            pairs+=1
    assert len(cases)==21 and all(s==set(range(1,k[0]+1)) for k,s in cases.items())
    print("Exact cases, lengths, two-particle checks",len(cases),len(a),pairs)
    print("Anchored interval pairs per schedule",sum(k[0]**3 for k in cases))
    runs = {}
    trials = replay = small = large = 0
    stats = []
    zero = 0
    observed = set()
    for row in csv.DictReader((root/'cycle39.csv').read_text().splitlines()):
        z = {k:float(v) for k,v in row.items()}
        assert all(isfinite(v) for v in z.values())
        L,N,p,q,d = key = tuple(int(z[k]) for k in ('L','N','p','q','length'))
        assert key not in observed
        observed.add(key)
        assert abs(z['gap']-2*z['mixed']-z['d2'])<1.e-8
        assert abs(z['gap']-z['final']+z['initial'])<1.e-7
        assert z['d2']>=0 and z['net2']<=z['gross2']+1.e-12
        meta=tuple(int(z[k]) for k in ('trials','replays','seed'))
        if key[:4] not in runs:
            runs[key[:4]]=meta
            trials+=meta[0]
            replay+=meta[1]
            if L<10:
                small+=meta[0]
            else:
                large+=meta[0]
        assert runs[key[:4]]==meta and meta[1]==64
        if L>=10:
            assert N*(p+q)<L*p
            continue
        ref=a[key]
        values = dict(initial=ref['variance_X'],final=ref['variance_Y'],
                      mixed=ref['covariance_X_D'],d2=ref['second_D'],
                      gap=ref['variance_Y']-ref['variance_X'],
                      jumps=ref['mean_jumps_per_site'])
        for k,v in values.items():
            se=z[k+'_se']
            residual=abs(z[k]-float(v))
            if se==0:
                assert residual<1.e-10
                zero+=1
            else:
                assert se>0
                stats.append((residual/se,key,k))
    assert len(set(m[2] for m in runs.values()))==len(runs)==37
    assert len(observed)==177
    print("Path groups, path count, large, small, opposite-order replays",
          len(runs),trials,large,small,replay)
    print("Comparisons, zero standard error, positive standard error",
          len(stats)+zero,zero,len(stats))
    v,k,j=max(stats)
    print("Largest standardized discrepancy %.6f" % v,k,j)
    print("Diagnostics share trials and are not independent tests.")


if __name__=="__main__":
    main()
