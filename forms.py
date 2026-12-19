"""Check the covariance form at every mode and the dilute sample grid.

Python 3.10+, no third-party modules. Exact arithmetic is used up through
the sign test. Simulation summaries use decimal output and floating point.
"""

from collections import defaultdict
from csv import DictReader, writer
from fractions import Fraction as F
from math import isfinite, sqrt
from pathlib import Path
import sys


def read(name):
    root = Path(__file__).resolve().parent
    with (root / name).open(newline="", encoding="utf-8") as f:
        yield from DictReader(f)


def forms():
    values = defaultdict(dict)
    for row in read("exact39.csv"):
        key = tuple(int(row[k]) for k in ("L","N","p","q"))
        d = int(row["length"])
        assert d not in values[key]
        values[key][d] = F(row["variance_X"]) - F(row["variance_Y"])
    pivots = 0
    assert len(values)==21
    for (L,N,p,q),A in values.items():
        assert set(A) == set(range(1,L+1)) and A[L]==0
        A[0] = F(0)
        B = [A[1]]+[(A[x-1]+A[x+1]-2*A[x])/2 for x in range(1,L)]
        assert sum(B)==0 and B[0]==F(N*(N-1),L*L)
        assert all(B[x]==B[-x] for x in range(L))
        assert all(A[d]==sum(B[(i-j)%L] for i in range(d) for j in range(d))
                   for d in range(1,L+1))
        # Subtract the last weight from all coordinates to set it to zero.
        C = [[B[(i-j)%L] for j in range(L-1)] for i in range(L-1)]
        for i in range(L-1):
            assert C[i][i]>0
            pivots+=1
            for j in range(i+1,L-1):
                for h in range(i+1,L-1):
                    C[j][h] -= C[j][i]*C[i][h]/C[i][i]
    print("Exact strictly positive forms modulo constants",len(values),
          "positive pivots",pivots,file=sys.stderr)


def main():
    assert __debug__
    forms()
    groups = {(n,p,q) for n in (4,8,16,32,64) for p,q in ((1,2),(1,1),(2,1))}
    target = {(n,p,q,d) for n,p,q in groups for d in (1,2,4,8,16,32,64,128)}
    counts = {}
    seen = set()
    out = writer(sys.stdout, lineterminator="\n")
    out.writerow(("L","N","p","q","length","trials","factor","coefficient",
                  "estimate","se","residual"))
    for row in read("dilute.csv"):
        assert all(isfinite(float(v)) for v in row.values())
        L,N,p,q,d,trials,seed,m = (int(row[k]) for k in
            ("L","N","p","q","length","trials","seed","replays"))
        assert L==256 and N*(p+q)<L*p
        assert trials*N==4194304 and m==64
        assert (N,p,q,d) in target and (N,p,q,d) not in seen
        seen.add((N,p,q,d))
        group = (N,p,q)
        if group not in counts:
            counts[group] = (seed,trials,m)
        assert counts[group] == (seed,trials,m)
        vals = {k:float(v) for k,v in row.items()}
        assert abs(vals["gap"]-2*vals["mixed"]-vals["d2"]) < 1e-8
        assert abs(vals["gap"]+vals["initial"]-vals["final"]) < 1e-8
        assert vals["net2"]<=vals["gross2"]+1e-12 and vals["d2"]>=0
        a = 1+p/q-sqrt((p/q)*(p/q+2))
        coefficient = sum((1+(1+a)*i)*a**i for i in range(d))
        assert 1 <= coefficient <= 1+q/p+1e-10
        factor = N*(N-1)/L**2
        est = -vals["gap"]/factor
        se = vals["gap_se"]/factor
        assert se>0 and (d!=1 or abs(vals["final"]-(N/L)*(1-N/L))<1e-11)
        out.writerow((L,N,p,q,d,trials)+tuple(format(x,".12g") for x in
                     (factor,coefficient,est,se,est-coefficient)))
    assert seen==target and set(counts)==groups
    assert len({v[0] for v in counts.values()})==len(groups)
    print("Dilute groups, rows, trials, replays",len(groups),len(seen),
          sum(v[1] for v in counts.values()),sum(v[2] for v in counts.values()),
          file=sys.stderr)


if __name__=="__main__":
    main()
