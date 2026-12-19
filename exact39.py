"""Exact fixed-total checks for activated random walk on a cycle.

No external packages. Run with Python 3.10 or later, without -O.
A positive entry denotes active particles, -1 a sleeper, and 0 a hole.
We solve for expected visits (unweighted and weighted by the initial
count at 0), rather than condition on a duration or discard long runs.
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter
import csv
import sys


def moves(state, reverse, p, q):
    order = range(len(state))
    i = next(i for i in (reversed(order) if reverse else order) if state[i] > 0)
    # Rate p/q for sleep. Include ineffective instructions.
    t = list(state)
    if t[i] == 1:
        t[i] = -1
    yield i, tuple(t), 2*p
    for direction in (-1, 1):
        j = (i+direction) % len(state)
        t = list(state)
        t[i] -= 1
        t[j] = abs(t[j])+1
        yield i, tuple(t), q


def solve(A, Y):
    # Classical exact Gaussian elimination on rational rows.
    # The transient chain has finite lifetime, so I-P is a nonsingular
    # M-matrix. We also verify the full original system after the solve.
    n = len(A)
    B = [[F(x) for x in a+y] for a,y in zip(A,Y)]
    for i in range(n):
        u = B[i][i]
        assert u > 0
        B[i][i:] = [z/u for z in B[i][i:]]
        supp = [j for j in range(i, len(B[i])) if B[i][j]]
        for k in range(n):
            if i != k and B[k][i]:
                h = B[k][i]
                for j in supp:
                    B[k][j] -= h*B[i][j]
    V = [r[n:] for r in B]
    for i in range(n):
        for w,v in enumerate(Y[i]):
            assert sum(a*r[w] for a,r in zip(A[i],V) if a) == v
    return V


def exact(L, N, p, q, reverse):
    D = 2*(p+q)
    prob = Counter(tuple(t.count(i) for i in range(L))
                   for t in product(range(L), repeat=N))
    assert sum(prob.values()) == L**N
    states = list(prob)
    idx = {s:i for i,s in enumerate(states)}
    # Python list iteration includes the newly appended transient states.
    arcs = []
    for s in states:
        out = tuple(moves(s, reverse, p, q))
        assert sum(w for _,_,w in out) == D
        for i,t,w in out:
            assert sum(map(abs,t)) == N and w > 0
            if max(t)>0 and t not in idx:
                idx[t] = len(states)
                states.append(t)
        arcs.append(out)
    n = len(states)
    A = [[0]*n for _ in range(n)]
    Y = []
    for j,s in enumerate(states):
        A[j][j] += D
        for i,t,w in arcs[j]:
            if t in idx:
                A[idx[t]][j] -= w
        Y.append([D*prob[s], D*prob[s]*s[0]])
    V = solve(A, Y)
    exits = [Counter(),Counter()]
    jump = [[F(0) for _ in range(L)] for _ in range(2)]
    for j,out in enumerate(arcs):
        for u in range(2):
            wt = V[j][u]/(D*L**N)
            assert wt >= 0
            jump[u][out[0][0]] += wt*2*q
            for i,t,w in out:
                if t not in idx:
                    assert max(t)<=0
                    exits[u][t] += wt*w
    r = F(N,L)
    assert sum(exits[0].values()) == 1 and sum(exits[1].values()) == r
    assert len(set(jump[0])) == 1
    XX = [F(N*(N-1),L*L)+r*(i == 0) for i in range(L)]
    XY = [sum(-s[i]*v for s,v in exits[1].items()) for i in range(L)]
    YY = [sum(s[0]*s[i]*v for s,v in exits[0].items()) for i in range(L)]
    h = jump[1]
    for i in range(L):
        assert sum(-s[i]*v for s,v in exits[0].items()) == r
        assert 2*(XY[i]-XX[i]) == h[i-1]-2*h[i]+h[(i+1)%L]
        assert all(a[i] == a[-i] for a in (XX, XY, YY, h))
    assert all(sum(a) == r*N for a in (XX,XY,YY))
    def bil(a,I,J):
        return sum(a[(j-i)%L] for i in I for j in J)
    def interval(z,w):
        return [(z+i)%L for i in range(w)]
    rows = []
    pairs = 0
    for d in range(1,L+1):
        I = interval(0,d)
        v0 = bil(XX,I,I) - (d*r)**2
        assert v0 == N*F(d,L)*(1-F(d,L))
        v1 = bil(YY,I,I) - (d*r)**2
        cov = bil(XY,I,I)-bil(XX,I,I)
        err = bil(YY,I,I)-2*bil(XY,I,I)+bil(XX,I,I)
        assert err >= 0 and v1-v0 == 2*cov+err
        rows.append((d,v0,v1,cov,err,h[0],h[d%L],jump[0][0]))
        for z in range(L):
            for w in range(1,L+1):
                J = interval(z,w)
                edge = h[(z-d)%L] - h[z] - h[(z+w-d)%L] + h[(z+w)%L]
                # Check absolute indices independently below.
                correct = sum(h[(z-1-i)%L]-h[(z-i)%L]
                              -h[(z+w-1-i)%L]+h[(z+w-i)%L] for i in I)
                assert edge == correct == 2*(bil(XY,I,J)-bil(XX,I,J))
                assert bil(XX,I,J)-r*r*d*w == N*(F(len(set(I)&set(J)),L)-F(d*w,L*L))
                assert bil(YY,I,J)-r*r*d*w == sum(
                    sum(-s[i] for i in I)*sum(-s[i] for i in J)*v
                    for s,v in exits[0].items()) - r*r*d*w
                pairs += 1
    return rows, pairs, (jump,exits)


def main():
    assert __debug__
    wr = csv.writer(sys.stdout,lineterminator="\n")
    wr.writerow("L N p q length variance_X variance_Y covariance_X_D second_D h0 h_length mean_jumps_per_site".split())
    count = pairs = 0
    for L in range(3,7):
        for N in (2,3):
            if N >= L:
                continue
            for p,q in ((1,2),(1,1),(2,1)):
                a = exact(L,N,p,q,False)
                b = exact(L,N,p,q,True)
                assert a == b
                for row in a[0]:
                    wr.writerow((L,N,p,q)+row)
                count += 1
                pairs += a[1]
    print("cases",count,"ordered interval pairs up to rotation per schedule",pairs,file=sys.stderr)


if __name__ == "__main__":
    main()
