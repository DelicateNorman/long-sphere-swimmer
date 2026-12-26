"""Certified small-stroke efficiency brackets for two pair models."""
from flint import arb as B,arb_mat as Matrix,ctx
from pathlib import Path
from functools import lru_cache
import json,sys
ctx.prec=448
alpha=B(1)/8

def need(ok):
    if not ok:raise ValueError('invalid or inconclusive efficiency certificate')

def read(path):
    return json.loads(Path(path).read_text())

@lru_cache(None)
def data(n,model):
    d=B(1)/216 if model=='RPY' else B(0)
    distances=[B(1)]+[alpha/B(k)*(1-d/B(k)**2) for k in range(1,n)]
    slopes=[B(0)]+[(1-3*d/B(k)**2)/B(k)**2 for k in range(1,n)]
    M=Matrix([[distances[abs(i-j)] for j in range(n)] for i in range(n)])
    T=Matrix([[slopes[abs(i-j)]*(1 if i>j else -1) for j in range(n)] for i in range(n)])
    u=M.solve(Matrix([[1]]*n))
    F=T*u
    D=sum(u[i,0] for i in range(n))
    need(D>0)
    A=M*Matrix([[u[i,0]*T[i,j] if j!=i else F[i,0] for j in range(n)] for i in range(n)])
    # Use successive force differences to remove net force.
    R=Matrix([[int(i==j)-int(i==j+1) for j in range(n-1)] for i in range(n)])
    G=R.transpose()*M*R
    J=R.transpose()*(A-A.transpose())*R/2
    return D,G,J*G.solve(J)

def sign(X):
    a=X.tolist()
    for k in range(len(a)):
        p=a[k][k]
        if p<0:return -1
        need(p>0)
        for i in range(k+1,len(a)):
            t=a[i][k]/p
            for j in range(k+1,i+1):
                a[i][j]-=t*a[j][k]
    return 1

def check(row,verbose=False):
    need(type(row) is list and len(row)==5)
    n,model,l,h,den=row
    need(model in ('RPY','Oseen') and all(type(v) is int for v in (n,l,h,den)))
    need(3<=n<=128 and 0<l<h and den>0)
    D,G,K=data(n,model)
    for y,expected in [(l,-1),(h,1)]:
        q=D*y/(alpha*den)
        need(sign(G*(q*q)+K)==expected)
    if verbose:print(n,model,'between',l,'and',h,'over',den)
    return True

if __name__=='__main__':
    rows=read(sys.argv[1] if len(sys.argv)>1 else 'brackets.json')
    need(type(rows) is list and rows)
    for row in rows:check(row,True)
