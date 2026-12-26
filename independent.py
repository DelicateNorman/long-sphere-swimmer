"""Independent finite tests in arm-length coordinates and finite-amplitude cycles."""
import numpy as np
from scipy.linalg import eigh,solve_toeplitz
from functools import lru_cache
from pathlib import Path
import json
alpha=1/8

def need(ok):
    if not ok:raise ArithmeticError('independent check failed')

def mobility(n,d,y):
    pos=np.arange(n)+np.r_[0,np.cumsum(y)]
    r=(pos[:,None]-pos[None,:])*np.sign(np.subtract.outer(np.arange(n),np.arange(n)))+np.eye(n)
    m=alpha*(1/r-d/r**3)
    np.fill_diagonal(m,1.)
    return m

def displacement(n):
    return np.tri(n,n-1,-1)

def solve(n,d):
    B=displacement(n)
    def connection(y):
        w=np.linalg.solve(mobility(n,d,y),np.ones(n))
        return -(w@B)/w.sum()
    A=connection(np.zeros(n-1))
    G=B+A[None,:]
    W=G.T@np.linalg.solve(mobility(n,d,np.zeros(n-1)),G)
    F=np.array([connection(1j*1.e-22*v).imag/1.e-22 for v in np.eye(n-1)])
    vals,vec=eigh(1j*(F-F.T)/2,W,subset_by_index=[n-2,n-2])
    return vals[-1],vec[:,-1]

def cycle(n,d,x,h):
    R=displacement(n)
    A=B=0.
    for t in np.linspace(0,2*np.pi,128,endpoint=False):
        z=h*x*np.exp(1j*t)
        Y=-R@z.imag
        M=mobility(n,d,z.real)
        w=np.linalg.solve(M,np.ones(n))
        U=-(w@Y)/w.sum()
        f=np.linalg.solve(M,Y+U)
        A+=U
        B+=f@Y
    return abs(A/B)

def check():
    data=json.loads(Path('brackets.json').read_text())
    for n,model,l,h,den in data:
        d=0 if model=='Oseen' else 1/216
        value,x=solve(n,d)
        need(l<den*value<h)
        if n in (6,12):
            errors=[abs(cycle(n,d,x,e)-value) for e in (.05,.025,.0125)]
            need(errors[0]>3.9*errors[1] and errors[1]>3.9*errors[2] and errors[2]<1e-5)
    print(len(data),'complex-step arm calculations in the certified brackets')
    print('four finite-stroke tests at three amplitudes show quadratic convergence')
    for model,d in [('Oseen',0),('RPY',1/216)]:
        n=1000
        r=np.arange(1,n+1,dtype=float)
        v=alpha*(1/r-d/r**3)
        pred=solve_toeplitz(np.r_[1,v[:-1]],v)
        w=solve_toeplitz(np.r_[1,v],np.ones(n+1))
        need(pred.min()>0 and pred.sum()<1)
        rel=np.r_[1,1+np.cumsum(pred[::-1]-pred)]
        need(np.max(np.abs(w/w[0]-rel))<1e-11)
    print('two 1001-sphere end profiles agree with prediction sums to < 1e-11')

if __name__=='__main__':check()
