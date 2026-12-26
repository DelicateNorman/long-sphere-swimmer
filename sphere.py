"""Direct cylindrical Stokes calculations for the translating ball."""
import sympy as q
r,z,a,d,t=q.symbols('r z a d t',positive=True)
R=q.sqrt(r*r+z*z)
A=3*a/(4*R)+a**3/(4*R**3)
B=3*a/(4*R)-3*a**3/(4*R**3)
U=A+B*z*z/R**2
V=B*r*z/R**2
P=3*a*z/(2*R**3)
def zero(s):
    if q.simplify(s)!=0:raise ArithmeticError('nonzero identity')
def lap(s):
    return s.diff(z,2)+s.diff(r,2)+s.diff(r)/r
zero(V.diff(r)+V/r+U.diff(z))
zero(lap(U)-P.diff(z))
zero(lap(V)-V/r**2-P.diff(r))
zero(U.subs(a,R)-1)
zero(V.subs(a,R))
tau=(U.diff(r)+V.diff(z))
zero(((2*V.diff(r)-P)*r+tau*z).subs(a,R))
zero(((2*U.diff(z)-P)*z+tau*r).subs(a,R)+q.Rational(3,2))
u=q.simplify(U.subs(r,0))
w=q.simplify(P.diff(z).subs(r,0))
zero(w+3*a/z**3)
zero(u+a*a*w/6-3*a/(2*z)+a**3/z**3)
zero(u.diff(z,2)-3*a/z**3*(1-2*a*a/z**2))
print('translating sphere, surface traction, receiving average and axial curvature checked')
x=1/t-d/t**3
zero((1/x).diff(t,2)-2*d*t*(3*d+t*t)/(t*t-d)**3)
zero(q.log(x).diff(t,3)+2*(t**6-15*d*t**4+9*d*d*t*t-3*d**3)/(t**3*(t*t-d)**3))
for delta in [0,q.Rational(1,216)]:
    def f(k):return q.Rational(1,8)*(1-delta/k**2)/k
    if 2/f(1)-1/f(2)>q.Rational(1,2):raise ArithmeticError('endpoint ratio')
print('derivative identities and endpoint constants checked')
