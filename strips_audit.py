"""Representation-independent numerical audit. The analytic proof does not need this script."""
from decimal import Decimal as D,getcontext
from collections import Counter
getcontext().prec=40
pi=D('3.141592653589793238462643383279502884')
a,b=D('0.41'),D('0.81')
f=[(0,a,D('.14'),D('1.999')),(a,b,D('1.44'),D('1.12')),(b,D(1),D('1.811'),D('.9055'))]
def radial(x,d):
    # Integrate the square of the cumulative ray profile, divided by r^2.
    # This bypasses the vector integrands and tangent bounds in the note.
    A=B=U=V=D(0)
    for x0,x1,h,g in (f if d==1 else f[::-1]):
        z,t=sorted([d*(x0-x),d*(x1-x)])
        if t<=0:continue
        z=max(z,D(0)); e=t-z
        u=A-z*h; v=B-z*g
        U+=e*h*h;V+=e*g*g
        if z>0:
            l=(t/z).ln()
            U+=u*u*e/(t*z)+2*h*u*l
            V+=v*v*e/(t*z)+2*g*v*l
        A+=e*h;B+=e*g
    r=1-x if d==1 else x
    if r>0:U+=A*A/r;V+=B*B/r
    return U/2,V/2
stat=Counter()
def prove(l,r,depth=0):
    if depth>27:raise ValueError(l,r)
    x=(l+r)/2
    h,g=radial(x,-1)
    u,v=radial(x,1)
    # For 0 <= f <= 2, |H_f(x+t)-H_f(x)| <= 4 t (1+log(1/t)).
    # On the common interval, each average changes by at most 2t/(x+t-s).
    w=x-l
    err=4*w*(1-w.ln())+D('1e-24')
    causal=max((2*h+g)/3,g if x<=b else 0)+err
    lower=h+u+g+v-4*err
    if 6*causal+96*D('1e-6')>=pi*pi*D('.9997') or 3*lower<=pi*pi*D('1.0004'):
        prove(l,x,depth+1);prove(x,r,depth+1)
    else:stat[depth]+=1
for l,r,_,_ in f:
    prove(l,r)
print('independent check:',sum(stat.values()),'leaves, deepest',max(stat),'PASS')
