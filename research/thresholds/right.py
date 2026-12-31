"""Right edge sufficient fractions. All sign decisions are outward integer intervals."""
from fixed import *
from itertools import product
from pathlib import Path
import json,sys
h=Q(1,10)
def row(s,m,B=False,j=0,x=-1):
 ans=[I(1 if not j else 0)]+[I(0)]*m
 for off in ([-1,Q('-.5')] if B else [0,2]):
    t=I(s)+off;e=exp(x*t-t*t/2)
    for k in range(m):
        val=ip(t,k)
        u=k*ip(t,k-1) if k else 0
        if j==1:val=u-(1+t)*val
        if j==2:val=(k*(k-1)*ip(t,k-2) if k>=2 else 0)-2*(1+t)*u+((1+t)*(1+t)-1)*val
        ans[k+1]+=e*val
 return ans
def dot(a,b):return sum(v*w for v,w in zip(a,b))
def root(m,y):
 n=2*m
 def evaluate(y):
    s=[I(0)]+y[:m-1]+[I(1)];w=y[m-1:]
    f=[];J=[]
    for j in [0,1]:
        for i in (range(m+1) if j==0 else range(1,m)):
            q=row(s[i],m,j=j);v=dot(w,row(s[i],m,j=j+1))
            f.append(dot(w,q)-(0 if j else (i+1)%2))
            J.append([v if l==i else I(0) for l in range(1,m)]+q)
    return f,J
 f,J=evaluate(y)
 # interval Gaussian elimination of a point Jacobian, then use a rational midpoint
 a=[r+[I(int(i==j)) for j in range(n)] for i,r in enumerate(J)]
 for k in range(n):
    i=max(range(k,n),key=lambda i:abs(a[i][k]).l)
    a[i],a[k]=a[k],a[i];d=a[k][k].rec()
    a[k]=[v*d for v in a[k]]
    for i in range(n):
        if i!=k:a[i]=[v-a[i][k]*q for v,q in zip(a[i],a[k])]
 R=[[I(t.mid()) for t in r[n:]] for r in a]
 rad=Q('1e-74')
 z=[t+I(-rad,rad) for t in y];_,jac=evaluate(z)
 for i,r in enumerate(R):
    norm=sum(abs(int(i==j)-dot(r,q)) for j,q in enumerate(zip(*jac)))
    assert norm<I('.5') and abs(dot(r,f))<rad/3,(m,i,norm,dot(r,f))
 return [I(0)]+z[:m-1]+[I(1)],z[m-1:]
def horner(poly,x):
 a=I(0)
 for v in reversed(poly):a=a*x+v
 return a
def score(w,s,B=False,j=0):return dot(w,row(s,len(w)-1,B,j))
def enclose(w,l,r,B=False,j=0):
 # Taylor coefficients by polynomial times exponential at the midpoint
 c=(l+r)/2;h=(r-l)/2;n=32
 v=[I(0)]*(n+1);v[0]=w[0]
 for b in ([-1,Q('-.5')] if B else [0,2]):
    t=I(c+b)
    P=[I(0)]*len(w)
    for a in reversed(w[1:]):
        P=[a+t*P[0]]+[P[k-1]+t*P[k] for k in range(1,len(P))]
    E=[exp(-t-t*t/2)]
    for i in range(1,n+1):E.append((-(1+t)*E[-1]-(E[-2] if i>1 else 0))/i)
    for i in range(n+1):v[i]+=dot(P,E[i::-1])
 assert h<=Q(1,16)
 # Cauchy on radius 1. |exp| <= exp(2.5), |argument| <= 4
 M=30*sum(abs(t)*4**i for i,t in enumerate(w[1:]))
 err=2*M*(n+1)**j*h**(n+1-j)
 return horner([v[k]*(factorial(k)//factorial(k-j)) for k in range(j,n+1)],I(-h,h))+I.raw(-err.u,err.u)
def verify(m,args):
 s,w=root(m,args[:2*m]); z=args[2*m:]
 assert all(b>a for a,b in zip(s,s[1:]))
 def signs(l,r,n=0):
    q=enclose(w,l,r,False,1)
    if abs(q)>0:return 1
    if abs(enclose(w,l,r,False,2))>0 and any(t>I(l) and t<I(r) for t in s[1:-1]):return 1
    assert n<16,(m,l,r,q)
    c=(l+r)/2
    return signs(l,c,n+1)+signs(c,r,n+1)
 cnt=sum(signs(Q(i,8),Q(i+1,8)) for i in range(8))
 if score(w,h,True)<0:w=[1-w[0]]+[-y for y in w[1:]]
 assert enclose(w,0,h,True,1)<0,(m,score(w,h,True),enclose(w,0,h,True,1))
 p=1/score(w,h,True)
 assert 0<p<I('.1')
 print('right',m,p,file=sys.stderr,flush=True)
 if score(z,0)<score(z,0,True):z=[-y for y in z]
 # Opposing B obstruction must also be overcome on the same design
 for n in [1,2,4,8,16,32,64]:
    A=hull(enclose(z,Q(i,8),Q(i+1,8)) for i in range(8))
    b=hull(enclose(z,h*i/n,h*(i+1)/n,True) for i in range(n))
    if ((1-p)*b+p*A).l>b.u and A.l>b.u:break
 else:raise AssertionError((m,A,b,p))
 print('jet',m,p,cnt, file=sys.stderr,flush=True)
 c=None
 return dict(status="sharp" if c else "sufficient",bins=m,scale=S,threshold=p.show(),nodes=[t.show() for t in s],derivative_pieces=cnt,determinants_and_leaves=c)
if __name__=='__main__':
 out=[]
 for line in Path(__file__).with_name('right.txt').read_text().splitlines():
    m,*a=line.split();m=int(m)
    if not sys.argv[1:] or str(m) in sys.argv[1:]:out.append(verify(m,[I(s) for s in a]))
 print(json.dumps(out,indent=2))

