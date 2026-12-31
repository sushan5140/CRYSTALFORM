"""Sharp critical fractions. All sign decisions are outward integer intervals."""
from fixed import *
from itertools import product
from pathlib import Path
import json,sys
h=Q(1,10)
def row(s,m,B=False,j=0,x=-2):
 ans=[I(1 if not j else 0)]+[I(0)]*m
 for off in ([-1,Q('-.5')] if B else [0,2]):
    t=I(s)+off;e=exp(x*t-t*t/2)
    for k in range(m):
        val=ip(t,k)
        u=k*ip(t,k-1) if k else 0
        if j==1:val=u-(2+t)*val
        if j==2:val=(k*(k-1)*ip(t,k-2) if k>=2 else 0)-2*(2+t)*u+((2+t)*(2+t)-1)*val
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
def wrons(nodes,m):
 # Remove one column for the constant row. Factor out exp(x*sum bases).
 base=[I('-.9')]+nodes
 checks=[]
 Z=[t+bit*(2 if k else Q('.5')) for k,t in enumerate(base) for bit in (0,1)]
 E=[exp(-t*t/2-Q('1.5')*t) for t in Z]
 gaps=[[t-v for v in Z] for t in Z]
 @memo
 def vand(j):
    if len(j)==1:return E[j[0]]
    r=j[-1];v=vand(j[:-1])*E[r]
    for b in j[:-1]:v=v*gaps[r][b]
    return v
 @memo
 def series(J):
    C=[0]*(len(J)+1);D=[0]*(len(J)+1)
    for bits in product([0,1],repeat=len(J)):
        v=vand(tuple(2*t+b for t,b in zip(J,bits)))
        if J[0]==0 and bits[0]:D[sum(bits)-1]+=v
        else:C[sum(bits)]+=v
    return C,D
 @memo
 def wr(ids):
    k=len(ids)-1
    terms=[]
    for j,i in enumerate(ids):
        J=ids[:j]+ids[j+1:]
        C,D=series(J)
        for ar,inc in [(C,0),(D,Q('.5'))]:
            for l,val in enumerate(ar):
                if isinstance(val,I):terms.append((val*(-1)**(j+k),2*l+inc-base[i]))
    N=146
    poly=[I(0)]*(N+1);tail=I(0)
    for v,t in terms:
        for l in range(N+1):
            poly[l]+=v;v=v*t/(l+1)
        assert abs(t)<27
        tail+=2*abs(v)*Q(1,2**(N+1))
    # Taylor enclosure in shifted detector coordinate
    change=m==10 and len(ids)==m+2
    deriv=[v*j for j,v in enumerate(poly)][1:]
    def check(l,r,n):
        a=horner(poly,I(l,r))
        if a>tail:return 1
        if change:
            if a< -tail:return 1
            if horner(deriv,I(l,r))< -tail*400:return 1
        assert n<22 and (change or not a< -tail),(m,ids,l,r,a,tail)
        c=(l+r)/2
        return check(l,c,n+1)+check(c,r,n+1)
    if change:
        assert horner(poly,I('-.5'))>tail and horner(poly,I('.5'))< -tail
    checks.append(check(-Q('.5'),Q('.5'),0))
 ids=tuple(range(1,m+2))
 for i in range(m+1):
    sub=ids[:i]+ids[i+1:]
    for j in range(2,m+1):wr(sub[:j])
    if m==10:wr((0,)+sub)

 wr(ids);wr((0,)+ids)
 # Bound total variation using endpoint configurations.
 def endpoint(k):
    def get(y,b=False):return row(y,k,b,x=-2)+row(y,m-k,b,x=-1)[1:]
    a=[list(t) for t in zip(*[get(y) for y in nodes],get(h,True))]
    for i in range(m+1):
        j=max(range(i,m+1),key=lambda j:abs(a[j][i]).l)
        a[i],a[j]=a[j],a[i]
        a[i]=[q/a[i][i] for q in a[i]]
        for j in range(m+1):
            if j!=i:a[j]=[u-a[j][i]*v for u,v in zip(a[j],a[i])]
    return [t[-1] for t in a]
 left=endpoint(m)
 if m==10:
    for k in range(m):
        assert sum(map(abs,endpoint(k)))<sum(map(abs,left))
 else:
    for i,(c,d) in enumerate(zip(left,endpoint(0))):
        assert (-1)**i*c>abs(d),(m,i,c,d)
 vand.cache_clear()
 return [len(checks),sum(checks)]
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
    E=[exp(-2*t-t*t/2)]
    for i in range(1,n+1):E.append((-(2+t)*E[-1]-(E[-2] if i>1 else 0))/i)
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
 assert enclose(w,0,h,True,1)<0
 p=1/score(w,h,True)
 assert 0<p<I('.1')
 # Opposing B obstruction must also be overcome on the same design
 for n in [1,2,4,8,16,32,64]:
    A=hull(enclose(z,Q(i,8),Q(i+1,8)) for i in range(8))
    b=hull(enclose(z,h*i/n,h*(i+1)/n,True) for i in range(n))
    if ((1-p)*b+p*A).l>b.u and A.l>b.u:break
 else:raise AssertionError((m,A,b,p))
 print('jet',m,p,cnt, file=sys.stderr,flush=True)
 c=wrons(s,m) if m<=12 else None
 return dict(status="sharp" if c else "sufficient",bins=m,scale=S,threshold=p.show(),nodes=[t.show() for t in s],derivative_pieces=cnt,determinants_and_leaves=c)
if __name__=='__main__':
 out=[]
 for line in Path(__file__).with_name('nodes.txt').read_text().splitlines():
    m,*a=line.split();m=int(m)
    if not sys.argv[1:] or str(m) in sys.argv[1:]:out.append(verify(m,[I(s) for s in a]))
 print(json.dumps(out,indent=2))

