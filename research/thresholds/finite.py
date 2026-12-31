"""Sharp integrated thresholds of orders 13 to 16."""
from threshold import *
import threshold as left,right,subprocess,tempfile
from itertools import groupby
here=Path(__file__).resolve().parent
def certify(m,le,exe):
 src=left if le else right
 data=next(t for t in (here/('nodes.txt' if le else 'right.txt')).read_text().splitlines() if t.startswith(str(m)+' '))
 args=[I(t) for t in data.split()[1:]]
 jet=src.verify(m,args)
 nodes,w=src.root(m,args[:2*m])
 base=[I('-.9')]+nodes
 Z=[t+bit*(2 if k else Q('.5')) for k,t in enumerate(base) for bit in (0,1)]
 E=[exp(-t*t/2-Q('1.5')*t) for t in Z]
 g=[t-v for j,t in enumerate(Z) for i,v in enumerate(Z) if j!=i]
 proc=subprocess.Popen([exe],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
 print(len(Z),S,*[k for v in E+g for k in v.show()],file=proc.stdin,flush=True)
 @memo
 def series(J):
    print(len(J),*J,file=proc.stdin,flush=True)
    vals=list(map(int,proc.stdout.readline().split()))
    assert len(vals)==4*(len(J)+1)
    a=[I.raw(v*S//(1<<512),-((-w*S)//(1<<512))) for v,w in zip(vals[::2],vals[1::2])]
    return a[:len(J)+1],a[len(J)+1:]
 @memo
 def corner(xs):
    def get(y,b=False):
        return [I(1)]+sum([row(y,len(list(q)),b,x=x)[1:] for x,q in groupby(xs)],[])
    a=[list(t) for t in zip(*[get(y) for y in nodes],get(h,True))]
    for i in range(m+1):
        j=max(range(i,m+1),key=lambda j:abs(a[j][i]).l)
        a[i],a[j]=a[j],a[i]
        a[i]=[q/a[i][i] for q in a[i]]
        for j in range(m+1):
            if j!=i:a[j]=[u-a[j][i]*v for u,v in zip(a[j],a[i])]
    return [t[-1] for t in a]
 L=corner((-2,)*m);R=corner((-1,)*m)
 tv=lambda c:sum(map(abs,c))
 win=L if le else R
 assert all(((-1)**(i+(m in [14,16])))*v>0 for i,v in enumerate(win))
 assert abs((1+tv(win))*I.raw(*map(int,jet["threshold"]))-2)<I('1e-30')
 if m==13:
    x=Q('-1.6')
    cands=[corner(tuple(sorted([v]+[a]*j+[b]*(m-1-j)))) for v in ([-2,x] if le else [-2,-1]) for j in range(m) for a,b in ([(-2,-1)] if le else [(x,-1)])]
    if le:
        for c in cands:
            if c is not L:assert all(abs(u)<abs(v) for u,v in zip(c,L))
    else:
        for c in cands:
            if c is not R:assert tv(c)<tv(R)
 elif m==15:
    for j in range(1,m+1):assert tv(corner((-2,)*j+(-1,)*(m-j)))<tv(R)
 else:
    assert all(abs(u)<abs(v) for u,v in zip(L,R))
 checks=[]
 ids=tuple(range(1,m+2))
 N=172
 @memo
 def wr(tup,shift=0):
    k=len(tup)-1
    terms=[]
    for j,i in enumerate(tup):
        J=tup[:j]+tup[j+1:]
        C,D=series(J)
        for ar,inc in [(C,0),(D,Q('.5'))]:
            for l,val in enumerate(ar):
                if val.l or val.u:terms.append((val*(-1)**(j+k),2*l+inc-base[i]+(base[0]-base[shift] if shift else 0)))
    lo=[0]*(N+1);hi=[0]*(N+1);tail=0
    for v,t in terms:
        assert abs(t)<36
        a,b=v.l,v.u;u,d=t.l,t.u
        for l in range(N+1):
            lo[l]+=a;hi[l]+=b
            den=S*(l+1)
            if u>=0:
                a,b=(a*(u if a>=0 else d))//den,-((-b*(d if b>=0 else u))//den)
            elif d<=0:
                a,b=(b*(u if b>=0 else d))//den,-((-a*(d if a>=0 else u))//den)
            else:
                a,b=min(a*d,b*u)//den,-((-max(a*u,b*d))//den)
        tail+=2*max(abs(a),abs(b))
    return [I.raw(a,b)for a,b in zip(lo,hi)],I.raw(0,1+(tail>>(N+1)))

 @memo
 def test(tup,shift=0):
    poly,tail=wr(tup,shift)
    if shift:
        normal,err=wr(ids)
        factor=abs(L[shift-1])/2
        poly=[v+factor*u for v,u in zip(poly,normal)]
        tail+=err*factor
    change=len(tup)==m+2 and m in (13,15)
    deriv=[v*j for j,v in enumerate(poly)][1:]
    def check(l,r,n):
        a=horner(poly,I(l,r))
        if a>tail:return 1
        if change and (a< -tail or horner(deriv,I(l,r))< -tail*400):return 1
        assert n<26 and (change or not a< -tail),(m,le,tup,l,r,a,tail)
        c=(l+r)/2
        return check(l,c,n+1)+check(c,r,n+1)
    if change:
        assert horner(poly,I('-.5'))>tail and horner(poly,I('.5'))< -tail
    checks.append(check(-Q('.5'),Q('.5'),0))
 test(ids);test((0,)+ids)
 print("augmented",m,le,file=sys.stderr,flush=True)
 for i in range(m+1):
    sub=ids[:i]+ids[i+1:]
    for j in range(2,m+1):test(sub[:j])
    if m in (13,15):test((0,)+sub,i+1 if le else 0)
 proc.stdin.close();assert proc.wait()==0
 return dict(bins=m,edge="left" if le else "right",threshold=jet["threshold"],scale=S,
    sign_tests=len(checks),pieces=sum(checks),series=series.cache_info().currsize,corners=corner.cache_info().currsize,left=tv(L).show(),right=tv(R).show())
def run(tag,exe):return certify(int(tag[:2]),tag[-1]=='L',exe)
if __name__=='__main__':
 with tempfile.TemporaryDirectory() as d:
    exe=str(Path(d)/"vand")
    subprocess.run(['g++','-O3',str(here/'vand.cpp'),'-lgmpxx','-lgmp','-o',exe],check=True)
    from concurrent.futures import ProcessPoolExecutor
    tags=sys.argv[1:] or ['13L','13R','14R','15R','16R']
    with ProcessPoolExecutor(max_workers=3) as pool:results=list(pool.map(run,tags,[exe]*len(tags)))
    print(json.dumps(results,indent=2))
