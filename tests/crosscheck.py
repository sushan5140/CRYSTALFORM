"""Optional SciPy reference. Compare physical mixture LPs against signed search.
Run from a source checkout with python -m tests.crosscheck.
"""
from random import Random
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from crystalform import analyze, verify


def matrix(pattern):
    lo,hi=map(F,pattern["shifts"])
    return [{x+t:F(v) for x,v in pattern["lines"]} for t in
            (F(i,4) for i in range(int(4*lo),int(4*hi)+1))]


def check(a,b):
    # Half-integral endpoints. Quarter-step sampling includes an interior
    # representative and each endpoint in every residue cell for this suite.
    x,y=matrix(a),matrix(b)
    columns=x+y+y
    n=len(x)
    k=n+len(y)
    pos=sorted(set().union(*columns))
    A=[[float(d.get(z,0))*(1 if j<k else -1) for j,d in enumerate(columns)] for z in pos]
    A.extend([[int(j<k) for j in range(len(columns))],[int(j>=k) for j in range(len(columns))]])
    c=[-int(i<n) for i in range(len(columns))]
    result=linprog(c,A_eq=np.asarray(A),b_eq=[0]*len(pos)+[1,1],method="highs")
    if not result.success:
        raise RuntimeError(result.message)
    return min(0.5,-result.fun)


def run():
    rng=Random(2718)
    hits=0
    def pattern():
        positions=sorted(rng.sample(range(5),rng.randint(1,3)))
        weights=[rng.randint(1,3) for _ in positions]
        t=rng.randint(-2,1)
        return {"lines":[[x,str(F(y,sum(weights)))] for x,y in zip(positions,weights)],
                "shifts":[str(F(t,2)),str(F(t+rng.randint(0,4),2))]}
    for i in range(150):
        model={"A":pattern(),"B":pattern()}
        result=analyze(model,"1/8")
        for x,y in (("A","B"),("B","A")):
            ref=check(model[x],model[y])
            entry=result[x]
            if abs(float(F(entry["max_share"]))-ref)>1e-8:
                raise RuntimeError((model,ref,entry))
            if "witness" in entry:
                verify(entry["witness"])
                hits+=1
    print(f"PASS 300 directions, 150 models, {hits} witnesses at 1/8, tolerance 1e-8")


if __name__=="__main__":
    run()
