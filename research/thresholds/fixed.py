"""Rational intervals and second derivatives. No float decisions."""
from fractions import Fraction as Q
from math import isqrt,factorial
from functools import lru_cache
memo=lru_cache(None)
if not __debug__:raise RuntimeError("Assertions required")
S=10**136
class I:
 def __init__(self,x,y=None):
    if isinstance(x,I):self.l,self.u=x.l,x.u;return
    if type(x)==int and y is None:self.l=self.u=x*S;return
    if y is None:y=x
    self.l=Q(x)*S//1;self.u=-((-Q(y))*S//1)
    assert self.l<=self.u
 @staticmethod
 def raw(l,u):
    o=object.__new__(I);o.l=l;o.u=u;return o
 def __add__(self,t):
    t=I(t);return I.raw(self.l+t.l,self.u+t.u)
 __radd__=__add__
 def __neg__(self):return I.raw(-self.u,-self.l)
 def __sub__(self,t):return self+-t
 def __rsub__(self,t):return -self+t
 def __mul__(self,t):
    t=I(t);q=(self.l*t.l,self.u*t.l,self.l*t.u,self.u*t.u)
    return I.raw(min(q)//S,-((-max(q))//S))
 __rmul__=__mul__
 def rec(self):
    assert self.l*self.u>0
    return I.raw(S*S//self.u,-((-S*S)//self.l))
 def __truediv__(self,t):
    return self*I(t).rec()
 def __rtruediv__(self,t):return self.rec()*t
 def __lt__(self,t):return self.u<I(t).l
 def __gt__(self,t):return self.l>I(t).u
 def __abs__(self):return I.raw(max(self.l,-self.u,0),max(self.u,-self.l))
 def __repr__(self):return str([self.l/S,self.u/S])
 def mid(self):return Q(self.l+self.u,2*S)
 def rad(self):return Q(self.u-self.l,2*S)
 def show(self):return [str(self.l),str(self.u)]
def ip(x,n):
 v=I(1)
 for _ in range(n):v=v*x
 return v
def hull(L):
 a=list(L);return I.raw(min(x.l for x in a),max(x.u for x in a))
@memo
def exp1(n):
 assert abs(n)<=15*S
 x=I.raw(n,n)/64
 t=I(1)
 for j in range(83,0,-1):t=1+x*t/j
 assert Q(1,4)**84*2/factorial(84)<Q(1,10**135)
 t=t+I.raw(-10,10)
 for _ in range(6):t=t*t
 return t
def exp(t):
 t=I(t);return I.raw(exp1(t.l).l,exp1(t.u).u)
