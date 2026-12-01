#!/usr/bin/env sage -python
from sage.all import *
import sys
import itertools
import time

u,v=var('u v')
ring=ZZ
Zu=PolynomialRing(ring,"u")
Zv = PolynomialRing(ring, ['v'])
Zvu = PolynomialRing(Zv,['u'])
uu=Zvu.gen()
vv=Zv.gen()

@cached_function
def N(d1,d2):
    if d1==0 or d2==0:
        return uu**(d1+d2)
    else:
        return uu**(d1+d2)-uu**(d1+d2-1)+N(d1,d2-1)+N(d1-1,d2)

def lterm(P): #coefficient of the monomial of lowest degree in P
    return P[P.valuation()]

def lterm_monom(P): #returns ([u^min]P)*u^min
    gen=(P.parent()).gen()
    val=P.valuation()
    return P[val]*(gen**val)

def naive_convex_sum(P,Q): #naive formula for triangulation polynomial of PVQ
    lP=list(P)
    lQ=list(Q)
    return sum(N(d1,d2)*lP[d1]*lQ[d2] for d1 in range(1,len(lP)) for d2 in range(1,len(lQ)))

def naive_convex_sum_self(P): #naive formula for triangulation polynomial of PVP
    lP=list(P)
    return sum(N(d1,d2)*lP[d1]*lP[d2] for d1 in range(1,len(lP)) for d2 in range(1,len(lP)))

def naive_convex_sum_triangulations(P,Q): #naive formula for number of triangulations of PVQ
    lP=list(P)
    lQ=list(Q)
    return sum(cachedbinomial(d1+d2-2,d1-1)*lP[d1]*lQ[d2] for d1 in range(len(lP)) for d2 in range(len(lQ)))

def naive_convex_sum_triangulations_self(P): #naive formula for number of triangulations of PVP, works with P in Z[u] and Z[v][u], in this latter case the result is a triangulation polynomial in v
    lP=list(P)
    return sum(cachedbinomial(2*d-2,d-1)*(lP[d]**2) for d in range(len(lP)))+2*sum(cachedbinomial(d1+d2-2,d1-1)*lP[d1]*lP[d2] for d1 in range(len(lP)) for d2 in range(d1+1,len(lP)))

@cached_function
def cachedbinomial(n,k):
    return binomial(n,k)

@cached_function
def edge_pol_reverse(k,polring=Zu):
    gen=polring.gen()
    return sum(cachedbinomial(2*k-i,k-i)*i//(2*k-i)*(gen**i) for i in range(1,k+1))

@cached_function
def edge_pol(i,polring=Zu):
    gen=polring.gen()
    if i==0:
        return polring(1)
    if i==1:
        return gen
    return (edge_pol(i-1,polring)-edge_pol(i-2,polring)).shift(1)

def flip(Q):
    uu=Zvu.gen()
    vv=Zv.gen()
    return Q(u=vv,v=uu)

def convex_sum_self(Q,method="M"): #Q in in Z[v][u], compute the polynomial "QvQ"
    uu=Zvu.gen()
    vv=Zv.gen()
    if method=="M":
        P = m_convex_sum_self(Q)
    else:
        P = naive_convex_sum_self(Q)
    return P

def m_convex_sum(P,Q): #convex sum with regard to u
    return Minverse(M(P)*M(Q))

def m_convex_sum_self(P): #convex sum with regard to u
    return Minverse(M(P)**2)

def M(K):
    ringpoly=K.parent()
    l=list(K)
    return sum(l[i]*(edge_pol(i, ringpoly)) for i in range(0,len(l)))

def Minverse(K):
    ringpoly=K.parent()
    l=list(K)
    return sum(l[i]*(edge_pol_reverse(i, ringpoly)) for i in range(0,len(l)))
