#!/usr/bin/env sage -python
from sage.all import *
import sys
sys.path.append('../lib')
import time
from parsechirotopedb import parsechirotopedb
from weak_triangulations_functions import compute_pol_weak_triangulations,compute_empty_triangles, extra_empty_triangles,init_variables, convex_hull
import triangulation_polynomials_functions as tr_pol
import argparse
import decimal

##### Arguments parsing ####
parser = argparse.ArgumentParser()
parser.add_argument("n_points", help="size of the considered chirotope",type=int,choices=[7,8,9,10])
parser.add_argument("id", help="index of the chirotope", type=int)
parser.add_argument("root", help="the index of the root", type=int,default=None)
args=parser.parse_args()
npoints=args.n_points
id = args.id
root=args.root

#### Setting the polynomial ring
u,v=var('u v')
Zv = PolynomialRing(ZZ, ['v'])
Zvu = PolynomialRing(Zv,['u'])
uu=Zvu.gen()
vv=Zv.gen()

#### Setting the precision for numerical approximations
decimal.getcontext().prec=10


#### Parsing the database of chirotopes and computing the weak traingulation polynomial
points=parsechirotopedb(npoints, "otypes",2*npoints)
points.setindex(id)
list_points=next(points)
coords=points.from_2nlist_to_listofcoords(list_points)
cv_hull = convex_hull(coords)
if root not in cv_hull:
    exit(f"{root} is not in the convex hull")
empty_triangles_coords=compute_empty_triangles(coords)
l=[]
pol = Zvu(compute_pol_weak_triangulations(coords,root, empty_triangles_coords)/uu/vv)
#our algorithm computes the weak trinagulations by edge degree instead of triangle degree, so we divide by uv



print(f"\033[1m==============   Stats for ({id},{root}) ==============\033[0m")


print("\033[1m1) Weak Triangulation Polynomial:\033[0m", pol)



######### Asymptotics experiment ############
polflip=pol(v=uu,u=vv)
P=polflip[polflip.valuation()] # extract u^min of polflip
W4=int(P(2)+2*P.diff()(2)) # W(4)

P=polflip(u=2)
W42=int(P(2)+2*P.diff()(2)) # W(4,2)

print("\033[1m2) Asymptotics exponential growth of iterated convex sums and concave sum of iterated convex sums \033[0m")
print(f"\t W(4)= {W4}")
print(f"\t W(4)^1/{npoints-2}= {W4**(1/decimal.Decimal(npoints-2))}")
print(f"\t W(4,2)= {W42}")
print(f"\t W(4,2)^1/{npoints-2}= {W42**(1/decimal.Decimal(npoints-2))}")


######### Convex sums experiment ############

Pflip=pol[pol.valuation()] # extract u^min of pol
P=polflip[polflip.valuation()] # extract u^min of polflip
values=[]
K=P

W=tr_pol.M(K)
S=W
max_iteration_convex=32

print("\033[1m3) Exact iterations of convex sums \033[0m")
for k in range(2,max_iteration_convex+1):
    S=S*W # S= M(K)**k
    l=list(S)
    d=len(l)
    triangulations=sum(tr_pol.cachedbinomial(2*i-1,i-1)//(2*i-1)*l[i] for i in range(0,d)) #we do not need to compute M^-1 to get the triangulations
    triangulations=int(triangulations)
    if k in {2,3,8,max_iteration_convex}:
        print(f"\t t_{k} = {decimal.getcontext().create_decimal(triangulations)} = {triangulations}")
        print(f"\t t_{k}^(1/{k*(npoints-2)+1}) = {decimal.Decimal(triangulations)**(1/decimal.Decimal(k*(npoints-2)+1))}")


######### Koch experiments ############
print('\033[1m'+"4) Exact iterations of Koch chain construction"+'\033[0m')
P=pol
max_iteration_koch=5
values=[]
for k in range(1, max_iteration_koch-2+1):
    P=tr_pol.convex_sum_self(tr_pol.flip(P))
    triangulations=tr_pol.lterm(tr_pol.lterm(P))
    values.append(int(triangulations))
    if k==2: #we record W(4,2) for K2 flipped
        P2=P(2)
        W42=int(P2(2)+2*P2.diff()(2))


#We compute the last two iterations differently, for efficiency, losing one variable in each process
k=k+1
P=tr_pol.naive_convex_sum_triangulations_self(tr_pol.flip(P)) #we compute directly the extraction of the valuation of the convex sum
triangulations=tr_pol.lterm(P)
values.append(int(triangulations))
k=k+1
triangulations=tr_pol.naive_convex_sum_triangulations_self(P) #idem, we compute directly the extraction
values.append(int(triangulations))
for i in range(0,k):
    triangulations=values[i]
    print(f"\tT_{i+1} = {decimal.getcontext().create_decimal(triangulations)} = {triangulations}")
    npointsK=2**(i+1)*(npoints-2)+1
    print(f"\tT_{i+1}^(1/{npointsK}) = {decimal.Decimal(triangulations)**(1/decimal.Decimal(npointsK))}")

print('\033[1m5) Asymptotics of concave sum of iterated convex sums, starting with a flipped Koch chain\033[0m')
print(f"\t W_{{K_2}}(4,2)= {W42}")
print(f"\t W_{{K_2}}(4,2)^1/{(npoints-2)*4}= {W42**(1/decimal.Decimal((npoints-2)*4))}")
