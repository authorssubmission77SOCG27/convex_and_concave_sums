#!/usr/bin/env sage -python
from sage.all import *
from functools import cmp_to_key, partial
import itertools

u,v,y=var('u v y')
Zv = PolynomialRing(ZZ, ['v'])
Zvu = PolynomialRing(Zv,['u'])

def orientation(a,b,c):
    chi = a[0]*b[1]-a[0]*c[1]-a[1]*b[0]+a[1]*c[0]+b[0]*c[1]-b[1]*c[0];
    if chi > 0:
        return 1;
    elif chi<0:
        return -1;
    else:
        # print(a,b,c,"warning aligned")
        return 0;

def orientation2(i,j,k,coords):
    return orientation(coords[i],coords[j],coords[k])

def orientation3(i,j,k,coords): #the flipped version of i is denoted by n+i, we suppose at most one element in i,j,k can be a flipped element
    n=len(coords)
    if i>=n or j>=n or k>=n:
        i=i%n
        j=j%n
        k=k%n
        return -orientation2(i,j,k,coords)
    return orientation2(i,j,k,coords)

def convex_hull(coords): #Graham algorithm using coordinates x,y
    n=len(coords)
    points_x = [t[0] for t in sorted(enumerate(coords), key=lambda t: (t[1][0],t[1][1]))]
    start=0
    radial_sorted = sorted(points_x[1:],key=cmp_to_key(lambda i,j:-orientation2(points_x[0],i,j,coords)))
    hull = [points_x[0],radial_sorted[0],radial_sorted[1]]
    for i in range(2,n-1):
        hull.append(radial_sorted[i])
        while len(hull) > 2 and orientation2(hull[-3],hull[-2],hull[-1],coords) < 0:
            hull.pop(-2)
    return hull


def compute_empty_triangles(coords): #compute the empty triangles from coords
    n=len(coords)
    empty_triangles=set()
    for triangle in itertools.combinations(range(n),3):
        p1,p2,p3=triangle
        for i in range(n):
            if orientation3(p1,p2,i,coords)==orientation3(p2,p3,i,coords)==orientation3(p3,p1,i,coords): #if i inside p1p2p3 the triangle is not empty we skip it
                break
        else: #if the loop was never broken the triangle is empty
                empty_triangles.add(frozenset(triangle))
    return empty_triangles


def extra_empty_triangles(p,coords): # compute the extra empty (weak) triangles arising when adding an extra point, the flipped element of p (denoted by n+p)
# we do not accept triangles with the edge p--n+p as we count weak triangulations
    n=len(coords)
    p3 = n+p
    rangewop=itertools.chain(range(p), range(p+1, n)) # 0 1.. p-1 p+1 ... n-1 -- p is not there to avoid p--n+p
    empty_triangles=set()
    for couple in itertools.combinations(rangewop,2):
        p1,p2 = couple
        triangle = p1,p2,p3
        for i in range(n):
            if orientation3(p1,p2,i,coords)==orientation3(p2,p3,i,coords)==orientation3(p3,p1,i,coords): #if i inside p1p2p3 the triangle is not empty we skip it
                break
        else: #if the loop was never broken the triangle is empty
            empty_triangles.add(frozenset(triangle))

    return empty_triangles


def sort_radial(p,coords,n): #sort the points according to their radial order around p
    rangewop=list(range(p))+list(range(p + 1, n)) # 0 .... p-1 p+1 ... n-1
    radial_sorted = sorted(rangewop,key=cmp_to_key(lambda i,j:-orientation2(p,i,j,coords)))
    return radial_sorted


def compute_successors(C,m,radial_sorted, coords,empty_triangles,convex_hull,x): #e_m = [C[m-1],C[m]]
    # we apply Alvarez and Seidel Algotithm
    # point are ordered by their radial order in C
    # empty triangles, convex_hull and radial_sorted follow the indices in the list coords
    l=[]
    for i in range(m,len(C)):
        #e_i=[pi-1 pi]
        #advances type 1
        for j in range(C[i-1]+1,C[i]):

            p1=radial_sorted[C[i-1]]
            pj=radial_sorted[j]
            p3=radial_sorted[C[i]]
            if {p1,pj,p3} in empty_triangles and orientation3(p1,p3,pj,coords) > 0: #pj above p1p3, type 1:
                monom=1
                if pj in convex_hull:
                    monom*=x[pj]**2
                if p1 in convex_hull:
                    monom*=x[p1]
                if p3 in convex_hull:
                    monom*=x[p3]

                C2=C[0:i]+(j,)+C[i:]
                l.append((C2,i,monom))
        #advances type 2
        if i-2>=0:
            p1=radial_sorted[C[i-2]]
            p2=radial_sorted[C[i-1]]
            p3=radial_sorted[C[i]]
            if {p1,p2,p3} in empty_triangles and orientation3(p1,p3,p2,coords) < 0:
                monom=1
                if p1 in convex_hull:
                    monom*=x[p1]
                if p3 in convex_hull:
                    monom*=x[p3]
                C2=C[0:i-1]+C[i:]
                l.append((C2,i-1,monom))
    return l

def compute_successors_flip(C,m,radial_sorted, coords,empty_triangles,p,x): #e_m = [C[m-1],C[m]]
    # same function but allowing an extra flipped point
    # p and p+n are flipped versions of each other
    l=[]
    n=len(coords)
    for i in range(m,len(C)):
        #e_i=[pi-1 pi]
        #advances type 1
        for j in range(C[i-1]+1,C[i]):
            # print("CI:", C[i])
            p1=radial_sorted[C[i-1]]
            pj=radial_sorted[j]
            p3=radial_sorted[C[i]]
            if {p1,pj,p3} in empty_triangles and orientation3(p1,p3,pj,coords) > 0: #pj above p1p3, type 1:
                monom=1
                if pj==p or pj==p+n:
                    monom*=x[pj]**2
                if p1==p or p1==p+n:
                    monom*=x[p1]
                if p3==p or p3==p+n:
                    monom*=x[p3]

                C2=C[0:i]+(j,)+C[i:]
                l.append((C2,i,monom))
        #advances type 2
        if i-2>=0:
            p1=radial_sorted[C[i-2]]
            p2=radial_sorted[C[i-1]]
            p3=radial_sorted[C[i]]
            if {p1,p2,p3} in empty_triangles and orientation3(p1,p3,p2,coords) < 0:
                monom=1
                if p1==p or p1==p+n:
                    monom*=x[p1]
                if p3==p or p3==p+n:
                    monom*=x[p3]

                C2=C[0:i-1]+C[i:]
                l.append((C2,i-1,monom))
    return l

def init_variables(n_points):
    rang=range(n_points)
    x = list(var('x_%i' % i) for i in rang)
    return x


def compute_pol_weak_triangulations(coords,pe, empty_triangles_coords): #pe has to be extreme
    #initialisation
    n_points=len(coords)
    radial_sort=sort_radial(pe,coords,n_points)

    pl=radial_sort[0]
    pr=radial_sort[-1]
    pf = pe +n_points
    radial_sorted = [pl,pf]+radial_sort[1:-1]+[pe,pr]

    # U,B,convex_hull=(pl,pe,pr),(pl,pf,pr),(pl,pf,pr,pe) -> U,B use the ordering in radial_sorted
    U,B,convex_hull=(0,n_points-1,n_points),(0,1,n_points),(0,1,n_points,n_points-1)

    empty_triangles_extra=extra_empty_triangles(pe,coords)
    empty_triangles=empty_triangles_coords | empty_triangles_extra # union of sets
    monom=1
    x=init_variables(2*n_points)

    monom=x[pf]*x[pf]

    d_level1=dict()
    d_level1[(B,1)]=monom
    U_polynom=0
    while(d_level1):
        d_next=dict()
        for chaine, pol in d_level1.items():
            C,m=chaine
            successors=compute_successors_flip(C,m,radial_sorted, coords,empty_triangles,pe,x)
            for successor in successors:
                C2,l,monom_s=successor
                if C2==U:
                    U_polynom=U_polynom+pol*monom_s
                else:
                    if (C2,l) in d_next:
                        d_next[(C2,l)]+=pol*monom_s
                    else:
                        d_next[(C2,l)]=pol*monom_s
        d_level1=d_next

    return Zvu(U_polynom.subs({x[pe]:u,x[pf]:v}))
