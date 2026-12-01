#!/usr/bin/env sage -python
from sage.all import *
import sys
sys.path.append('../lib')
import time
import matplotlib.pyplot as plt

from parsechirotopedb import *
from weak_triangulations_functions import sort_radial, orientation2
import argparse

def cross(e1,e2,coords): #returns True if e1=[p1,p2] cross with e2=[q1,q2]
    p1,p2=e1
    q1,q2=e2
    return orientation2(q1,q2,p1,coords)==-orientation2(q1,q2,p2,coords) and orientation2(p1,p2,q1,coords)==-orientation2(p1,p2,q2,coords)

parser = argparse.ArgumentParser()
parser.add_argument("n_points", help="sizes of the considered chirotopes",type=int,choices=[8,9,10])
parser.add_argument("id", help="id of the chirotope to draw",type=int)
parser.add_argument("-r", "--root", help="the root to be colored differently",type=int,default="-1")
parser.add_argument("--radial", help="highligh unavavoidable edges that are connecting two elements in the radial ordering around the root", action='store_true')
parser.add_argument("--unavoidable", help="draw unavoidable edges", action='store_true')
args=parser.parse_args()

npoints=args.n_points
id=args.id
p=args.root

points=parsechirotopedb(npoints, "otypes",2*npoints)

points.setindex(id)

liste_points=next(points)

coords=points.from_2nlist_to_listofcoords(liste_points)

x=[a[0] for a in coords]
y=[a[1] for a in coords]

segments=set((i,j) for i in range(0,npoints) for j in range(i+1,npoints))
radial_segments=segments
unavoidable=segments

unavoidable=set((i,j) for i in range(0,npoints) for j in range(i+1,npoints))
for e1 in segments:
    if e1 in unavoidable:
        for e2 in segments:
            if e1 != e2 and cross(e1,e2,coords):
                if e1 in unavoidable:
                    unavoidable.remove(e1)
                if e2 in unavoidable:
                    unavoidable.remove(e2)
                break

if args.unavoidable:
    color="black"
    for e in unavoidable:
        i,j=e
        xe=[coords[i][0],coords[j][0]]
        ye=[coords[i][1],coords[j][1]]
        plt.plot(xe,ye,"-",color=color,linewidth=0.2)

if args.radial and p != -1:
    l=sort_radial(p,coords,npoints)
    radial_segments=set((min(l[k],l[k+1]),max(l[k],l[k+1])) for k in range(0,npoints-2))
    color="black"
    for e in radial_segments & unavoidable:
        i,j=e
        xe=[coords[i][0],coords[j][0]]
        ye=[coords[i][1],coords[j][1]]
        plt.plot(xe,ye,"-",color=color,linewidth=0.8)

plt.plot(x,y,"ob")
if p!=-1:
    plt.plot(x[p],y[p],"or")

i=0
for e in coords:
    x,y=e
    plt.annotate(str(i), # this is the text
             (x,y), # these are the coordinates to position the label
             textcoords="offset points", # how to position the text
             xytext=(10,-4), # distance from text to points (x,y)
             ha='center') # horizontal alignment can be left, right or center
    i=i+1
plt.axis('off')
plt.savefig(f"images/{npoints}/{id}.pdf", format="pdf")
# plt.show()
