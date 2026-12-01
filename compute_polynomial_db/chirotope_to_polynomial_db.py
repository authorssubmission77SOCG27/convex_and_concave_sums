#!/usr/bin/env sage -python
from sage.all import *
import sys
sys.path.append('../lib')
import time

from pathlib import Path

from parsechirotopedb import parsechirotopedb

chirotopesnumbers=[1,1,1,1, 2, 3, 16, 135, 3315, 158817, 14309547, 2334512907]
size_batches=[1,1,1,1, 2, 3, 16, 135, 3315, 1000, 100000, 100000]

from weak_triangulations_functions import compute_pol_weak_triangulations,compute_empty_triangles, extra_empty_triangles,init_variables, convex_hull

import numpy as np

u,v=var('u v')
Zv = PolynomialRing(ZZ, ['v'])
Zvu = PolynomialRing(Zv,['u'])
nb_args=len(sys.argv)
if nb_args<3:
    print("missing argument(s)")
    print("chirotope_to_polynomial n_points start end")
    exit();
npoints=int(sys.argv[1])
total_number_chirotopes=chirotopesnumbers[npoints]


sizeb=size_batches[npoints] #number of chirotopes per file

start=int(sys.argv[2])
if nb_args==3:
    end=start+sizeb
else:
    end=min(int(sys.argv[3]),total_number_chirotopes)


print("From",start,"to",end," excluded")
i=start

points=parsechirotopedb(npoints, "otypes",2*npoints)
points.setindex(start) #we read the database of chirotopes, starting at indice start

starttimer = time.perf_counter()

def getfilename(i):
    start_index=(i//sizeb)*sizeb
    end_index=start_index+sizeb
    if end_index > total_number_chirotopes:
        end_index=total_number_chirotopes
    return f"polys_db/{npoints}/polys_"+str(start_index)+"_"+str(end_index)

dtv = np.dtype((np.int64,10))
dtu = np.dtype((dtv,10))
dtdb =np.dtype([('order_type_id',np.uint32),('root_id',np.uint8),('polynom',dtu)])

npl=[]

for liste_points in points:
    if i==end:
        break
    if i%sizeb==0 and i>start:
        np.savez_compressed(getfilenamenp(i-1),npl)
        npl=[]

    coords=points.from_2nlist_to_listofcoords(liste_points)
    cv_hull = convex_hull(coords)
    empty_triangles_coords=compute_empty_triangles(coords)
    l=[]
    for pe in cv_hull:
        nparray=np.zeros(1,dtype=dtdb)[0]
        nparray['order_type_id']=int(i)
        nparray['root_id']=int(pe)

        pf=pe+npoints
        pol = compute_pol_weak_triangulations(coords,pe, empty_triangles_coords)

        #conversion of the bivariate polynomial back into a 2D numpy array
        pols_list = pol.list()
        for j in range(0,len(pols_list)):
            polyv=pols_list[j].list()
            if len(polyv)>0:
                for k in range(npoints):
                    nparray['polynom'][j][k]=polyv[k]
        npl.append(nparray)
    i=i+1
    if i%500==0:
        sys.stdout.write("\r "+str(i))
        sys.stdout.flush()

np.savez_compressed(getfilename(i-1),npl)

endtimer = time.perf_counter()

print("==============================")
print("total time", endtimer - starttimer)
print("==============================")
print("\n\n")
