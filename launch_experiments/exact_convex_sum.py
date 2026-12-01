#!/usr/bin/env sage -python

##############
# exact_convex_sums.py compute the exact number of triangulations of the iterated convex sums of the same chirotopes and record it in dump
##############

from sage.all import *
import sys
sys.path.append('../lib')
import time
import numpy as np
import gzip
import dump_stats
import argparse

import polynomial_database_functions as np_db
import triangulation_polynomials_functions as tr_pol

parser = argparse.ArgumentParser()
parser.add_argument("n_points", help="sizes of the considered chirotopes",type=int,choices=[7,8,9,10])
parser.add_argument("batch_id_start", help="the number of the first batch of 1000/100 000 chirotopes to be treated", type=int)
parser.add_argument("batch_id_end", help="the last number of the batch of 1000/100 000 chirotopes to be treated (excluded). Optional, if not provided, only the first batch is done ", type=int,nargs="?")
parser.add_argument("--force", help="do not ask before erasing previously computed dumps", action="store_true")
parser.add_argument("-f", "--folder", help="folder to store data",default="dumps")
args=parser.parse_args()
n_points=args.n_points
start=args.batch_id_start
end=args.batch_id_end
force=args.force


if end is None:
    end=start+1
sizeb=np_db.size_batches[n_points] #size of the batches for the dump of the polynomials
maxindex=np_db.chirotopesnumbers[n_points]
if (end-1)*sizeb >= maxindex:
    end=maxindex//sizeb+1

#initialisation of the stats computed

max_iteration_convex=32

names_stats='Nbcopies'
names_records=[names_stats+str(i) for i in range(2,max_iteration_convex+1)]
foldername=args.folder+"/exact_convex_sums/"+str(n_points)
filename=foldername+"/exact/"+ str(start) + "_" + str(end)

batch_len=min(sizeb,25000) #for size 10, we reduce the sizes of the batches by 4 to save ram

dumps=dump_stats.Dump_stats(filename,start,end,n_points,batch_len,names_records,force)#object used to record the dumps

# Initialisation of useful Sage objects to deal with polynomials
u,v=var('u v')
Zu=PolynomialRing(ZZ,"u")
Zv = PolynomialRing(ZZ, ['v'])
Zvu = PolynomialRing(Zv,['u'])
uu=Zvu.gen()
vv=Zv.gen()


print("From",start,"to",end,"(excluded)")

starttimer = time.perf_counter()

for index in range(start, end):

    s=np_db.load_db_np(index*sizeb,n_points) #load the database of triangulation polynomials, starting from index*sizeb

    for elem in s:
        id=int(elem['order_type_id']) #int to avoid np.int

        dumps.update_counter(id) #record in the dump object that we are looking at chirotope number id

        pe=int(elem['root_id']) #root of the rooted chirotope
        poly=np_db.convert(elem['polynom']) # bivariate triangulation polynomial
        polyflip=poly(v=uu,u=vv)

        #if the polynomial has already been treated, we save its already recorded values and we skip it
        already_seen=dumps.check_poly_and_update(poly,None,pe)
        if already_seen:
            continue


        Pflip=poly[poly.valuation()] # extract u^min of poly
        P=polyflip[polyflip.valuation()] # extract u^min of polyflip


        K=P
        values=[]

        W=tr_pol.M(K)
        S=W
        for k in range(2,max_iteration_convex+1):
            name_stat=names_stats+str(k)
            S=S*W # S= M(K)**k
            l=list(S)
            d=len(l)
            triangulations=sum(tr_pol.cachedbinomial(2*i-1,i-1)//(2*i-1)*l[i] for i in range(0,d)) #we do not need to compute M^-1 to get the triangulations
            triangulations=int(triangulations)
            values.append(triangulations)

        dumps.record_chirotope_values(pe,tuple(values))
        dumps.record_poly_values(poly,tuple(values))
    del s

dumps.close()

endtimer = time.perf_counter()
timeforbatch=endtimer-starttimer
print("#\t real time:\t", int((timeforbatch)/3600), "h", int(((timeforbatch)%3600)/60), "minutes", int(np.ceil((timeforbatch%3600)%60)), "seconds")

print("#End, from ", start, " to ", end, "excluded")

sys.stdout.flush()
