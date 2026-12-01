#!/usr/bin/env sage -python

################
# Koch experiment.py compute two values :
# the value of W(2,4) for K2(A) the iterated Koch chain  associated to chirotopes of the database, from the precomputed polynomials in polys_db
# the exact number of triangulations of K2, K3, K4, K5(A)
################

from sage.all import *
import sys
sys.path.append('../lib')
import time
import numpy as np
import pickle
import gzip
import dump_stats
import argparse

import polynomial_database_functions as np_db
import triangulation_polynomials_functions as tr_pol

parser = argparse.ArgumentParser()
parser.add_argument("n_points", help="sizes of the considered chirotopes",type=int,choices=[7,8,9,10])
parser.add_argument("batch_id_start", help="the number of the first batch of 100 000 chirotopes to be treated", type=int)
parser.add_argument("batch_id_end", help="the last number of the batch of 100 000 chirotopes to be treated (excluded). Optional, if not provided, only the first batch is done ", type=int,nargs="?")
parser.add_argument("-f", "--folder", help="folder to store data",default="dumps")
parser.add_argument("-r", "--record_size", help="number of optimal values to be stored, 10 by default",type=int,default=10)
parser.add_argument("--force", help="do not ask before erasing previously computed dumps", action="store_true")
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
max_iteration_koch=5
names_stats='TriangK'
name_stat_W42="W_{flip(K2)}(4,2)"
names_records=[names_stats+str(i) for i in range(1,max_iteration_koch+1)]+[name_stat_W42]
foldername=args.folder+"/koch_experiments/"+str(n_points)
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
        polyflip=tr_pol.flip(poly)

        #if the polynomial has already been treated, we save its already recorded values and we skip it
        already_seen_values=dumps.check_poly_and_update(poly,None,pe)
        if already_seen_values:
            continue

        values=[]
        P=poly
        for k in range(1, max_iteration_koch-2+1):
            P=tr_pol.convex_sum_self(tr_pol.flip(P))
            triangulations=tr_pol.lterm(tr_pol.lterm(P))
            values.append(triangulations)
            if k==2: #we record W(4,2) for K2 flipped
                P2=P(2)
                W42=P2(2)+2*P2.diff()(2)


        #We compute the last two iterations differently, for efficiency, losing one variable in each process
        k=k+1
        P=tr_pol.naive_convex_sum_triangulations_self(tr_pol.flip(P)) #we compute directly the extraction of the valuation of the convex sum
        triangulations=tr_pol.lterm(P)
        values.append(triangulations)
        k=k+1
        triangulations=tr_pol.naive_convex_sum_triangulations_self(P) #idem, we compute directly the extraction
        values.append(triangulations)

        values=[int(t) for t in values] #conversion into Python int
        values.append(int(W42)) #we register W42 at the end, exact value


        dumps.record_chirotope_values(pe,tuple(values))
        dumps.record_poly_values(poly,tuple(values))


    del s

dumps.close()

endtimer = time.perf_counter()
timefor100000=endtimer-starttimer
print("#\t real time:\t", int((timefor100000)/3600), "h", int(((timefor100000)%3600)/60), "minutes", int(np.ceil((timefor100000%3600)%60)), "seconds")

print("#End, from ", start, " to ", end, "excluded")

sys.stdout.flush()
