#!/usr/bin/env sage -python

##############
# Asymptotics.py compute the values W(4) and W(2,4) associated to chirotopes of the database, from the precomputed polynomials in polys_db
##############

from sage.all import *
import sys
sys.path.append('../lib')
import time
import numpy as np
import pickle
import gzip
import dump_stats
import polynomial_database_functions as np_db
import argparse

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
nameW4='W(4)'
nameW42='W(4,2)'
foldername=args.folder+"/asymptotics/"+str(n_points)
filename=foldername+"/exact/"+ str(start) + "_" + str(end)
batch_len=min(sizeb,25000) #for size 10, we reduce the sizes of the batches by 4 to save ram

dumps=dump_stats.Dump_stats(filename,start,end,n_points,batch_len,[nameW4,nameW42],force) #object used to record the dumps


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

    s=np_db.load_db_np(index*sizeb,n_points) #load the database of triangulation polynomials, starting from index*100000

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


        P=polyflip[polyflip.valuation()] # extract u^min of polyflip
        W4=P(2)+2*P.diff()(2) # W(4)
        # W4flip=Pflip(2)+2*Pflip.diff()(2) # Wflip(4)

        # Pflip=poly(u=2)
        P=polyflip(u=2)
        W42=P(2)+2*P.diff()(2) # W(4,2)


        values=(int(W4),int(W42))

        dumps.record_chirotope_values(pe,values)
        dumps.record_poly_values(poly,values)

    del s

dumps.close()
endtimer = time.perf_counter()
timefor100000=endtimer-starttimer
print("#\t real time:\t", int((timefor100000)/3600), "h", int(((timefor100000)%3600)/60), "minutes", int(np.ceil((timefor100000%3600)%60)), "seconds")

print("#End, from ", start, " to ", end, "excluded")

sys.stdout.flush()
