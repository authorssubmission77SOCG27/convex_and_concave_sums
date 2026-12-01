#!/usr/bin/env python3

##############
# Read the dumps computed from the experiments, and returns the 10 best values
##############

import sys
sys.path.append('./lib')
import time
import numpy as np
import gzip
from pathlib import Path
import best_records
import argparse
import decimal

import pickle


safe_builtins = {
    'int',
    'list',
    'dict',
}

class RestrictedUnpickler(pickle.Unpickler):

    def find_class(self, module, name):
        # Only allow safe classes from builtins.
        if module == "builtins" and name in safe_builtins:
            return getattr(builtins, name)
        if module == "decimal" and name == "Decimal":
            return decimal.Decimal
        # Forbid everything else.
        raise pickle.UnpicklingError("global '%s.%s' is forbidden" %
                                     (module, name))

####### End of imports

parser = argparse.ArgumentParser()
parser.add_argument("n_points", help="sizes of the considered chirotopes",type=int,choices=[8,9,10])
parser.add_argument("-e", "--experiment", help="experiment stats to be converted",choices=["asymptotics","exact_convex_sums","koch_experiments"],default="asymptotics")
parser.add_argument("-a", "--approx", help="read from the approximation db instead of the exact",action='store_true')
parser.add_argument("-r", "--record_size", help="number of optimal values to be stored, 10 by default",type=int,default=10)
args=parser.parse_args()

chirotopesnumbers=[1,1,1,1, 2, 3, 16, 135, 3315, 158817, 14309547, 2334512907]
n_points=args.n_points
size_batches=[1,1,1,1, 2, 3, 16, 135, 3315, 1000, 100000, 100000]

sizeb=size_batches[n_points] #size of the batches for the dump of the polynomials

maxindex=chirotopesnumbers[n_points]


#initialisation of the stats computed
exactorapproxfolder="exact"
if args.approx:
    exactorapproxfolder="approx"
dump_folder=Path(f"launch_experiments/dumps/{args.experiment}/{n_points}/{exactorapproxfolder}")
records=None

max_end=maxindex//sizeb+1

starttimer=time.perf_counter()


k=-1

gzfiles=list(dump_folder.glob("*.gz"))
nb_files=len(gzfiles)-1

for filename in gzfiles:

    # filename=f"{dump_folder}/{k}_{k+1}.gz"
    k=k+1
    with gzip.open(filename, 'rb') as f:
        [start,end,_,batch_len,names_records]=RestrictedUnpickler(f).load()
        index_chirotope=start*sizeb
        nb_batches=(end-start)*(sizeb/batch_len)
        id_batch=0
        if args.experiment=="exact_convex_sums":
            signs=dict((name,-1) for name in names_records) #we want minima all
        elif args.experiment=="asymptotics":
            signs={"W(4)":-1} #we want minima for W4
        else:
            signs=None

        if records is None:
            records=best_records.Best_records(names_records,args.record_size,signs)
            nb_parameters=len(names_records)
            display_parameters=list(range(nb_parameters))
        while(True):
            try:
                stats=RestrictedUnpickler(f).load()
                id_batch=id_batch+1
                for e in stats:
                    for pe,val in e.items():
                        for j in display_parameters:
                            records.record(val[j],index_chirotope,pe,names_records[j])
                    index_chirotope=index_chirotope+1
            except EOFError:
                sys.stdout.write(f"\r { k}/ {nb_files}")
                sys.stdout.flush()
                break
print("\n")
records.toString(n_points,display_parameters)
print("total time", time.perf_counter()-starttimer)
