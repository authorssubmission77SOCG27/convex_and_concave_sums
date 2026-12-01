#!/usr/bin/env python3

##############
# Convert values computed exactly into approximated values
##############

import sys
sys.path.append('../lib')
import time
import heapq
import numpy as np
import gzip
from pathlib import Path
import os
import decimal

import argparse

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
        # Forbid everything else.
        raise pickle.UnpicklingError("global '%s.%s' is forbidden" %
                                     (module, name))

def restricted_loads(s):
    """Helper function analogous to pickle.loads()."""
    return RestrictedUnpickler(io.BytesIO(s)).load()

####### End of imports

parser = argparse.ArgumentParser()
parser.add_argument("n_points", help="sizes of the considered chirotopes",type=int,choices=[8,9,10])
parser.add_argument("-e", "--experiment", help="experiment stats to be converted",choices=["asymptotics","exact_convex_sums","koch_experiments"],default="asymptotics")
args=parser.parse_args()

chirotopesnumbers=[1,1,1,1, 2, 3, 16, 135, 3315, 158817, 14309547, 2334512907]
size_batches=[1,1,1,1, 2, 3, 16, 135, 3315, 1000, 100000, 100000]

n_points=args.n_points

sizeb=size_batches[n_points] #size of the batches for the dump of the polynomials

maxindex=chirotopesnumbers[n_points]


#initialisation of the stats computed
dump_folder_read=f"dumps/{args.experiment}/{n_points}/exact"
dump_folder_write=f"dumps/{args.experiment}/{n_points}/approx"

max_end=maxindex//sizeb+1

path_read = Path(dump_folder_read)

decimal.getcontext().prec=10

counter=0

for file in path_read.glob('*.gz'):

    with gzip.open(file, 'rb') as fread:
        infos_stats=RestrictedUnpickler(fread).load()
        [start,end,npoints,batch_len,names_records]=infos_stats
        nb_parameters=len(names_records)
        # display_parameters=list(range(nb_parameters))
        kept_parameters=range(nb_parameters)
        if args.experiment=="exact_convex_sums":
            kept_parameters=[0,1,6,30]
        new_name_records=[names_records[i] for i in kept_parameters]
        infos_stats[-1]=new_name_records

        with gzip.open(dump_folder_write+"/"+file.name,"wb") as fwrite:

            pickle.dump(infos_stats,fwrite)
            while(True):
                try:
                    stats=RestrictedUnpickler(fread).load()
                    for e in stats:
                        for pe in e:
                            l=[]
                            for val in [e[pe][i] for i in kept_parameters]:
                                if val >= 10**11:
                                    l.append(decimal.getcontext().create_decimal(val))
                                else:
                                    l.append(val)
                            e[pe]=tuple(l)
                    pickle.dump(stats,fwrite)
                except EOFError:
                    counter=counter+1
                    sys.stdout.write(f"\r{ counter}")
                    sys.stdout.flush()
                    break
print("conversion finished!")
