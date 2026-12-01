import heapq
from gc import collect
import numpy as np
import pickle
import gzip
import time
import sys
import os

size_batches_pol=[1,1,1,1, 2, 3, 16, 135, 3315, 1000, 100000, 100000]

class Dump_stats:
    def __init__(self, filename,start,end,n_points,batch_len,names,force=False):
        self.names=names
        self.nb=len(names)
        self.batch_len=batch_len
        self.n_points=n_points
        self.start=start
        self.end=end
        infos=[start,end,n_points,batch_len,names]
        self.nb_batches=((end-start)*size_batches_pol[n_points])//batch_len
        self.id_batch=0
        if os.path.exists(filename+".gz") and not force:
            x=input(filename+" already exists. Erase and proceed anyway? [y/n] ")
            if x!="y":
                exit()
        self.f=gzip.open(filename+".gz", 'wb')
        pickle.dump(infos,self.f)
        self.j=int(-1) #counter of id chirotopes treated in the batch
        self.prec=int(-2) #previous chirotope treated
        self.saved_poly=dict()
        self.stats=[]
        self.estimation_time=True

    def dump(self): #we reset most things
        if len(self.stats)>0:
            pickle.dump(self.stats,self.f)
        self.saved_poly=dict()
        self.stats=[]
        collect()
        self.j=int(0)
        self.estimation_time=True
        self.id_batch=self.id_batch+1

    def update_counter(self,id):
        if id != self.prec:
            self.prec=id

            #these lines estimate very roughly the time needed to treat the batch
            if self.estimation_time and self.j==11: #we wait a bit for the cached values to be recorded
                self.starttimer_estimation = time.perf_counter()
            if self.estimation_time and self.j==110:
                timefor100=time.perf_counter()- self.starttimer_estimation
                # print("# new batch started.")
                remaining_batches=self.nb_batches-self.id_batch
                print(self.start,"-",self.end,"estimated remaining time:\t",
                self.time_display(remaining_batches*timefor100*self.batch_len//100))
                sys.stdout.flush()
                self.estimation_time=False

            self.j=self.j+int(1)
            if self.j==self.batch_len: # we dump everything for RAM diminution
                self.dump()
            self.stats.append(dict())

    def record_chirotope_values(self,pe,values):
        self.stats[self.j][pe]=values

    def record_poly_values(self,poly,values):
        self.saved_poly[poly]=values

    def check_poly_and_update(self,poly,polyflip,pe):
        if poly in self.saved_poly:
            values=self.saved_poly[poly]
            self.record_chirotope_values(pe,values)
            return values
        if polyflip in self.saved_poly:
            values=self.saved_poly[polyflip]
            n=len(values)
            new_values=tuple(values[n//2:]+values[:n//2])
            self.record_chirotope_values(pe,new_values)
            return new_values
        return []

    def time_display(self,t):
        return f"{t//3600}h {(t%3600)//60} minutes { int(np.ceil((t%3600)%60))} seconds"

    def close(self):
        self.dump()
        self.f.close()
