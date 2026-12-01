import heapq
from gc import collect

class Best_records:
    def __init__(self, names, minlen,signs=None):
        self.names=names
        self.nb=len(names)
        self.minlen=minlen
        self.heaps=dict()
        self.companions=dict()
        self.signs=dict()
        for e in names:
            self.heaps[e]=[]
            self.companions[e]=dict()
            self.signs[e]=1
            if signs is not None and e in signs:
                self.signs[e]=signs[e]

    def record(self,value,index,pe,name):
        heap=self.heaps[name]
        companion=self.companions[name]
        lrecorded=len(heap)
        sign=self.signs[name]
        # print(sign,name)
        value=sign*value #for minima, we just record the opposite
        if lrecorded>0:
            currentmin=heap[0]
        if lrecorded<self.minlen: #we record it anyway
            if value in companion:
                companion[value].add((index,pe))
            else:
                companion[value]={(index,pe)}
                heapq.heappush(heap,value)
        elif value>=currentmin:
            if value in companion:
                companion[value].add((index,pe))
            else:
                companion.pop(currentmin) # we delete the list associated to the min
                companion[value]={(index,pe)} # we add the new one
                heapq.heapreplace(heap,value) # we replace the min

    def toString(self,n_points,display_parameters):
        if display_parameters is None:
            parameters=self.names
        else:
            parameters=[self.names[x] for x in display_parameters]

        for name in parameters:
            sign=1
            top="Biggest"
            heap=self.heaps[name]
            companion=self.companions[name]
            if heap[0]<0: #we recorded negative values to get minima
                sign=-1
                top="Smallest"
            l=sorted(heap,reverse=True)
            print(top,self.minlen," values for ",name)
            for bestvalue in l:
                print("\t",(sign*bestvalue))
                for id,pe in sorted(companion[bestvalue]):
                    flip=""
                    if pe>=n_points:
                        flip="-" #flip indication
                        pe=pe-n_points
                    print("\t\t",str(int(id))+", "+flip+str(int(pe)))

    def toLaTeX(self,n_points,display_parameters=None,functions=None):
        if display_parameters is None:
            parameters=self.names
        else:
            parameters=[self.names[x] for x in display_parameters]

        if functions is None:
            functions=dict()

        for name in parameters:
            sign=1
            top="Biggest"
            heap=self.heaps[name]
            companion=self.companions[name]
            if heap[0]<0: #we recorded negative values to get minima
                sign=-1
                top="Smallest"
            l=sorted(heap,reverse=True)
            print(top,self.minlen," values for ",name)
            for bestvalue in l:
                id,pe=sorted(companion[bestvalue])[0]
                if name in functions:
                    output=f"{functions[name](sign*bestvalue)}&({id},{pe})&{len(companion[bestvalue])}\\\\"
                else:
                    output=f"\\num{{{sign*bestvalue}}}&({id},{pe})&{len(companion[bestvalue])}\\\\"
                # print("\t\t",str(int(id))+", "+flip+str(int(pe)))
                print(output)

    def print_best_chirotopes(self,n_points,display_parameters=None):
        if display_parameters is None:
            parameters=self.names
        else:
            parameters=[self.names[x] for x in display_parameters]

        for name in parameters:
            sign=1
            top="Biggest"
            heap=self.heaps[name]
            companion=self.companions[name]
            if heap[0]<0: #we recorded negative values to get minima
                sign=-1
                top="Smallest"
            l=sorted(heap,reverse=True)
            output=[]
            # print(top,self.minlen," records for ",name)
            for bestvalue in l:
                id,pe=sorted(companion[bestvalue])[0]
                output.append(id)
            print(output, name)
