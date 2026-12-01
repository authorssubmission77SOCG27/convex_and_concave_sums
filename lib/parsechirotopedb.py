# -*- coding: utf8 -*-
import os.path
import struct

# chirotopesnumbers=[1,1,1,1, 2, 3, 16, 135, 3315, 158817, 14309547, 2334512907]

class parsechirotopedb:
    def int_to_string(self,i):
        s='0' if i<10 else ''
        s+=str(i)
        return s

    def from_2nlist_to_listofcoords(self,l): #transforms [1,2,3,4] into [[1,2],[3,4]]
        nl=len(l)
        liste_coords=[]
        for i in range(0,nl,2):
            liste_coords.append([l[i],l[i+1]])
        return liste_coords

    def find_file(self,nb,name_file):
        file_name="../chirotope_db/"+name_file+self.int_to_string(nb)+'.b'
        for extension in ["08","16","32"]:
            if os.path.exists(file_name+extension):
                f=open(file_name+extension, 'rb')
                return f,(int(extension)//8)
        raise NameError('File ' + file_name +' not found')

    def __init__(self, nb, name_file, blocks_to_read=1):
        self.nb=nb #nombre de points
        self.blocks_to_read=blocks_to_read #nombre de blocs à lire
        #typiquement 1, mais peut etre 2*nb pour les coordonnees des points qui realisent un type d'ordre
        self.file,self.bytes_per_block=self.find_file(nb,name_file) #fichier de la db, et nombre d'octet par bloc
        patterns_bytes=['','<B', '<H', '<I']
        self.binaire_pattern=patterns_bytes[self.bytes_per_block]

    def getindex(self):
        return self.file.tell()//(self.blocks_to_read*self.bytes_per_block)

    def setindex(self,index):
        self.file.seek(index*self.blocks_to_read*self.bytes_per_block)

    def getelem(self,index,opt=0):
        self.setindex(index)
        if opt==1:
            return self.from_2nlist_to_listofcoords(self.__next__())
        else:
            return self.__next__()

    def rewind(self):
        self.setindex(0)

    def __iter__(self):
        #self.rewind()
        return self

    def __next__(self): #python2 next()
        l=[]
        for i in range(self.blocks_to_read):
            bytes=self.file.read(self.bytes_per_block)
            if not bytes:
                raise StopIteration
            #j=struct.unpack(self.binaire_pattern,bytes)[0] # transforme binaire en entier
            j=int.from_bytes(bytes,byteorder="little")
            l.append(j)
        if self.blocks_to_read==1:
            return l[0]
        else:
            return l
