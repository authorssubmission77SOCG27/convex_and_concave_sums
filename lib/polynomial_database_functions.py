from sage.all import *
import numpy as np

u,v=var('u v')
Zu=PolynomialRing(ZZ,"u")
Zv = PolynomialRing(ZZ, ['v'])
Zvu = PolynomialRing(Zv,['u'])
uu=Zvu.gen()
vv=Zv.gen()

chirotopesnumbers=[1,1,1,1, 2, 3, 16, 135, 3315, 158817, 14309547, 2334512907]

size_batches=[1,1,1,1, 2, 3, 16, 135, 3315, 1000, 100000, 100000]

def load_db_np(index,n_points):
    filename=getfilename(index,n_points)
    return np.load(filename)["arr_0"]

def convert(poly):
    return Zvu([Zv(list(Tv)[1:]) for Tv in poly[1:]]) #1 because we computed polynomials by degree instead of triangle degree

def getfilename(i,n_points,pathtotopfolder=".."):
    maxi=chirotopesnumbers[n_points]
    sizeb=size_batches[n_points]
    start_index=(i//sizeb)*sizeb
    end_index=start_index+sizeb
    if end_index > maxi:
        end_index=maxi
    return pathtotopfolder+"/compute_polynomial_db/polys_db/"+str(n_points)+"/polys_"+str(start_index)+"_"+str(end_index)+".npz"
