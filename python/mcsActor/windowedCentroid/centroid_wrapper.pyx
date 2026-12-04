
from cpython cimport array
import array
from cython cimport view
import astropy.io.fits as pyfits
import numpy as np
cimport numpy as np
import ctypes
from libc.stdlib cimport free

cdef extern from "centroid_types.h" nogil:
        struct centroids:
                double x;
                double y;
                double x2;
                double y2;
                double peak;
                double xy;
                double back;


cdef extern from "centroid_types.h" nogil:
        struct fibreid:
                double xp;     
                double yp;               
                double xt;                
                double yt;       
                double xc;       
                double yc;       
                double x;       
                double y;       
                double peak;
                double back;
                double fx;
                double fy;
                int qual;
                int idnum;       
    

cdef extern from "centroid.h" nogil:
     centroids *centroid(int *image, int n_x, int n_y, int thresh1, int thresh2, double fwhmx, double fwhmy,int boxFind, int boxCent,int *npoints, int nmin, int maxIt, int verbose)

def centroid_only(np.ndarray[int, ndim=2, mode="c"] image, double fwhmx, double fwhmy, int thresh1, int thresh2, int boxFind, int boxCent, int nmin, int maxIt,int verbose):

    """

    Take an image, return the centroids

    Returns a record array with one row per spot: x, y (pixels, a pixel being centred on its indices),
    x2, y2, xy (second moments), peak and back (NaN). Of spots closer than boxFind + 1 pixels, the one
    with the highest peak is kept.

    Raises MemoryError when memory for the subimages, the windowed centroids or their merge is short; the
    region search does not check its own allocations.

    """ 

    cdef centroids *vals
    cdef char *cp
    cdef int npoint[1]

    #The function call
    with nogil:
         vals=centroid(<int *>image.data,image.shape[1],image.shape[0],thresh1,thresh2,fwhmx,fwhmy, boxFind,boxCent, npoint, nmin, maxIt, verbose)

    if vals == NULL:
        raise MemoryError(f'no memory to centroid an image of {image.shape[0]} rows by {image.shape[1]} columns')

    #convert the output into a buffer string
    cp = <char *> vals

    #and into a numpy record array
    
    result=np.frombuffer(cp[:sizeof(centroids) * npoint[0]],dtype=[('x','<f8'),('y','<f8'),('x2','<f8'),('y2','<f8'),('peak','<f8'),('xy','<f8'),('back','<f8')])

    result = np.copy(result)
    free(vals)

    return result
