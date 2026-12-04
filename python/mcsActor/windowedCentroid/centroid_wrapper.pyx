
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
                double flux;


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
     centroids *centroid(int *image, int n_x, int n_y, int thresh1, int thresh2, double fwhmx, double fwhmy,int boxFind, int boxCent,int *npoints, int nmin, int maxIt, int verbose, double aperture)

cdef extern from "background.h" nogil:
     int c_meshBlocks "meshBlocks"(int n)
     int c_smoothBackground "smoothBackground"(const int *image, int n_x, int n_y, double *mesh, double *level)
     int c_subtractSmoothBackground "subtractSmoothBackground"(int *image, int n_x, int n_y, const double *mesh, double level)
     void c_smoothDeviation "smoothDeviation"(const double *mesh, double level, int n_x, int n_y, const double *x, const double *y, int n, double *deviation)
     int c_columnLevels "columnLevels"(const int *image, int n_x, int n_y, double *levels, double *noise)
     int c_subtractColumnLevels "subtractColumnLevels"(int *image, int n_x, int n_y, const double *levels)
     void c_apertureFlux "apertureFlux"(const int *image, int n_x, int n_y, const double *x, const double *y, int n, double radius, double *flux)

def centroid_only(np.ndarray[int, ndim=2, mode="c"] image, double fwhmx, double fwhmy, int thresh1, int thresh2, int boxFind, int boxCent, int nmin, int maxIt,int verbose, *, double aperture=0.):

    """

    Take an image, return the centroids

    Returns a record array with one row per spot: x, y (pixels, a pixel being centred on its indices),
    x2, y2, xy (second moments), peak, back (NaN), and flux, the sum of the image within aperture
    pixels of the centroid. The flux assumes an image without background; it is NaN when aperture is
    not positive or a pixel centred within the square bounding the aperture is off the image. Of spots
    closer than boxFind + 1 pixels, the one with the highest peak is kept.

    Raises MemoryError when memory for the subimages, the windowed centroids or their merge is short; the
    region search does not check its own allocations.

    """ 

    cdef centroids *vals
    cdef char *cp
    cdef int npoint[1]

    #The function call
    with nogil:
         vals=centroid(<int *>image.data,image.shape[1],image.shape[0],thresh1,thresh2,fwhmx,fwhmy, boxFind,boxCent, npoint, nmin, maxIt, verbose, aperture)

    if vals == NULL:
        raise MemoryError(f'no memory to centroid an image of {image.shape[0]} rows by {image.shape[1]} columns')

    #convert the output into a buffer string
    cp = <char *> vals

    #and into a numpy record array
    
    result=np.frombuffer(cp[:sizeof(centroids) * npoint[0]],dtype=[('x','<f8'),('y','<f8'),('x2','<f8'),('y2','<f8'),('peak','<f8'),('xy','<f8'),('back','<f8'),('flux','<f8')])

    result = np.copy(result)
    free(vals)

    return result



def subtractBackground(np.ndarray[int, ndim=2, mode="c"] image):

    """

    Subtract the background of an image, in place, in two steps: a smooth background, then the level of
    each column. Pixels are expected well within the int32 range, as those of a camera are; beyond it the
    arithmetic overflows, with undefined results.

    The smooth background is the median of each block of about 256 pixels a side (of every fourth row),
    interpolated bilinearly between block centres and extrapolated linearly beyond the outer ones. Its
    deviation from the median of the blocks, rounded as floor(deviation + 0.5), is subtracted; nothing is
    when every block is within half an ADU of that median. The level of a column is then the median of
    what is left, and floor(level + 0.5) is subtracted.

    Returns a dict
        mesh: block medians, shape (rows of blocks, columns of blocks)
        meshLevel: median of the block medians
        levels: level of each column, as numpy.median(image, axis=0) after the smooth background
        noise: root mean square, over the columns, of the median minus the 15.87th percentile of the
               column after the smooth background: the standard deviation of the pixels, plus whatever
               structure the smooth background does not follow

    Raises ValueError for an image that cannot be written to, MemoryError when memory is short; the
    image may then already be partly changed.

    """

    cdef int n_x = image.shape[1], n_y = image.shape[0]
    cdef np.ndarray[double, ndim=2, mode="c"] mesh
    cdef np.ndarray[double, ndim=1, mode="c"] levels = np.empty(max(n_x, 0), dtype=np.float64)
    cdef double meshLevel[1]
    cdef double noise[1]
    cdef int status = -1

    if not image.flags.writeable:
        raise ValueError('the image is read-only; its background is subtracted in place')
    if n_x < 1 or n_y < 1 or n_y > 65535:
        raise ValueError(f'an image of {n_y} rows by {n_x} columns cannot be reduced: '
                         f'1 to 65535 rows, 1 column at least')

    mesh = np.empty((c_meshBlocks(n_y), c_meshBlocks(n_x)), dtype=np.float64)
    with nogil:
         status = c_smoothBackground(<int *>image.data, n_x, n_y, <double *>mesh.data, meshLevel)
         if status >= 0:
              status = c_subtractSmoothBackground(<int *>image.data, n_x, n_y, <double *>mesh.data, meshLevel[0])
         if status >= 0:
              status = c_columnLevels(<int *>image.data, n_x, n_y, <double *>levels.data, noise)
         if status >= 0:
              status = c_subtractColumnLevels(<int *>image.data, n_x, n_y, <double *>levels.data)

    if status < 0:
        raise MemoryError(f'no memory to subtract the background of an image of {n_y} rows by {n_x} columns')

    return dict(mesh=mesh, meshLevel=meshLevel[0], levels=levels, noise=noise[0])


def smoothDeviation(mesh, double meshLevel, shape, x, y):

    """

    What subtractBackground took off as smooth background at the pixel nearest to each position.

    mesh and meshLevel are those subtractBackground returned for an image of the given shape (rows,
    columns). A pixel is centred on its indices. NaN where the position is not on the image.

    """

    cdef np.ndarray[double, ndim=2, mode="c"] meshArray = np.ascontiguousarray(mesh, dtype=np.float64)
    cdef np.ndarray[double, ndim=1, mode="c"] xPos = np.ascontiguousarray(x, dtype=np.float64)
    cdef np.ndarray[double, ndim=1, mode="c"] yPos = np.ascontiguousarray(y, dtype=np.float64)
    cdef np.ndarray[double, ndim=1, mode="c"] deviation = np.empty(xPos.shape[0], dtype=np.float64)
    cdef int n = xPos.shape[0]
    cdef int n_x = shape[1], n_y = shape[0]

    if yPos.shape[0] != n:
        raise ValueError(f'{n} x positions for {yPos.shape[0]} y positions')
    if meshArray.shape[0] != c_meshBlocks(n_y) or meshArray.shape[1] != c_meshBlocks(n_x):
        raise ValueError(f'a mesh of {meshArray.shape[0]} by {meshArray.shape[1]} blocks is not that of an '
                         f'image of {n_y} rows by {n_x} columns')

    with nogil:
         c_smoothDeviation(<double *>meshArray.data, meshLevel, n_x, n_y, <double *>xPos.data, <double *>yPos.data, n, <double *>deviation.data)

    return deviation


def apertureFlux(np.ndarray[int, ndim=2, mode="c"] image, x, y, double radius):

    """

    Sum of a background-free image within radius pixels of each position.

    A pixel is centred on its indices. NaN where the position is not on the image or a pixel centred
    within the square bounding the aperture is off it. radius must be finite and positive.

    """

    cdef np.ndarray[double, ndim=1, mode="c"] xPos = np.ascontiguousarray(x, dtype=np.float64)
    cdef np.ndarray[double, ndim=1, mode="c"] yPos = np.ascontiguousarray(y, dtype=np.float64)
    cdef np.ndarray[double, ndim=1, mode="c"] flux = np.empty(xPos.shape[0], dtype=np.float64)
    cdef int n = xPos.shape[0]

    if yPos.shape[0] != n:
        raise ValueError(f'{n} x positions for {yPos.shape[0]} y positions')
    if not (0 < radius < 1e6):
        raise ValueError(f'an aperture of radius {radius} pixels')

    with nogil:
         c_apertureFlux(<int *>image.data, image.shape[1], image.shape[0], <double *>xPos.data, <double *>yPos.data, n, radius, <double *>flux.data)

    return flux
