#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <pthread.h> 
#include <fitsio.h>
#include "centroid.h"
#include "centroid_types.h"
#include <stdbool.h>
 
// create new node
struct QNode* newNode(long k)
{
    struct QNode* temp
        = (struct QNode*)malloc(sizeof(struct QNode));
    temp->key = k;
    temp->next = NULL;
    return temp;
}
 
// create empty queue
struct Queue* createQueue(void)
{
    struct Queue* q
        = (struct Queue*)malloc(sizeof(struct Queue));
    q->front = q->rear = NULL;
    return q;
}
 
// add a eleemnt to queue
void enQueue(struct Queue* q, long k)
{
    // new node
    struct QNode* temp = newNode(k);
 
    // If queue is empty, then new node is front and rear
    // both
    if (q->rear == NULL) {
        q->front = q->rear = temp;
        return;
    }
 
    // Add the new node at the end of queue and change rear
    q->rear->next = temp;
    q->rear = temp;
}
 
// remove element from queue
void deQueue(struct Queue* q)
{
    // If queue is empty, return NULL.
    if (q->front == NULL)
        return;
 
    // Store previous front and move front one node ahead
    struct QNode* temp = q->front;
 
    q->front = q->front->next;
 
    // If front becomes NULL, then change rear also as NULL
    if (q->front == NULL)
        q->rear = NULL;
 
    free(temp);
}

bool isValid(int *image, int *mask, long xsize, long ysize, long i, long j, long thresh)
{

  // is the pixel inside the region, above the threshold and unchecked in the mask?
  // if so return true

  // first check for in region
  if(i < 0 || i >= xsize || j < 0 || j >= ysize)
    {
      return false;
    }

  // then check mask
  long pixInd = getInd2D(i, j, xsize);
  if(image[pixInd] < thresh || mask[pixInd] > 0)
    {
      return false;
    }
  else
    {

      return true;
    }
  
}

int running(int *image, long pixInd, long i, long j, long *bx, long *by, long *tt, long *bx2, long *by2, long *bxy, long *peak)
{

  /* keep running totalls for the peak value, and unweighted first and second moments */
  
  (*bx) = (*bx) + image[pixInd] * i;
  (*by) = (*by) + image[pixInd] * j;
  (*tt) = (*tt) + image[pixInd];
  (*bx2) = (*bx2) + image[pixInd] * i * i;
  (*by2) = (*by2) + image[pixInd] * j * j;
  (*bxy) = (*bxy) + image[pixInd] * i * j;

  // check for peak pixel
  if(image[pixInd] > (*peak))
    {
      (*peak) = image[pixInd];
    }
  return 0;
}


/* Two parts of a region are separate spots when the level where they meet lies below the fainter peak by at least
   this fraction of its height above the threshold, both hold nmin pixels at that level, and their peaks are at
   least minSeparation pixels apart. */
#define SPLIT_DEPTH 0.5

typedef struct regionPixel
{
  int value;
  long local;  //place in the region's list of pixels
} regionPixel;

static int compareDescending(const void *a, const void *b)
{
  /* higher value first; on equal values, the earlier in the list */
  const regionPixel *p = (const regionPixel *)a, *q = (const regionPixel *)b;
  if(p->value != q->value)
    {
      return p->value > q->value ? -1 : 1;
    }
  return (p->local > q->local) - (p->local < q->local);
}

static long findRoot(long *parent, long k)
{
  while(parent[k] != k)
    {
      parent[k] = parent[parent[k]];
      k = parent[k];
    }
  return k;
}

static struct cand_point *makeCandidate(long bx, long by, long tt, long bx2, long by2, long bxy, long peak,
					double npt, long i, long j, int nmin, int boxsize, long xsize, long ysize)
{
  /* candidate from the sums of a set of pixels, positions relative to (i, j); NULL when it holds fewer than nmin
     pixels, or lies near the edge of the image */

  double xval = ((double)bx / (double)tt) + i;
  double yval = ((double)by / (double)tt) + j;

  // add a margin to the boxsize for filtering edges, to account for situations where there is an
  // offset between the initial guess and the final position where the final position is closer to the
  // edge
  float boxsizeFudge = boxsize*1.5;

  if((npt >= nmin) && (xval > boxsizeFudge * 2) && (xval < (xsize - boxsizeFudge * 2)) && (yval > boxsizeFudge * 2) && (yval  < (ysize - boxsizeFudge * 2)))
    {
      struct cand_point *cand_curr = (struct cand_point*)malloc(sizeof(struct cand_point));
      if(cand_curr == NULL)
	{
	  return NULL;
	}
      cand_curr->x = xval;
      cand_curr->y = yval;
      cand_curr->x2 = (double)bx2 / (double)tt - (double)bx / (double)tt * ((double)bx / (double)tt);
      cand_curr->y2 = (double)by2 / (double)tt - (double)by / (double)tt * ((double)by / (double)tt);
      cand_curr->xy = (double)bxy / (double)tt - (double)bx / (double)tt * ((double)by / (double)tt);
      cand_curr->peak = (double)peak;
      cand_curr->npt = npt;
      cand_curr->next = NULL;
      return cand_curr;
    }
  return NULL;
}

static int separateParts(long brighter, long fainter, int level, const long *size, const int *peak,
			 const long *peakPix, long xsize, int thresh, int nmin, double minSeparation)
{
  /* whether two parts meeting at level stay separate (see SPLIT_DEPTH); fainter has the lower or equal peak */
  const double dx = (double)(peakPix[brighter] % xsize - peakPix[fainter] % xsize);
  const double dy = (double)(peakPix[brighter] / xsize - peakPix[fainter] / xsize);

  return (size[brighter] >= nmin) && (size[fainter] >= nmin) && (peak[fainter] > thresh) &&
    ((double)peak[fainter] - level >= SPLIT_DEPTH * ((double)peak[fainter] - thresh)) &&
    (dx * dx + dy * dy >= minSeparation * minSeparation);
}

static long splitRegion(int *image, int *mask, long xsize, long ysize, long *pix, long npt, int thresh, int nmin,
			double minSeparation, long *label)
{
  /* Split a region at its peaks: its pixels are taken from the highest down. The parts a pixel touches are taken
     from the highest peak down; each merges into the first part kept before it that it is not separate from (see
     separateParts), or is kept. The pixel then joins the part of its brightest neighbour, or starts a part when
     it touches none. label[k] is set to the part of pixel pix[k]; returns the number of parts, or -1 when memory
     is short. mask holds, for each pixel of the region, its place in pix plus one. */

  regionPixel *order = malloc(sizeof(regionPixel) * npt);
  long *parent = malloc(sizeof(long) * npt);
  long *size = malloc(sizeof(long) * npt);
  int *peak = malloc(sizeof(int) * npt);
  long *peakPix = malloc(sizeof(long) * npt);  //the pixel of the peak of each part
  long k, r, n, nParts = 0;

  if(order == NULL || parent == NULL || size == NULL || peak == NULL || peakPix == NULL)
    {
      free(order);
      free(parent);
      free(size);
      free(peak);
      free(peakPix);
      return -1;
    }

  for(k = 0; k < npt; k++)
    {
      order[k].value = image[pix[k]];
      order[k].local = k;
      parent[k] = -1;
    }
  qsort(order, npt, sizeof(regionPixel), compareDescending);

  for(r = 0; r < npt; r++)
    {
      const long q = order[r].local;
      const int value = order[r].value;
      const long x = pix[q] % xsize, y = pix[q] / xsize;
      const long nx[4] = {x + 1, x - 1, x, x};
      const long ny[4] = {y, y, y + 1, y - 1};
      long roots[4], kept[4], brightest = -1;
      int nRoots = 0, nKept = 0, a, b;

      // the parts of the processed neighbours of the pixel, each once, and its brightest processed neighbour
      for(n = 0; n < 4; n++)
	{
	  if(nx[n] < 0 || nx[n] >= xsize || ny[n] < 0 || ny[n] >= ysize)
	    {
	      continue;
	    }
	  const long m = mask[getInd2D(nx[n], ny[n], xsize)] - 1;
	  if(m < 0 || m >= npt || pix[m] != getInd2D(nx[n], ny[n], xsize) || parent[m] < 0)
	    {
	      continue;
	    }
	  if(brightest < 0 || image[pix[m]] > image[pix[brightest]])
	    {
	      brightest = m;
	    }
	  const long root = findRoot(parent, m);
	  int seen = 0;
	  for(a = 0; a < nRoots; a++)
	    {
	      seen |= (roots[a] == root);
	    }
	  if(!seen)
	    {
	      roots[nRoots++] = root;
	    }
	}

      if(nRoots == 0)
	{
	  parent[q] = q;
	  size[q] = 1;
	  peak[q] = value;
	  peakPix[q] = pix[q];
	  continue;
	}

      // highest peak first; on equal peaks, the earlier part
      for(a = 1; a < nRoots; a++)
	{
	  for(b = a; b > 0 && (peak[roots[b]] > peak[roots[b - 1]] ||
			       (peak[roots[b]] == peak[roots[b - 1]] && roots[b] < roots[b - 1])); b--)
	    {
	      const long t = roots[b];
	      roots[b] = roots[b - 1];
	      roots[b - 1] = t;
	    }
	}

      for(a = 0; a < nRoots; a++)
	{
	  const long part = roots[a];
	  long into = -1;
	  for(b = 0; b < nKept && into < 0; b++)
	    {
	      if(!separateParts(kept[b], part, value, size, peak, peakPix, xsize, thresh, nmin, minSeparation))
		{
		  into = kept[b];
		}
	    }
	  if(into < 0)
	    {
	      kept[nKept++] = part;
	    }
	  else
	    {
	      parent[part] = into;
	      size[into] += size[part];
	    }
	}

      const long home = findRoot(parent, brightest);
      parent[q] = home;
      size[home] += 1;
    }

  for(k = 0; k < npt; k++)
    {
      label[k] = findRoot(parent, k);
      nParts += (label[k] == k);
    }

  free(order);
  free(parent);
  free(size);
  free(peak);
  free(peakPix);
  return nParts;
}

struct cand_point *idSpot(int *image, int **mask, long xsize, long ysize, long i, long j, int thresh, int nmin, int boxsize)
{

  /*
      get the parameters for candidate spots. This uses a standard flood fill algorithm, starting from the
      first detected spot and finding all contiguous points above the threshold, not considering diagonal points.
      A region of at least 2 nmin pixels is split into parts at its peaks (see splitRegion), whose peaks are at
      least boxsize + 1 pixels apart, and each part is a candidate spot.

      Input:
         image: input raw image
         mask: integer array to keep track of which points have been assigned to a spot
	 i,j: pixel coordinates of first detected spot above the threshold
	 thresh: threshold value
	 nmin: minimum size of spot to be considered valid, to filter out hot pixels.

     Output:
        list of cand_point structures, each containing the first and second moments, peak value and number of
	points of a candidate spot; NULL when there is none.

	updated mask file
  */

  long bx = 0;
  long by = 0;
  long tt = 0;
  long bx2 = 0;
  long by2 = 0;
  long bxy = 0;
  long peak = 0;

  long pixInd;
  long posX, posY;
  double npt = 0;
  struct Queue* xList = createQueue();
  struct Queue* yList = createQueue();

  // pixels of the region, in the order they are found; NULL when memory is short, and the region is not split
  long nPix = 0, capacity = 256;
  long *pix = malloc(sizeof(long) * capacity);

  // add the first point to the queue and mark in the mask
  enQueue(xList, i);
  enQueue(yList, j);

  // reference point to subtract off running totals
  long xRef = i;
  long yRef = j;

  // do the first pixel in the list

  // index of pixel
  pixInd = getInd2D(i, j, xsize);

  // get the starting points
  posX = (xList->front)->key;
  posY = (yList->front)->key;

  // set mask at starting point to its place in the list of pixels plus one
  if(pix != NULL)
    {
      pix[nPix++] = pixInd;
    }
  (*mask)[pixInd] = 1;
  int val;

  int listSize = 1;  // number of points in the queue

  // update running totals and number fo points
  val = running(image, pixInd, posX - xRef, posY - yRef, &bx, &by, &tt, &bx2, &by2, &bxy, &peak);
  npt += 1.;

  // while the queues have points in the them
  while(listSize > 0)
    {

      // get the next position and remove from queue and decrement queue size
      posX = (xList->front)->key;
      posY = (yList->front)->key;
      deQueue(xList);
      deQueue(yList);

      listSize -=1;

      // check the up, down, left, right pixels; a valid one is marked in the mask, added to the queue and to
      // the list of pixels, and to the running totals for the first and second moments and peak. Positions
      // are taken relative to the reference pixel to avoid over/underflow in the math.
      const long nx[4] = {posX + 1, posX - 1, posX, posX};
      const long ny[4] = {posY, posY, posY + 1, posY - 1};
      int n;
      for(n = 0; n < 4; n++)
	{
	  if(isValid(image, (*mask), xsize, ysize, nx[n], ny[n], thresh))
	    {
	      pixInd = getInd2D(nx[n], ny[n], xsize);
	      if(pix != NULL && nPix == capacity)
		{
		  long *grown = realloc(pix, sizeof(long) * capacity * 2);
		  if(grown == NULL)
		    {
		      free(pix);
		    }
		  pix = grown;
		  capacity *= 2;
		}
	      if(pix != NULL)
		{
		  pix[nPix++] = pixInd;
		  (*mask)[pixInd] = (int)nPix;
		}
	      else
		{
		  (*mask)[pixInd] = 1;
		}
	      enQueue(xList, nx[n]);
	      enQueue(yList, ny[n]);
	      listSize += 1;
	      val = running(image, pixInd, nx[n] - xRef, ny[n] - yRef, &bx, &by, &tt, &bx2, &by2, &bxy, &peak);
	      npt += 1.;
	    }
	}
    }

  free(xList);
  free(yList);
  (void)val;

  long *label = NULL;
  long nParts = 1;
  if(pix != NULL && nPix >= 2 * nmin)
    {
      label = malloc(sizeof(long) * nPix);
      nParts = label == NULL ? -1 : splitRegion(image, *mask, xsize, ysize, pix, nPix, thresh, nmin, boxsize + 1.0,
								     label);
    }

  struct cand_point *cand_head = NULL;
  if(nParts <= 1)
    {
      cand_head = makeCandidate(bx, by, tt, bx2, by2, bxy, peak, npt, i, j, nmin, boxsize, xsize, ysize);
    }
  else
    {
      // sums over the pixels of each part, and their number, indexed by the place of the part's root in the list
      // of the region's pixels
      long *sums = calloc((size_t)nPix * 8, sizeof(long));
      long k;
      if(sums == NULL)
	{
	  cand_head = makeCandidate(bx, by, tt, bx2, by2, bxy, peak, npt, i, j, nmin, boxsize, xsize, ysize);
	}
      else
	{
	  for(k = 0; k < nPix; k++)
	    {
	      long *s = sums + 8 * label[k];
	      const long x = pix[k] % xsize - xRef, y = pix[k] / xsize - yRef;
	      running(image, pix[k], x, y, &s[0], &s[1], &s[2], &s[3], &s[4], &s[5], &s[6]);
	      s[7] += 1;
	    }
	  for(k = nPix - 1; k >= 0; k--)
	    {
	      if(label[k] != k)
		{
		  continue;
		}
	      const long *s = sums + 8 * k;
	      struct cand_point *cand = makeCandidate(s[0], s[1], s[2], s[3], s[4], s[5], s[6], (double)s[7], i, j,
						      nmin, boxsize, xsize, ysize);
	      if(cand != NULL)
		{
		  cand->next = cand_head;
		  cand_head = cand;
		}
	    }
	  free(sums);
	}
    }

  free(label);
  free(pix);
  return cand_head;
}


int *getParams(struct cand_point *cand_list, double *fwhmx, double *fwhmy)
{

  /* get average fwhm x and y from the whole region. No longer used, but kept for debugging purposes */
  double n = 0;

  struct cand_point *cand_curr=cand_list;
  while(cand_curr!=NULL)
    {
      (*fwhmx) += cand_curr->x2;
      (*fwhmy )+= cand_curr->y2;
      n += 1;
      cand_curr = cand_curr->next;
    }
  (*fwhmx) = (*fwhmx) / n;
  (*fwhmy) = (*fwhmy) / n;
	  
  return 0;

}


int getInd2D(int j, int i, int size)
  {

    /*index management for 2D arrays*/
    return i * size + j;
  }


int maxValI(int val1, int val2)
{

  /*return maximum of two values (integer) */
  
  if(val1 > val2)
    {
      return val1;
    }
  else
    {
      return val2;
    }
}


double maxValD(double val1, double val2)
{

  /*return maximum of two values (double) */

  if(val1 > val2)
    {
      return val1;
    }
  else
    {
      return val2;
    }
}
    
struct cand_point *getRegions(int *image, int thresh1, int thresh2, int boxsize, int boxsize1, int xsize, int ysize, int nmin, int **mask, int *npoints, int verbose)
{

  /* when passed an image, finds regions of 4-connected pixels above the threshold, and a candidate spot for
     each part of a region (see idSpot).

     input:

     image - input image;
     xsize, ysize  dimensions of the image
     thresh1 - threshold for finding a pixel to start the region
     thresh2 - threshold for finding pixels in the region 
             - these two are different in order to start 
	       the detection close to the centre of the PSF, rather than at the edge.

     boxsize: boxsize for searching for pixels. 
     nmin, minimum  size of regions
     mask: integer mask file showing location of regions; for debugging purposes. 
     verbose: flag for diagnostic output

     returns: 

     list of structures containing the centroids and other parameters
     
     (also npoints: number of points found, mask: mask array for diagnostic purposes)

   */

  long i, j;
  int pixInd;
  struct cand_point *cand_head = NULL;
  struct cand_point *cand_curr = NULL;
  (*npoints) = 0;

  if(verbose == 1)
    {
      printf("Finding Regions\n");
      printf("threshes = %d %d\n", thresh1, thresh2);
      printf("boxes = %d %d\n", boxsize, boxsize1);
      
    }

  //cycle through the image
  for (i = 0; i < xsize; i++)
    {
      for (j = 0; j < ysize; j++)
	{
	  //first, find a pixel in the region, using the higher threshold
	  pixInd = getInd2D(i, j, xsize);
	  //is it above the threshold, and not previously chedked
	  if((image[pixInd] > thresh1) && ((*mask)[pixInd]==0))
	    {

	      /* get the candidate spots of the region, their positions and sizes */
	      cand_curr = idSpot(image, mask, xsize,  ysize, i, j, thresh1, nmin, boxsize);

	      while(cand_curr != NULL)
		{
		  struct cand_point *next = cand_curr->next;
		  cand_curr->next = cand_head;
		  cand_head = cand_curr;
		  (*npoints) += 1;
		  cand_curr = next;
		}

	    }
	}
    }

  printf("npoints = %d\n", (*npoints));
  return cand_head;
}

double *windowedPos(int *image, double x,  double y, int boxsize, double fwhmx, double fwhmy, int maxIt, int xsize, int ysize, int verbose)
  {

    /*
      calculate windows posiitions for a single PSF region. Based on the SEXtractor
      windowed parameters (ref). 

      input
        image: image
	xsize,ysize: size of image
	x,y: initial guesses for central position (isophotal values)
	boxsize: boxsize for windowing
	fwhm: estimate of the FWHM. 
	maxIt: maximum number of iterations. 
	precision: required precision for iteration

     */
    //required precision, in pixels, on both axes
    double precision = 1e-4;
    
    //parameter for windowing
    double swinx = fwhmx / sqrt(8. * log(2.));
    double swiny = fwhmy / sqrt(8. * log(2.));

    //initialize the variables
    
    int nIt = 0;
    double dx = 10;
    double dy = 10;

    int pixInd;

    double xsum, ysum, nsumx, nsumy, ri, wix, wiy;
    int boxsize2 = boxsize * boxsize;

    int i,j;

    // set region over which to calculate windowed centroid
    int xmin = round(x - boxsize);
    int xmax = round(x + boxsize + 1);
    int ymin = round(y - boxsize);
    int ymax = round(y + boxsize + 1);

    // keep the region on the image: columns xmin..xmax, rows ymin..ymax-1
    if(xmin < 0)
      {
	xmin = 0;
      }
    if(xmax > xsize - 1)
      {
	xmax = xsize - 1;
      }
    if(ymin < 0)
      {
	ymin = 0;
      }
    if(ymax > ysize)
      {
	ymax = ysize;
      }
    
    double xwin1, ywin1;

    // reference position, subtracted for sane math
    int iRef = round(x);
    int jRef = round(y);
    double xwin = x - (double)iRef;
    double ywin = y - (double)jRef;
    
    double ii, jj;
    int nn = 0;

    // the starting position, when no iteration is made
    xwin1 = xwin;
    ywin1 = ywin;
    
    //cycle through until precision is met *or* maxIt is reached
    while(((dx > precision) || (dy > precision)) && (nIt < maxIt))
      {
	xsum = 0.;
	ysum = 0.;
	nsumx = 0.;
	nsumy = 0.;

	//sum over the region
	nn = 0;
	for(i = xmin; i <= xmax; i++)
	  {
	    for(j = ymin; j < ymax; j++)
	      {

		ii = (double)(i-iRef);
		jj = (double)(j-jRef);
		
		//circular aperture
		ri = (ii-xwin)*(ii-xwin)+(jj-ywin)*(jj-ywin);
		if(ri < (double)boxsize2)
		  {
		    
		    //calculate the values
		    pixInd = getInd2D(i, j, xsize);;
		    
		    wix = exp(-ri/(2.*swinx*swinx));
		    wiy = exp(-ri/(2.*swiny*swiny));
		    
		    xsum += wix * (double)image[pixInd] * (ii - xwin);
		    ysum += wiy * (double)image[pixInd] * (jj - ywin);
		    nsumx += wix * (double)image[pixInd];
		    nsumy += wiy * (double)image[pixInd];
		    nn = nn + 1;
		  }
	      }
	  }
	//new value, check for precision

	xwin1 = xwin + 2 * xsum / nsumx;
	ywin1 = ywin +2 * ysum / nsumy;

	dx = fabs(xwin - xwin1);
	dy = fabs(ywin - ywin1);
	nIt = nIt + 1;

	xwin = xwin1;
	ywin = ywin1;
      }


    
    //finally, assign the results and pass back.
    double *result = malloc(sizeof(double) * 4);
    if(result == NULL)
      {
	return NULL;
      }

    result[0] = xwin1 + (double)iRef;
    result[1] = ywin1 + (double)jRef;



    
    result[2] = (double)nIt;
    result[3] = (double)nn; // number of points in calculation, for checking duplicates

    return result;
  }
    

  
  
