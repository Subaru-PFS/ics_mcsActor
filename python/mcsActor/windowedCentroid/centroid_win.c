#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <pthread.h> 
#include "centroid_types.h"
#include "centroid.h"
#include "background.h"

//Definitions for parallizing the code (NTHREAD=# of cores)

#define XSPLIT  4//# of subregions in X direction 
#define YSPLIT  4//# of subregions in Y direction
#define NTHREAD 16//# of cores

//toggle screen output for debugging/testing 

 
//--------------------------------------------------//

void freeAll(struct cand_point **head)
{

  /*routine to free the list of structures*/

  struct cand_point* current = *head;
  struct cand_point* next = NULL;
  while (current != NULL)
    {
      next = current->next;
      free(current);
      current = next;
    }
  *head = NULL;
}
//--------------------------------------------------//

void measureFlux(const int *image, int n_x, int n_y, struct centroids *output, int n, double aperture)
{
  /* flux of each spot within aperture pixels of its centroid (see apertureSum); NaN when aperture is not
     positive */
  int i;

  for(i = 0; i < n; i++)
    {
      if(aperture > 0)
	{
	  output[i].flux = apertureSum(image, n_x, n_y, output[i].x, output[i].y, aperture);
	}
      else
	{
	  output[i].flux = NAN;
	}
    }
}
//--------------------------------------------------//
void* subimage_Thread(void *arg)
{

  /* do the find algorithm on a subimage */

  /* set the variables for the routine from the structure (threaded part) */

  int n_x = ((struct thread_data*)arg)->n_x;         //x dimension of image
  int n_y = ((struct thread_data*)arg)->n_y;         //x dimension of image
  int *image = NULL;          //image
  int *imagemask = calloc((size_t)n_x * n_y, sizeof(int));

  

 
  //list to contain the guesses

  struct cand_point *cand_curr = NULL;
 
  image = ((struct thread_data*)arg)->image;            

  int thresh1 = ((struct thread_data*)arg)->thresh1;          //data threshold
  double fwhmx = ((struct thread_data*)arg)->fwhmx;          //fwhm
  int boxFind = ((struct thread_data*)arg)->boxFind;      //box size for mpfit
  int nmin = ((struct thread_data*)arg)->nmin;          //data threshold
  int thresh2 = ((struct thread_data*)arg)->thresh2;          //data threshold
  double fwhmy = ((struct thread_data*)arg)->fwhmy;          //fwhm
  int boxCent = ((struct thread_data*)arg)->boxCent;      //box size for mpfit
  int maxIt = ((struct thread_data*)arg)->maxIt;          //data threshold

  struct cand_point *cand_head = ((struct thread_data*)arg)->cand_list;  //output list of found points
  int verbose = ((struct thread_data*)arg)->verbose;
  int np = ((struct thread_data*)arg)->np;


  struct cand_point *cand_list;

  if(imagemask == NULL)
    {
      ((struct thread_data*)arg)->cand_list = NULL;
      ((struct thread_data*)arg)->np = -1;
      free(image);
      return NULL;
    }
  
  if(verbose == 1)
    {
      printf("In Thread\n"); 
      printf("Starting Processing\n");
    }
  /*---------------------------------------------------------------*/

  if(verbose == 1)
  
    {
    printf("Finding Points\n"); 
    }


  /* get a list of candidate regions with weighted first/second moments */
  cand_list = getRegions(image, thresh1, thresh2, boxFind, boxCent, n_x, n_y, nmin, &imagemask, &np, verbose);

  /* exit with an intermediate values if there are too many points (threshold too low) */
  if(np > 10000)
    {
      ((struct thread_data*)arg)->cand_list = cand_list;
      ((struct thread_data*)arg)->np = np;
     
      //free memory
      free(image);
      free(imagemask);
      return NULL;
    }

  /* get the automatic paramters if desired */
  if((fwhmx == 0) || (fwhmy == 0))
    {
      getParams(cand_list, &fwhmx, &fwhmy);
    }
  
  /*---------------------------------------------------------------*/
  
  if(verbose == 1)
    {
      printf("Found %i points\n",np); 
      printf("Starting Centroiding \n"); 
    }

  /*---------------------------------------------------------------*/


  /* cycle through the detections and get windowed centroids */
  
  cand_curr = cand_list;
  double *centroidVal = NULL;

  int iii = 0;

  /* this stuff is for when we need to dump intermediate steps for debugging purposes */
  //char *filename = "dump.txt";
  //FILE *fp = fopen(filename, "w");


  while(cand_curr != NULL)
  {
    //get the center points of the possible detection, and its value

    centroidVal = windowedPos(image, cand_curr->x, cand_curr->y,  boxCent, fwhmx, fwhmy, maxIt, n_x, n_y, verbose);
    if(centroidVal == NULL)
      {
	freeAll(&cand_list);
	((struct thread_data*)arg)->cand_list = NULL;
	((struct thread_data*)arg)->np = -1;
	free(image);
	free(imagemask);
	return NULL;
      }


    /* dump initial guesses and final value to file */
    //fprintf(fp, "%lf %lf %lf %lf %lf %lf %lf %lf\n", cand_curr->x,  cand_curr->y,  centroidVal[0],  centroidVal[1],  centroidVal[2], cand_curr->x2, cand_curr->y2,  cand_curr->peak);

    /* overwrite the initial guess of position with the windowed version */
    cand_curr->x = centroidVal[0];
    cand_curr->y = centroidVal[1];
    cand_curr = cand_curr->next;
    free(centroidVal);
    iii = iii+1;


    
   	  //-----------------------------------------------------------//
	  
  }
  /* kept in for debugging purposes */
  //fclose(fp);

  if(verbose == 1)
    {
      printf("Finished Filtering/Centroiding\n");
      printf("Tidying Results\n");
    }

  //now assign the list back to the thread variable to pass it back
  ((struct thread_data*)arg)->cand_list = cand_list;
  ((struct thread_data*)arg)->np = np;

  //free memory
  free(image);
  free(imagemask);
  return NULL;
}

  /*-------------------------------------------------------------------------------------*/

typedef struct ranked
{
  struct cand_point *spot;
  int index;    //place in the list
} ranked;

static int comparePeaks(const void *a, const void *b)
{
  /* higher peak first; on equal peaks, the earlier in the list */
  const ranked *p = (const ranked *)a, *q = (const ranked *)b;
  if(p->spot->peak != q->spot->peak)
    {
      return p->spot->peak > q->spot->peak ? -1 : 1;
    }
  return (p->index > q->index) - (p->index < q->index);
}

  /*-------------------------------------------------------------------------------------*/

struct centroids *centroid(int *image, int n_x, int n_y, int thresh1, int thresh2, double fwhmx, double fwhmy,int boxFind, int boxCent,int *np, int nmin, int maxIt, int verbose, double aperture)
{

  /*main routine. parses input values, calls setup routine, divides up the threads, 
    runs the threads, combines and filters the outputs.

    Returns the spots, *np of them, in the order of the subimages; NULL with *np = -1 when memory for the
    subimages, the windowed centroids or the merge is short. When memory is short in the region search, a
    region is left unsplit or a spot is dropped, and the allocations of its queue are not checked. */

  // Initialize output structure
  struct centroids *output = NULL; 

  int ii, jj, i, j;          //counter variabls

  if(verbose == 1)
    {
      printf("Starting Program\n");
      printf("  n_x = %d\n", n_x);
      printf("  n_y = %d\n", n_y);
      printf("  boxFind = %d\n", boxFind);
      printf("  boxCent = %d\n", boxCent);
      printf("  fwhmx = %lf\n", fwhmx);
      printf("  fwhmy = %lf\n", fwhmy);
      printf("  thresh1 = %d\n", thresh1);
      printf("  thresh2 = %d\n", thresh2);
      printf("  nmin   = %d\n", nmin);
      printf("  maxIt   = %d\n", maxIt);
      printf("  aperture = %lf\n", aperture);
      
    }

  /*------------------------------------------------------------*/

  //Arrays for threading

  struct thread_data thread_data_array[NTHREAD];
  pthread_t pth[NTHREAD]; //PTRHEAD VARIABLE
  int started[NTHREAD];   //whether the subimage runs on a thread of its own
  int failed = 0;

  //first and last pixel values for subregions, counted from 1
  int fpix0;
  int lpix0;
  int fpix1;
  int lpix1;
  int nx, ny;

  struct cand_point *top_val = NULL;     //top of list
  struct cand_point *cand_val = NULL;  //List of points
  
  double rmin = boxFind + 1;  //radius to look for duplicate/false points

  /*------------------------------------------------------------*/

  /* boxsize is maximum of input boxes *///
  int boxsize = maxValI(boxCent, boxFind);

  //Cycle through the subimages and set up the threading variables
  int ind;
  long ind1, ind2;
  
  //Split the image in X and Y directions
  for (ii = 0;ii < XSPLIT; ii++)
    {
      for (jj = 0;jj < YSPLIT ;jj++)
	{

	  ind = ii + XSPLIT * jj;
	  started[ind] = 0;

	  /*Calculate boundaries of subimages. Different cases for subrejions on the edge of the image,
	    or interior, to properly calculate the overlaps; none reaches beyond the image. */

	  //Edge of the whole image at -X side 
	  if(ii == 0)
	    {
	      fpix0 = 1;
	    }
	  //Split between interior split on -X side
	  else
	    {
	      fpix0 = ii * n_x / XSPLIT + 1 - boxsize * 5;
	    }
	  //Edge of the whole image at +X side 
	  if(ii == XSPLIT - 1)
	    {
	      lpix0 = n_x - 1;
	    }
	  //Split between interior split on  +X side
	  else
	    {
	      lpix0 = (ii + 1) * n_x / XSPLIT + boxsize * 5;
	    }
	  //Edge of the whole image at -Y side 
	  if(jj == 0)
	    {
	      fpix1 = 1;

	    }
	  //Split between interior split on -Y side
	  else
	    {
	      fpix1 = jj * n_y / YSPLIT + 1 - boxsize * 5;

	    }
	  //Edge of the whole image at +Y side 
	  if(jj == YSPLIT - 1)
	    {
	      lpix1 = n_y - 1;
	    }
	  //Split between interior split on +Y side
	  else
	    {
	      lpix1 = (jj + 1) * n_y / YSPLIT + boxsize * 5;
	    }
	  if(fpix0 < 1)
	    {
	      fpix0 = 1;
	    }
	  if(lpix0 > n_x - 1)
	    {
	      lpix0 = n_x - 1;
	    }
	  if(fpix1 < 1)
	    {
	      fpix1 = 1;
	    }
	  if(lpix1 > n_y - 1)
	    {
	      lpix1 = n_y - 1;
	    }

	  //Calculate size of subimage 
	  nx = lpix0 - fpix0 + 1;
	  ny = lpix1 - fpix1 + 1;

	  //Set the values that need to be passed (same variable names as defined above)

	  thread_data_array[ind].n_x = nx;
	  thread_data_array[ind].n_y = ny;
	  thread_data_array[ind].fpix0 = fpix0;  
	  thread_data_array[ind].fpix1 = fpix1;  
	  thread_data_array[ind].thresh1 = thresh1;        
	  thread_data_array[ind].thresh2 = thresh2;        
	  thread_data_array[ind].fwhmx = fwhmx;        
	  thread_data_array[ind].fwhmy = fwhmy;        
	  thread_data_array[ind].boxFind = boxFind;
	  thread_data_array[ind].boxCent = boxCent;
	  thread_data_array[ind].nmin = nmin;
	  thread_data_array[ind].maxIt = maxIt;
	  thread_data_array[ind].cand_list = NULL;
	  thread_data_array[ind].verbose = verbose;
	  thread_data_array[ind].np = 0;
	  thread_data_array[ind].image = NULL;

	  if(nx < 1 || ny < 1 || failed)
	    {
	      continue;
	    }
	  thread_data_array[ind].image = malloc((size_t)nx * ny * sizeof(int));
	  if(thread_data_array[ind].image == NULL)
	    {
	      failed = 1;
	      continue;
	    }
	  
	  //Assign the image data 
	  for(i = 0; i < ny; i++)
	    {
	      for(j = 0; j < nx; j++)
		{
		  ind1 = (long)i * nx + j;
		  ind2 = (long)(i + fpix1 - 1) * n_x + (j + fpix0 - 1);
		  thread_data_array[ind].image[ind1] = image[ind2];
		  
		}
	    }

	  /* run the subimage on a thread of its own, or here when no thread can be created; the thread frees
	     the subimage */
	  if(pthread_create(&pth[ind], NULL, subimage_Thread, (void *) &thread_data_array[ind]) == 0)
	    {
	      started[ind] = 1;
	    }
	  else
	    {
	      subimage_Thread((void *) &thread_data_array[ind]);
	    }

	}
    }

  /*Join the threads. Note that the threads do not share resources,  so do not need to lock. Program will pause
    until all threads are done. */

    for (ii = 0; ii < NTHREAD; ii++)
      {
	if(started[ii])
	  {
	    pthread_join(pth[ii], NULL);
	  }
	if(thread_data_array[ii].np < 0)
	  {
	    failed = 1;
	  }
      }

    /*End of thread part. Now join the outputs of each thread, and transform to coordinates of the whole 
      image. */

    /* Chain the lists of the subimages in order, with every position moved to the coordinates of the whole
       image. */
    struct cand_point *tail = NULL;
    int nPoint = 0;

    for(ii = 0; ii < NTHREAD; ii++)
      {
	if(thread_data_array[ii].cand_list == NULL)
	  {
	    continue;
	  }
	nPoint = nPoint + thread_data_array[ii].np;
	for(cand_val = thread_data_array[ii].cand_list; cand_val != NULL; cand_val = cand_val->next)
	  {
	    cand_val->x = cand_val->x + thread_data_array[ii].fpix0 - 1;
	    cand_val->y = cand_val->y + thread_data_array[ii].fpix1 - 1;
	  }
	if(tail == NULL)
	  {
	    top_val = thread_data_array[ii].cand_list;
	  }
	else
	  {
	    tail->next = thread_data_array[ii].cand_list;
	  }
	for(tail = thread_data_array[ii].cand_list; tail->next != NULL; tail = tail->next)
	  {
	  }
      }

    if(failed)
      {
	freeAll(&top_val);
	np[0] = -1;
	return NULL;
      }

    /* exit out of the code if the number of points is too large
       there's a second exit because if nPoint is very large
       the O(n2) checking for duplicate points hangs the process
       copy over existing values, and the python level routine handles the 
       bookkeeping and DB stuff */

    if(nPoint > 10000)
      {

	int nMax = nPoint;
	output = malloc(sizeof(centroids)*nMax);
	if(output == NULL)
	  {
	    freeAll(&top_val);
	    np[0] = -1;
	    return NULL;
	  }
	cand_val = top_val;
	for(i = 0; i < nMax; i++)
	  {
	    output[i].x = cand_val->x;
	    output[i].y = cand_val->y;
	    output[i].x2 = cand_val->x2;
	    output[i].y2 = cand_val->y2;
	    output[i].peak = cand_val->peak;
	    output[i].xy = cand_val->xy;
	    output[i].back = NAN;
	    
	    cand_val = cand_val->next;
	  }

	measureFlux(image, n_x, n_y, output, nMax, aperture);

	freeAll(&top_val);
	np[0] = nPoint;

	return output;

      }

    /* Duplicates: of spots closer than rmin, the one with the highest peak is kept. Candidates are taken from
       the highest peak down, and kept unless a kept spot lies within rmin; on equal peaks the earlier in the
       list goes first. */
    ranked *sorted = malloc(sizeof(ranked) * (nPoint > 0 ? nPoint : 1));
    struct cand_point **kept = malloc(sizeof(struct cand_point *) * (nPoint > 0 ? nPoint : 1));
    char *keep = calloc(nPoint > 0 ? nPoint : 1, 1);
    int nKept = 0, k;

    output = malloc(sizeof(centroids) * (nPoint > 0 ? nPoint : 1));
    if(sorted == NULL || kept == NULL || keep == NULL || output == NULL)
      {
	free(sorted);
	free(kept);
	free(keep);
	free(output);
	freeAll(&top_val);
	np[0] = -1;
	return NULL;
      }
    i = 0;
    for(cand_val = top_val; cand_val != NULL; cand_val = cand_val->next)
      {
	sorted[i].spot = cand_val;
	sorted[i].index = i;
	i++;
      }
    qsort(sorted, nPoint, sizeof(ranked), comparePeaks);
    for(i = 0; i < nPoint; i++)
      {
	int duplicate = 0;
	for(k = 0; k < nKept; k++)
	  {
	    const double dx = sorted[i].spot->x - kept[k]->x, dy = sorted[i].spot->y - kept[k]->y;
	    if(dx * dx + dy * dy < rmin * rmin)
	      {
		duplicate = 1;
		break;
	      }
	  }
	if(!duplicate)
	  {
	    kept[nKept++] = sorted[i].spot;
	    keep[sorted[i].index] = 1;
	  }
      }

  //assign the results to the appropriate variables to pass back, in the order of the list
  i = 0;
  k = 0;
  for(cand_val = top_val; cand_val != NULL; cand_val = cand_val->next, k++)
    {
      if(!keep[k])
	{
	  continue;
	}
      output[i].x = cand_val->x;
      output[i].y = cand_val->y;
      output[i].x2 = cand_val->x2;
      output[i].y2 = cand_val->y2;
      output[i].peak = cand_val->peak;
      output[i].xy = cand_val->xy;
      output[i].back = NAN;
      i++;
    }
  free(sorted);
  free(kept);
  free(keep);

  measureFlux(image, n_x, n_y, output, nKept, aperture);

  np[0] = nKept;
  
  // and free memory
  freeAll(&top_val);
		     
  return output;

}

/*--------------------------------------------------------*/
