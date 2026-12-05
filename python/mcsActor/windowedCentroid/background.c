/* Background of an image: a smooth background and the level of each column, their subtraction, the noise of
   what is left, and the flux of spots on the result. */
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#include "background.h"

/* Threads each pass over the image is split between. */
#define NTHREADS 8

/* Bins, 1 ADU wide, of the histogram each column is reduced with. */
#define NBINS 1024

/* Fraction of a Gaussian below one standard deviation under its mean. */
#define LOWER_FRACTION 0.15865525393145707

/* Side, in pixels, of the blocks whose medians make the smooth background of an image. */
#define MESH_SIZE 256

/* Step, in rows, of the pixels of a block whose median is taken: every column, every 4th row, about 16000
   pixels, the median good to 0.1 ADU at the noise of a frame. Every column is kept, so that each block holds
   the same mixture of column levels. */
#define MESH_STEP 4

typedef void (*rangeTask)(void *context, int first, int last);

typedef struct rangeJob
{
  rangeTask task;
  void *context;
  int first;
  int last;
} rangeJob;

static void *runRange(void *arg)
{
  const rangeJob *job = (const rangeJob *)arg;
  job->task(job->context, job->first, job->last);
  return NULL;
}

static void overRanges(rangeTask task, void *context, int n)
{
  /* task over 0..n-1, split into NTHREADS consecutive ranges run in parallel; a range whose thread cannot be
     started runs in this one */
  pthread_t threads[NTHREADS];
  rangeJob jobs[NTHREADS];
  int started[NTHREADS];
  int t;

  for(t = 0; t < NTHREADS; t++)
    {
      jobs[t].task = task;
      jobs[t].context = context;
      jobs[t].first = (int)((long)t * n / NTHREADS);
      jobs[t].last = (int)((long)(t + 1) * n / NTHREADS);
      started[t] = jobs[t].last > jobs[t].first && pthread_create(threads + t, NULL, runRange, jobs + t) == 0;
    }
  for(t = 0; t < NTHREADS; t++)
    {
      if(started[t])
	{
	  pthread_join(threads[t], NULL);
	}
      else if(jobs[t].last > jobs[t].first)
	{
	  runRange(jobs + t);
	}
    }
}

static int compareInt(const void *a, const void *b)
{
  int x = *(const int *)a, y = *(const int *)b;
  return (x > y) - (x < y);
}

static int sampleMedian(const int *image, long n)
{
  /* median of a regular sample of about 4000 pixels */
  enum { NSAMPLE = 4001 };
  int sample[NSAMPLE];
  long step = n / NSAMPLE;
  int count = 0;
  long i;

  if(step < 1)
    {
      step = 1;
    }
  for(i = step / 2; i < n && count < NSAMPLE; i += step)
    {
      sample[count++] = image[i];
    }
  qsort(sample, count, sizeof(int), compareInt);
  return sample[count / 2];
}

static int sortedColumn(const int *image, int n_x, int n_y, int x, const int *ranks, double *values)
{
  /* the four order statistics of column x, by sorting it; 0 when memory is short */
  int *column = malloc(sizeof(int) * n_y);
  int y, k;

  if(column == NULL)
    {
      return 0;
    }
  for(y = 0; y < n_y; y++)
    {
      column[y] = image[(long)y * n_x + x];
    }
  qsort(column, n_y, sizeof(int), compareInt);
  for(k = 0; k < 4; k++)
    {
      values[k] = column[ranks[k]];
    }
  free(column);
  return 1;
}

static int histogramColumn(const unsigned short *histogram, int below, int low, const int *ranks, double *values)
{
  /* the four order statistics of a column from its histogram; ranks ascend.
     Returns 0 when one of them lies outside the histogram. */
  int cumulative = below, bin = 0, k;

  for(k = 0; k < 4; k++)
    {
      if(ranks[k] < below)
	{
	  return 0;
	}
      while(bin < NBINS && cumulative + histogram[bin] <= ranks[k])
	{
	  cumulative += histogram[bin];
	  bin++;
	}
      if(bin == NBINS)
	{
	  return 0;
	}
      values[k] = low + bin;
    }
  return 1;
}

/*------------------------------------------------------------------------------------------*/
/* Smooth background */

static int selectKth(int *values, long n, long k)
{
  /* the k-th smallest of values (0 based), which are reordered */
  long low = 0, high = n - 1;

  while(high > low)
    {
      const int pivot = values[low + (high - low) / 2];
      long i = low, j = high;
      while(i <= j)
	{
	  while(values[i] < pivot)
	    {
	      i++;
	    }
	  while(values[j] > pivot)
	    {
	      j--;
	    }
	  if(i <= j)
	    {
	      const int t = values[i];
	      values[i++] = values[j];
	      values[j--] = t;
	    }
	}
      if(k <= j)
	{
	  high = j;
	}
      else if(k >= i)
	{
	  low = i;
	}
      else
	{
	  break;
	}
    }
  return values[k];
}

static double medianOf(int *values, long n)
{
  /* as numpy.median, the mean of the two middle values of an even number; values are reordered */
  const int upper = selectKth(values, n, n / 2);
  int lower = upper;
  long k;

  if(n % 2 == 0)
    {
      /* after the selection, the n/2 values before the upper middle one are the smallest */
      lower = values[0];
      for(k = 1; k < n / 2; k++)
	{
	  if(values[k] > lower)
	    {
	      lower = values[k];
	    }
	}
    }
  return 0.5 * ((double)lower + upper);
}

static int compareDouble(const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

int meshBlocks(int n)
{
  /* the number of blocks along an axis of n pixels: blocks of about MESH_SIZE pixels, one at least */
  const int nBlocks = (n + MESH_SIZE / 2) / MESH_SIZE;
  return nBlocks > 0 ? nBlocks : 1;
}

static int blockStart(int block, int nBlocks, int n)
{
  return (int)((long)block * n / nBlocks);
}

static double blockCentre(int block, int nBlocks, int n)
{
  return 0.5 * (blockStart(block, nBlocks, n) + blockStart(block + 1, nBlocks, n) - 1);
}

static void axisPosition(double pixel, int n, int nBlocks, int *block, double *weight)
{
  /* the block whose centre is at or before pixel (the first one before the first centre, the one before last
     after the last), and the weight of the next block: linear between centres, extrapolated beyond the first
     and last ones */
  int b = 0;

  if(nBlocks == 1)
    {
      *block = 0;
      *weight = 0.;
      return;
    }
  while(b < nBlocks - 2 && blockCentre(b + 1, nBlocks, n) <= pixel)
    {
      b++;
    }
  *block = b;
  *weight = (pixel - blockCentre(b, nBlocks, n)) / (blockCentre(b + 1, nBlocks, n) - blockCentre(b, nBlocks, n));
}

static double meshValue(const double *mesh, int nBlocksX, int nBlocksY, int i, double wx, int j, double wy)
{
  /* the smooth background between the centres of blocks (i, j) and (i + 1, j + 1), bilinearly: along y, then
     along x, in the order subtractSmoothBackground takes, so that both round alike */
  const int i1 = nBlocksX > 1 ? i + 1 : i, j1 = nBlocksY > 1 ? j + 1 : j;
  const double left = (1. - wy) * mesh[j * nBlocksX + i] + wy * mesh[j1 * nBlocksX + i];
  const double right = (1. - wy) * mesh[j * nBlocksX + i1] + wy * mesh[j1 * nBlocksX + i1];
  return (1. - wx) * left + wx * right;
}

typedef struct meshJob
{
  const int *image;
  int n_x;
  int n_y;
  double *mesh;
  int failed;
} meshJob;

static void meshRows(void *context, int first, int last)
{
  /* the medians of the blocks of block rows first..last-1; failed is set when memory is short */
  meshJob *job = (meshJob *)context;
  const int nBlocksX = meshBlocks(job->n_x), nBlocksY = meshBlocks(job->n_y);
  int *values = malloc(sizeof(int) * ((size_t)(job->n_x / nBlocksX + 1) * (job->n_y / nBlocksY / MESH_STEP + 2)));
  int i, j, x, y;

  if(values == NULL)
    {
      __atomic_store_n(&job->failed, 1, __ATOMIC_RELAXED);
      return;
    }
  for(j = first; j < last; j++)
    {
      const int y0 = blockStart(j, nBlocksY, job->n_y), y1 = blockStart(j + 1, nBlocksY, job->n_y);
      for(i = 0; i < nBlocksX; i++)
	{
	  const int x0 = blockStart(i, nBlocksX, job->n_x), x1 = blockStart(i + 1, nBlocksX, job->n_x);
	  long n = 0;
	  for(y = y0; y < y1; y += MESH_STEP)
	    {
	      const int *row = job->image + (long)y * job->n_x;
	      for(x = x0; x < x1; x++)
		{
		  values[n++] = row[x];
		}
	    }
	  job->mesh[j * nBlocksX + i] = medianOf(values, n);
	}
    }
  free(values);
}

int smoothBackground(const int *image, int n_x, int n_y, double *mesh, double *level)
{
  /*
    The smooth background of an image.

    input
      image: image, n_y rows of n_x pixels
    output
      mesh[meshBlocks(n_y) * meshBlocks(n_x)]: row by row, the median of each block of about MESH_SIZE pixels a
            side, of every MESH_STEP-th row of the block, as numpy.median
      level: median of the block medians

    Returns 0, -1 when the image is empty, -2 when memory is short.
  */

  meshJob job;
  double *sorted;
  int nMesh, i;

  if(n_x < 1 || n_y < 1)
    {
      return -1;
    }

  nMesh = meshBlocks(n_x) * meshBlocks(n_y);
  job.image = image;
  job.n_x = n_x;
  job.n_y = n_y;
  job.mesh = mesh;
  job.failed = 0;
  overRanges(meshRows, &job, meshBlocks(n_y));

  sorted = malloc(sizeof(double) * nMesh);
  if(job.failed || sorted == NULL)
    {
      free(sorted);
      return -2;
    }
  for(i = 0; i < nMesh; i++)
    {
      sorted[i] = mesh[i];
    }
  qsort(sorted, nMesh, sizeof(double), compareDouble);
  *level = 0.5 * (sorted[(nMesh - 1) / 2] + sorted[nMesh / 2]);

  free(sorted);
  return 0;
}

typedef struct deviationJob
{
  int *image;
  int n_x;
  int n_y;
  const double *mesh;
  double level;
  const int *columnBlock;
  const double *columnWeight;
  int failed;
} deviationJob;

static void subtractDeviationRows(void *context, int first, int last)
{
  /* subtract the rounded deviation from rows first..last-1, each row interpolated once between block rows, then
     along it; failed is set when memory is short */
  deviationJob *job = (deviationJob *)context;
  const int nBlocksX = meshBlocks(job->n_x), nBlocksY = meshBlocks(job->n_y);
  double *along = malloc(sizeof(double) * nBlocksX);
  int i, j, x, y;
  double wy;

  if(along == NULL)
    {
      __atomic_store_n(&job->failed, 1, __ATOMIC_RELAXED);
      return;
    }
  for(y = first; y < last; y++)
    {
      int *row = job->image + (long)y * job->n_x;
      axisPosition(y, job->n_y, nBlocksY, &j, &wy);
      const int j1 = nBlocksY > 1 ? j + 1 : j;
      for(i = 0; i < nBlocksX; i++)
	{
	  along[i] = (1. - wy) * job->mesh[j * nBlocksX + i] + wy * job->mesh[j1 * nBlocksX + i];
	}
      for(x = 0; x < job->n_x; x++)
	{
	  const int b = job->columnBlock[x], b1 = nBlocksX > 1 ? b + 1 : b;
	  const double wx = job->columnWeight[x];
	  row[x] -= (int)floor((1. - wx) * along[b] + wx * along[b1] - job->level + 0.5);
	}
    }
  free(along);
}

int subtractSmoothBackground(int *image, int n_x, int n_y, const double *mesh, double level)
{
  /*
    Subtract from every pixel the deviation of the smooth background from its level, interpolated bilinearly
    between block centres and rounded as floor(deviation + 0.5); in place. Nothing is subtracted when every
    block is within half an ADU of the level.

    Returns 1 when the image was changed, 0 when it was left as it is, -2 when memory is short (the image may
    then be partly changed).
  */

  const int nBlocksX = meshBlocks(n_x), nBlocksY = meshBlocks(n_y);
  deviationJob job;
  int *columnBlock;
  double *columnWeight;
  int i, x, flat = 1;

  for(i = 0; i < nBlocksX * nBlocksY; i++)
    {
      if(fabs(mesh[i] - level) >= 0.5)
	{
	  flat = 0;
	}
    }
  if(flat)
    {
      return 0;
    }

  columnBlock = malloc(sizeof(int) * n_x);
  columnWeight = malloc(sizeof(double) * n_x);
  if(columnBlock == NULL || columnWeight == NULL)
    {
      free(columnBlock);
      free(columnWeight);
      return -2;
    }
  for(x = 0; x < n_x; x++)
    {
      axisPosition(x, n_x, nBlocksX, columnBlock + x, columnWeight + x);
    }

  job.image = image;
  job.n_x = n_x;
  job.n_y = n_y;
  job.mesh = mesh;
  job.level = level;
  job.columnBlock = columnBlock;
  job.columnWeight = columnWeight;
  job.failed = 0;
  overRanges(subtractDeviationRows, &job, n_y);

  free(columnBlock);
  free(columnWeight);
  return job.failed ? -2 : 1;
}

void smoothDeviation(const double *mesh, double level, int n_x, int n_y, const double *x, const double *y, int n,
                     double *deviation)
{
  /* at the pixel nearest to each of n positions, what subtractSmoothBackground subtracts there (0 when it
     subtracts nothing); NaN where the position is not on the image */

  const int nBlocksX = meshBlocks(n_x), nBlocksY = meshBlocks(n_y);
  int i, j, k, flat = 1;
  double wx, wy;

  for(k = 0; k < nBlocksX * nBlocksY; k++)
    {
      if(fabs(mesh[k] - level) >= 0.5)
	{
	  flat = 0;
	}
    }
  for(k = 0; k < n; k++)
    {
      const double col = floor(x[k] + 0.5), row = floor(y[k] + 0.5);
      if(!(col >= 0 && col <= n_x - 1 && row >= 0 && row <= n_y - 1))
	{
	  deviation[k] = NAN;
	  continue;
	}
      if(flat)
	{
	  deviation[k] = 0.;
	  continue;
	}
      axisPosition(col, n_x, nBlocksX, &i, &wx);
      axisPosition(row, n_y, nBlocksY, &j, &wy);
      deviation[k] = floor(meshValue(mesh, nBlocksX, nBlocksY, i, wx, j, wy) - level + 0.5);
    }
}

/*------------------------------------------------------------------------------------------*/
/* Column levels */

typedef struct columnJob
{
  const int *image;
  int n_x;
  int n_y;
  int low;
  int ranks[4];
  double fraction;
  unsigned short *histogram;
  unsigned short *below;
  double *levels;
  double *lowerSquared;
  unsigned char *sorted;
  int failed;
} columnJob;

static void columnRange(void *context, int first, int last)
{
  /* histograms, levels and lower spreads of columns first..last-1 */
  columnJob *job = (columnJob *)context;
  double values[4];
  int x, y;

  for(y = 0; y < job->n_y; y++)
    {
      const int *row = job->image + (long)y * job->n_x;
      for(x = first; x < last; x++)
	{
	  /* widened, so that a value far from the level cannot wrap into the window */
	  const long offset = (long)row[x] - job->low;
	  if(offset < 0)
	    {
	      job->below[x]++;
	    }
	  else if(offset < NBINS)
	    {
	      job->histogram[(size_t)x * NBINS + offset]++;
	    }
	}
    }

  for(x = first; x < last; x++)
    {
      job->sorted[x] = 0;
      /* the ranks ascend, as histogramColumn needs, from three rows on */
      if(job->n_y < 3 || !histogramColumn(job->histogram + (size_t)x * NBINS, job->below[x], job->low, job->ranks,
					  values))
	{
	  if(!sortedColumn(job->image, job->n_x, job->n_y, x, job->ranks, values))
	    {
	      __atomic_store_n(&job->failed, 1, __ATOMIC_RELAXED);
	      return;
	    }
	  job->sorted[x] = 1;
	}
      job->levels[x] = 0.5 * (values[2] + values[3]);
      const double lower = job->levels[x] - (values[0] + job->fraction * (values[1] - values[0]));
      job->lowerSquared[x] = lower * lower;
    }
}

int columnLevels(const int *image, int n_x, int n_y, double *levels, double *noise)
{
  /*
    Median of every column, and the noise of the image.

    input
      image: image, n_y rows of n_x pixels
    output
      levels[n_x]: median over the rows of each column, as numpy.median(image, axis=0)
      noise: root mean square, over the columns, of the median minus the 15.87th percentile (linearly
             interpolated between order statistics). Light can only raise a pixel, so the lower side of a
	     column's distribution holds its noise alone.

    Returns the number of columns sorted because an order statistic fell outside their histogram,
    -1 when the image is empty or has more rows than a histogram bin can count, -2 when memory is short.

    The histograms cover NBINS ADU around the level of the image.
  */

  columnJob job;
  double sum = 0.;
  int nSorted = 0;
  int x;

  if(n_x < 1 || n_y < 1 || n_y > 65535)
    {
      return -1;
    }

  const double position = LOWER_FRACTION * (n_y - 1);
  job.image = image;
  job.n_x = n_x;
  job.n_y = n_y;
  const long low = (long)sampleMedian(image, (long)n_x * n_y) - NBINS / 2;
  job.low = low < INT_MIN ? INT_MIN : (int)low;
  job.ranks[0] = (int)floor(position);
  job.ranks[1] = (int)ceil(position);
  job.ranks[2] = (n_y - 1) / 2;
  job.ranks[3] = n_y / 2;
  job.fraction = position - floor(position);
  job.histogram = calloc((size_t)n_x * NBINS, sizeof(unsigned short));
  job.below = calloc(n_x, sizeof(unsigned short));
  job.lowerSquared = malloc(sizeof(double) * n_x);
  job.sorted = malloc(n_x);
  job.levels = levels;
  job.failed = 0;

  if(job.histogram != NULL && job.below != NULL && job.lowerSquared != NULL && job.sorted != NULL)
    {
      overRanges(columnRange, &job, n_x);
    }
  else
    {
      job.failed = 1;
    }

  if(!job.failed)
    {
      /* summed in column order, so that the noise does not depend on the threads */
      for(x = 0; x < n_x; x++)
	{
	  sum += job.lowerSquared[x];
	  nSorted += job.sorted[x];
	}
      *noise = sqrt(sum / n_x);
    }

  free(job.histogram);
  free(job.below);
  free(job.lowerSquared);
  free(job.sorted);
  return job.failed ? -2 : nSorted;
}

typedef struct levelsJob
{
  int *image;
  int n_x;
  const int *rounded;
} levelsJob;

static void subtractLevelRows(void *context, int first, int last)
{
  const levelsJob *job = (const levelsJob *)context;
  int x, y;

  for(y = first; y < last; y++)
    {
      int *row = job->image + (long)y * job->n_x;
      for(x = 0; x < job->n_x; x++)
	{
	  row[x] -= job->rounded[x];
	}
    }
}

int subtractColumnLevels(int *image, int n_x, int n_y, const double *levels)
{
  /* subtract from every pixel the level of its column, rounded as floor(level + 0.5); in place. Returns 0, -2
     when memory is short (the image is then left as it is). */

  int *rounded = malloc(sizeof(int) * n_x);
  levelsJob job;
  int x;

  if(rounded == NULL)
    {
      return -2;
    }
  for(x = 0; x < n_x; x++)
    {
      rounded[x] = (int)floor(levels[x] + 0.5);
    }
  job.image = image;
  job.n_x = n_x;
  job.rounded = rounded;
  overRanges(subtractLevelRows, &job, n_y);
  free(rounded);
  return 0;
}

double apertureSum(const int *image, int n_x, int n_y, double x, double y, double radius)
{
  /*
    Sum of the pixels whose centre lies within radius of (x, y), pixel (i, j) being centred on x = i, y = j.
    The image is taken to have no background. NaN when the position is not on the image, the square of
    pixels from ceil(x - radius) to floor(x + radius), and the same along y, is not either, or the radius is not
    positive; a radius under 1/sqrt(2) pixel may hold no pixel, and then gives 0.
  */

  const double radius2 = radius * radius;
  double sum = 0.;
  int i, j;

  if(!(x >= 0 && x <= n_x - 1 && y >= 0 && y <= n_y - 1 && radius > 0 && radius < n_x + n_y))
    {
      return NAN;
    }

  /* the pixels whose centre can lie within radius */
  const int i0 = (int)ceil(x - radius), i1 = (int)floor(x + radius);
  const int j0 = (int)ceil(y - radius), j1 = (int)floor(y + radius);

  if(i0 < 0 || i1 >= n_x || j0 < 0 || j1 >= n_y)
    {
      return NAN;
    }

  for(j = j0; j <= j1; j++)
    {
      const int *row = image + (long)j * n_x;
      const double dy2 = (j - y) * (j - y);
      for(i = i0; i <= i1; i++)
	{
	  if((i - x) * (i - x) + dy2 <= radius2)
	    {
	      sum += row[i];
	    }
	}
    }
  return sum;
}

void apertureFlux(const int *image, int n_x, int n_y, const double *x, const double *y, int n, double radius,
                  double *flux)
{
  /* apertureSum at each of the n positions */

  int k;

  for(k = 0; k < n; k++)
    {
      flux[k] = apertureSum(image, n_x, n_y, x[k], y[k], radius);
    }
}
