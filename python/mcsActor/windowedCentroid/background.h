#ifndef background_H_   /* Include guard */
#define background_H_

int meshBlocks(int n);
int smoothBackground(const int *image, int n_x, int n_y, double *mesh, double *level);
int subtractSmoothBackground(int *image, int n_x, int n_y, const double *mesh, double level);
void smoothDeviation(const double *mesh, double level, int n_x, int n_y, const double *x, const double *y, int n,
                     double *deviation);
int columnLevels(const int *image, int n_x, int n_y, double *levels, double *noise);
int subtractColumnLevels(int *image, int n_x, int n_y, const double *levels);
double apertureSum(const int *image, int n_x, int n_y, double x, double y, double radius);
void apertureFlux(const int *image, int n_x, int n_y, const double *x, const double *y, int n, double radius,
                  double *flux);

#endif
