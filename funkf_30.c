/* funkf_30.c */
#include <math.h>

double f30(double x) {
    /* Правая часть: (2x(7x - 1) + 6) / (1 + x^2)^3 */
    double num = 4.0 * x * (13.0 * x * x + 275.0) ;
    double den = pow((x*x + 25), 3.0);
    return num / den;
}