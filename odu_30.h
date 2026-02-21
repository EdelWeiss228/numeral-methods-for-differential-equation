/* odu_30.h */
#ifndef ODU_30_H
#define ODU_30_H

/* solve_bvp:
   a, b        - границы отрезка
   alpha, beta - граничные условия y(a)=alpha, y(b)=beta
   h           - запрошенный шаг (фактическое число разбиений N = ceil((b-a)/h);
                  реальный шаг = (b-a)/N)
   eps         - требуемая точность по невязке на правой границе |y(b) - beta|

   Выходные параметры:
     Xptr, Yptr - указатели на массивы длины N+1, выделенные через malloc
                   (освобождение выполняет вызывающая сторона)
     Nptr       - фактическое число интервалов N
     iters      - число итераций метода бисекции

   Возвращает 0 при успешном выполнении, ненулевое значение при ошибке.
*/
int solve_bvp(double a, double b, double alpha, double beta, double h, double eps,
              double **Xptr, double **Yptr, int *Nptr, int *iters);

#endif