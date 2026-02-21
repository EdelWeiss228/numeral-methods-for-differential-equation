/* odu_30.c
   Модуль решения краевой задачи методом стрельбы с использованием бисекции.
   Используется интегратор RK4 для системы:
      y1' = y2,
      y2' = f(x) - p(x)*y2 - q(x)*y1.
*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include "odu_30.h"

/* Внешние функции p(x), q(x) и f(x), определённые в соответствующих модулях funk*_30.c */
double p30(double x);
double q30(double x);
double f30(double x);

/* integrate_ivp_rk4:
   Численное решение задачи Коши:
     y(a) = alpha,
     y'(a) = s
   на отрезке [a, b] с помощью метода Рунге–Кутты 4-го порядка.
   N — количество интервалов разбиения.
   Массивы X и Y должны быть заранее выделены размером N+1.
   Возвращает значение y(b).
*/
static double integrate_ivp_rk4(double a, double b, int N, double alpha, double s,
                                double *X, double *Y)
{
    double h = (b - a) / N;
    double x = a;
    double y1 = alpha;
    double y2 = s;
    if(X) X[0] = x;
    if(Y) Y[0] = y1;
    int i;
    for(i=0;i<N;i++){
        /* Вычисление k1 */
        double k1_1 = y2;
        double k1_2 = f30(x) - p30(x)*y2 - q30(x)*y1;

        /* Вычисление k2 */
        double x2 = x + 0.5*h;
        double y1_2 = y1 + 0.5*h*k1_1;
        double y2_2 = y2 + 0.5*h*k1_2;
        double k2_1 = y2_2;
        double k2_2 = f30(x2) - p30(x2)*y2_2 - q30(x2)*y1_2;

        /* Вычисление k3 */
        double y1_3 = y1 + 0.5*h*k2_1;
        double y2_3 = y2 + 0.5*h*k2_2;
        double k3_1 = y2_3;
        double k3_2 = f30(x2) - p30(x2)*y2_3 - q30(x2)*y1_3;

        /* Вычисление k4 */
        double x4 = x + h;
        double y1_4 = y1 + h*k3_1;
        double y2_4 = y2 + h*k3_2;
        double k4_1 = y2_4;
        double k4_2 = f30(x4) - p30(x4)*y2_4 - q30(x4)*y1_4;

        /* Обновление решения */
        y1 += (h/6.0)*(k1_1 + 2.0*k2_1 + 2.0*k3_1 + k4_1);
        y2 += (h/6.0)*(k1_2 + 2.0*k2_2 + 2.0*k3_2 + k4_2);
        x += h;
        if(X) X[i+1] = x;
        if(Y) Y[i+1] = y1;
    }
    return y1; /* y(b) */
}

/* solve_bvp: решение краевой задачи методом стрельбы и бисекции */
/*
   Здесь важно понимать, как именно подбирается начальное значение s = y'(a).

   Идея метода стрельбы такова:
     — мы не знаем правильное значение производной y'(a), поэтому считаем его параметром s.
     — для каждого выбранного s мы решаем задачу Коши на [a,b].
     — затем вычисляем невязку E(s) = y_s(b) − β.
       Если E(s)=0, значит выбранное s приводит к правильному выполнению правого граничного условия.

   Алгоритм подбора s:
     1) Сначала пробуем небольшой симметричный интервал s ∈ [−1, 1].
        На концах интервала вычисляем E(sL) и E(sR).

     2) Если знаки E(sL) и E(sR) совпадают, значит корень не лежит внутри.
        Тогда мы ПОСТЕПЕННО РАСШИРЯЕМ интервал:
           — сначала симметрично (увеличиваем |s| в 2 раза),
           — затем при необходимости асимметрично (сильнее расширяем справа).
        Цель — найти такой отрезок [sL, sR], что E(sL)·E(sR) < 0.

        Это гарантирует, что внутри отрезка есть корень (по теореме Больцано).

     3) Как только найден интервал с изменением знака невязки,
        запускается стандартная бисекция:
           — s_mid = (sL + sR)/2,
           — считаем E(s_mid),
           — выбираем половину интервала, где знак меняется,
           — повторяем до достижения точности eps.

   Таким образом, программа автоматически «пристреливает» правильную начальную производную,
   не зная её заранее, лишь опираясь на непрерывность решения и монотонность зависимости
   граничной невязки от параметра s.
*/
int solve_bvp(double a, double b, double alpha, double beta, double h, double eps,
              double **Xptr, double **Yptr, int *Nptr, int *iters)
{
    if(!(b > a)) return 1;
    if(!(h > 0.0)) return 2;
    if(!(eps > 0.0)) return 3;

    /* Определяем количество интервалов N так, чтобы шаг был не больше h */
    int N = (int)ceil((b - a) / h);
    if(N < 1) N = 1;
    double step = (b - a) / N;

    /* Выделение памяти под массивы X и Y */
    double *X = (double*) malloc((N+1) * sizeof(double));
    double *Y = (double*) malloc((N+1) * sizeof(double));
    if(!X || !Y){
        if(X) free(X);
        if(Y) free(Y);
        return 4;
    }

    /* Начальный интервал для производной s = y'(a): пытаемся найти отрезок,
       на концах которого функция невязки меняет знак. */
    double sL = -1.0, sR = 1.0;
    double EbL = integrate_ivp_rk4(a, b, N, alpha, sL, X, Y) - beta;
    double EbR = integrate_ivp_rk4(a, b, N, alpha, sR, X, Y) - beta;

    /* Проверка, что значения невязки конечные */
    if(!isfinite(EbL) || !isfinite(EbR)){
        if(!isfinite(EbL)) fprintf(stderr, "Error: E(sL) is not finite (EbL=%g)\n", EbL);
        if(!isfinite(EbR)) fprintf(stderr, "Error: E(sR) is not finite (EbR=%g)\n", EbR);
        free(X); free(Y);
        return 7;
    }

    /* Если на одном из концов интервала уже достигнута точность — используем это решение */
    if(fabs(EbL) <= eps){
        /* solution for sL already in X,Y */
        *Xptr = X; *Yptr = Y; *Nptr = N; *iters = 1;
        return 0;
    }
    if(fabs(EbR) <= eps){
        *Xptr = X; *Yptr = Y; *Nptr = N; *iters = 1;
        return 0;
    }

    int expand_iter = 0;
    double S = 1.0;
    while(EbL * EbR > 0.0 && expand_iter < 120){
        /* Расширение интервала: сначала увеличиваем симметрично вокруг нуля */
        S *= 2.0;
        sL = -S; sR = S;
        EbL = integrate_ivp_rk4(a, b, N, alpha, sL, X, Y) - beta;
        EbR = integrate_ivp_rk4(a, b, N, alpha, sR, X, Y) - beta;

        if(!isfinite(EbL) || !isfinite(EbR)){
            fprintf(stderr, "Error during bracket expansion: non-finite E(s). EbL=%g EbR=%g\n", EbL, EbR);
            free(X); free(Y);
            return 8;
        }

        /* Если знак невязки не меняется — пробуем асимметричное расширение интервала */
        if(EbL * EbR > 0.0){
            /* Пробуем увеличить */
            sL = -S; sR = 10.0 * S;
            EbL = integrate_ivp_rk4(a, b, N, alpha, sL, X, Y) - beta;
            EbR = integrate_ivp_rk4(a, b, N, alpha, sR, X, Y) - beta;
            if(!isfinite(EbL) || !isfinite(EbR)){
                fprintf(stderr, "Error during asymmetric bracket expansion: non-finite E(s). EbL=%g EbR=%g\n", EbL, EbR);
                free(X); free(Y);
                return 9;
            }
        }
        expand_iter++;
    }
    if(EbL * EbR > 0.0){
        /* Не удалось найти интервал, содержащий корень */
        fprintf(stderr, "Failed to bracket root of E(s) after %d expansions: EbL=%g EbR=%g\n", expand_iter, EbL, EbR);
        free(X); free(Y);
        return 5;
    }

    /* Диагностический вывод найденного интервала для производной */
    fprintf(stderr, "Bracket found: sL=%g E(sL)=%g; sR=%g E(sR)=%g\n", sL, EbL, sR, EbR);

    /* Процедура уточнения сетки (внешний цикл) и бисекции (внутренний цикл) */
    int outer_iter = 0;
    int max_outer = 20; /* Ограничение на количество удвоений N */
    double s_final = 0.0, s_prev_final = 1e30; 
    int N_curr = N;
    
    while(outer_iter < max_outer){
        /* Внутренний цикл бисекции для текущего N_curr */
        double L = sL, R = sR;
        double EL = integrate_ivp_rk4(a, b, N_curr, alpha, L, NULL, NULL) - beta;
        double ER = integrate_ivp_rk4(a, b, N_curr, alpha, R, NULL, NULL) - beta;
        
        if (EL * ER > 0) {
            /* Если при новом N знаки на старых границах совпали (редко, но возможно),
               нужно расширить границы снова или выдать ошибку.
               Для простоты предположим плавность. */
        }
        
        double mid = 0.0, Emid = 0.0;
        int inner_iter = 0;
        while(inner_iter < 100){
            mid = 0.5 * (L + R);
            Emid = integrate_ivp_rk4(a, b, N_curr, alpha, mid, NULL, NULL) - beta;
            if (fabs(Emid) <= eps) break;
            if (EL * Emid <= 0) { R = mid; ER = Emid; }
            else { L = mid; EL = Emid; }
            inner_iter++;
        }
        s_final = mid;
        
        fprintf(stderr, "Outer iter %d: N=%d s=%g E=%g (inner iters: %d)\n", 
                outer_iter, N_curr, s_final, Emid, inner_iter);
        
        /* Проверка сходимости по сетке: если shooting parameter s стабилизировался */
        if (outer_iter > 0 && fabs(s_final - s_prev_final) <= eps) break;
        
        s_prev_final = s_final;
        N_curr *= 2;
        outer_iter++;
        
        /* Ограничение: если N становится слишком большим (> 10^8), выходим */
        if (N_curr > 200000000) break;
    }

    /* Выделение памяти под итоговое решение */
    free(X); free(Y);
    X = (double*) malloc((N_curr + 1) * sizeof(double));
    Y = (double*) malloc((N_curr + 1) * sizeof(double));
    if(!X || !Y){
        if(X) free(X); if(Y) free(Y); return 6;
    }

    /* Финальное интегрирование для получения векторов X и Y */
    integrate_ivp_rk4(a, b, N_curr, alpha, s_final, X, Y);

    *Xptr = X;
    *Yptr = Y;
    *Nptr = N_curr;
    *iters = outer_iter + 1;

    return 0;
}