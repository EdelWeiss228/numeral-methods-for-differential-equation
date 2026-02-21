#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "odu_30.h"

/* Прототипы функций p(x), q(x) и f(x) — определены в соответствующих файлах funk*_30.c */
double p30(double x);
double q30(double x);
double f30(double x);

int main(int argc, char **argv){
    const char *inname  = "odu_30_in.txt";
    const char *outname = "odu_30_out.txt";
    if(argc >= 2 && argv[1][0] != '-') inname = argv[1];
    if(argc >= 3 && argv[2][0] != '-') outname = argv[2];

    /* Чтение параметров задачи:
       a,b - границы интервала,
       alpha = y(a), beta = y(b) - граничные условия,
       h - шаг по x,
       eps - точность решения (погрешность) */
    FILE *fin = fopen(inname, "r");
    if(!fin){
        fprintf(stderr, "Error: cannot open input file %s\n", inname);
        return 2;
    }

    double a,b,alpha,beta,h,eps, n;
    /* Пытаемся прочитать 6 чисел; поддерживаются оба формата входных данных */
    int scanned = fscanf(fin, "%lf %lf %lf %lf %lf %lf", &a, &b, &alpha, &beta, &n, &eps);
    if(scanned < 6){
        /* Пробуем альтернативный формат входного файла */
        rewind(fin);
        if(fscanf(fin, "%lf %lf", &a, &b) != 2){ fclose(fin); fprintf(stderr,"Input format error\n"); return 3; }
        if(fscanf(fin, "%lf %lf", &alpha, &beta) != 2){ fclose(fin); fprintf(stderr,"Input format error\n"); return 3; }
        if(fscanf(fin, "%lf", &n) != 1){ fclose(fin); fprintf(stderr,"Input format error\n"); return 3; }
        if(fscanf(fin, "%lf", &eps) != 1){ fclose(fin); fprintf(stderr,"Input format error\n"); return 3; }
    }
    fclose(fin);

    h = (b-a)/(n);

    printf ("%lf %lf %lf %lf %lf %lf %lf", a, b, alpha, beta, n, eps, h);

    if(!(h > 0.0)){
        fprintf(stderr,"Step h must be > 0\n"); return 4;
    }
    if(!(eps > 0.0)){
        fprintf(stderr,"eps must be > 0\n"); return 5;
    }

    /* Запуск решения краевой задачи методом стрельбы */
    /*
    Метод стрельбы заключается в преобразовании краевой задачи (BVP) в задачу Коши (IVP).
    Идея: угадывается начальный наклон (производная) решения в точке a,
    затем с помощью численного интегрирования (например, метода Рунге-Кутты) решается задача Коши.
    Полученное значение решения в точке b сравнивается с заданным граничным условием beta.
    Если расхождение велико, наклон корректируется (с использованием метода секущих или бисекции),
    и процесс повторяется, пока значение на правой границе не будет достаточно близко к beta
    с точностью eps.
    */

    /* Массивы X и Y содержат координаты узлов по x и соответствующие значения решения y(x).
       N - число шагов (узлов - 1),
       iters - количество итераций метода стрельбы, потребовавшихся для достижения заданной точности */
    double *X = NULL;
    double *Y = NULL;
    int N = 0;
    int iters = 0;
    clock_t t0 = clock();
    int rc = solve_bvp(a, b, alpha, beta, h, eps,
                       &X, &Y, &N, &iters);
    clock_t t1 = clock();

    if(rc != 0){
        fprintf(stderr, "Solver returned error code %d\n", rc);
        if(X) free(X);
        if(Y) free(Y);
        return 6;
    }

    FILE *fout = fopen(outname, "w");
    if(!fout){
        fprintf(stderr, "Error: cannot open output file %s\n", outname);
        free(X); free(Y);
        return 7;
    }

    /* Вывод: число итераций на первой строке, затем значения функции через пробел */
    fprintf(fout, "%d\n", iters);
    for(int i=0;i<=N;i++){
        fprintf(fout, "%1.9lf", Y[i]);
        if(i < N) fprintf(fout, " ");
    }
    fprintf(fout, "\n");
    fclose(fout);

    /* Освобождение памяти */
    free(X); free(Y);

    /* Печать времени выполнения в stderr */
    double secs = (double)(t1 - t0) / CLOCKS_PER_SEC;
    fprintf(stderr, "Done. N=%d iterations=%d time=%.6f s\n", N, iters, secs);
    return 0;
}