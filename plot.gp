set title "Решение краевой задачи"
set xlabel "x"
set ylabel "y(x)"
set grid
plot \
    "points.dat" using 1:2 with linespoints title "Numeric", \
    "points.dat" using 1:3 with lines title "Analytic"
pause -1