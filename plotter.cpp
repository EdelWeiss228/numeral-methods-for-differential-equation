#include <fstream>
#include <vector>
#include <cstdlib>
#include <cmath>
#include <iostream>

double y_true(double x) {
    return x / (25 + x*x);
}

int main() {
    std::ifstream fin("odu_30_out.txt");
    if (!fin.is_open()) {
        std::cerr << "Cannot open odu_30_out.txt\n";
        return 1;
    }

    int p;
    fin >> p; // количество итераций (игнорируем)
    std::vector<double> y;
    double val;
    while (fin >> val) y.push_back(val);
    fin.close();

    if (y.size() < 2) {
        std::cerr << "Not enough data\n";
        return 2;
    }

    // ПОДСТАВИТЬ реальные значения
    double a = -5.0;
    double b = 5.0;

    int N = y.size() - 1;
    double h = (b - a) / N;

    // points.dat: x, y_numeric, y_analytic
    std::ofstream fout("points.dat");
    for (int i = 0; i <= N; i++) {
        double x = a + i*h;
        fout << x << " " << y[i] << " " << y_true(x) << "\n";
    }
    fout.close();

    // Запуск gnuplot
    system("gnuplot plot.gp");

    return 0;
}