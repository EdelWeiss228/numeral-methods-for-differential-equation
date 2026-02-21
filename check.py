import math, sys

# read a and b from the input file (odu_30_in.txt)
input_fname = 'odu_30_in.txt'
try:
    with open(input_fname, 'r') as f:
        toks = [t for t in f.read().replace('\n',' ').split() if t.strip()]
        nums = [float(t) for t in toks]
    if len(nums) >= 2:
        a = nums[0]
        b = nums[1]
    else:
        a = -5.0
        b = 5.0
except Exception as e:
    a = -5.0
    b = 5.0

# output filename (numerical solution)
fname = 'odu_30_out.txt'

# читаем все числа
with open(fname,'r') as f:
    text = f.read().strip()
vals = [float(s) for s in text.split()]
# Первая строка - число итераций
iters = int(vals[0])
vals = vals[1:]
n = len(vals)

if n < 2:
    print("Error: not enough points", n)
    sys.exit(1)

h = (b - a) / (n - 1)
print(f"Detected N={n-1}, calculated h={h:.6e}, iters={iters}")

errs = []
for i,y in enumerate(vals):
    x = a + i*h
    # В этой задаче истинное решение y = 0.1 * sinh(x) / sinh(5) или что-то в этом роде?
    # В check.py было y_true = exp(x). Оставим как было, но проверим.
    y_true = math.exp(x)
    errs.append(abs(y - y_true))

mx = max(errs)
rms = math.sqrt(sum(e*e for e in errs)/n)
print(f"n={n}, max_abs_error={mx:.6e}, rms_error={rms:.6e}")
# ещё: показать пару точек возле a и b
print("near a: x, y, y_true, err")
for i in range(0,min(5,n)):
    x = a + i*h
    y_true = math.exp(x)
    print(i, f"{x:.6e}", vals[i], y_true, abs(vals[i]-y_true))
print("near b (last 5):")
for i in range(max(0,n-5), n):
    x = a + i*h
    y_true = math.exp(x)
    print(i, f"{x:.6e}", vals[i], y_true, abs(vals[i]-y_true))