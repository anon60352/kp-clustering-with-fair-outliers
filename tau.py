import math

def g(p):
    return lambda x : (((3 * x - 1) / (x - 1) ) ** p) * (x ** p - 1) / (p * math.log(x))

def main():
    p = int(input("p: "))
    eps = float(input("eps: "))

    f = g(p)

    a = 1 + eps
    d = a * 2
    fa = f(a)
    while(f(d) < fa):
        d *= 2

    while(d - a > eps):
        b = a + (d - a) / 3
        c = a + (d - a) * 2/3

        fb = f(b)
        fc = f(c)

        if fb < fc:
            d = c
        else:
            a = b

    tau = (a + d) / 2
    print("tau: ", tau)
    print("factor: ", f(tau))

if __name__ == "__main__":
    main()