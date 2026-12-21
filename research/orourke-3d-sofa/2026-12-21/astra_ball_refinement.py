"""Шесть знаков в §6 ASTRA_TWO_BALLS. Только рациональная арифметика.

Сертификат проверяет весь промежуток каждой строки одной заменой
переменной. Каждое выражение читается после замен из текста.
"""
import sympy as sym

R = sym.Rational
x, y = sym.symbols('x y')

# Обозначения (16), (34) и две ненулевые строки (35).
pi = R(3141593,1000000)
w = R(707106,1000000)
m = 1+x*x
u = 2*x/m
l = (1-x*x)/m
t = 1/(2*u)
beta = pi/2-2*(x-x**3/3+x**5/5-x**7/7+x**9/9)
U = beta - pi/4
C = R(2,3) - u/3-u**3/12 + (pi-beta)*(l+1/l)/4
I = l*(3-2*u*u)/(8*u) - R(1,4)-(4*u*u+1)*U/(8*u*u)
V = C + pi*(t-l)/8 + I
A = t/2-w
N = R(32,35)*(R(2,3)+R(55,100)*A*A)*(R(35,100)*t-R(26,100))*(t-w)*A**3
N2 = R(49,100)*(t-w)*A**3

# Выигрыш (27) и верхняя оценка в (32).
M2 = pi/128+u/12+u*u*pi/32+u**3*l/24
M3 = R(1,120)+3*u*pi/256+u*u/16+u**3*pi/64+u**4/64
M4 = pi/1024+u/60+3*u*u*pi/256+u**3/24+u**4*pi/128+u**5/160
G = 2*u*u/l**2*((2*l-l**3)*M2-4*l*u**3*M3-R(6,5)*u*u*M4)
b = R(7,10)*u
P = R(52304,100000)*(1+b*b/2+R(41,100)*b**4)+b/(2*(1-b*b))
K = 1-b*b/(2*(1-b*b))
Z = R(107301,1000000)*(t/2+P)+K*R(31630,1000000)


def certify(bound, test, left, right, degree):
    """Проверить положительность test − bound на всём отрезке."""
    f, d = sym.cancel(test - bound).as_numer_denom()
    if d.subs(x, left) < 0:
        f, d = -f, -d
    assert d.subs(x, left) > 0
    assert sym.Poly(d, x, domain="QQ").count_roots(left, right) == 0
    numerator = sym.Poly(f, x, domain="QQ")
    assert numerator.degree() == degree
    y1 = sym.Poly(1 + y, y, domain="QQ")
    y2 = sym.Poly(left + right*y, y, domain="QQ")
    certificate = sum(
        v * y2**j * y1**(degree - j) for (j,), v in numerator.terms()
    )
    assert certificate.degree() == degree
    assert min(certificate.all_coeffs()) > 0
    print("Степень", degree, "— все коэффициенты строго положительны")


if __name__ == "__main__":
    short_bound = (V + R(113, 1000)*(t/2 + R(1, 4) + 1/l)
                   + (t/2 - R(1, 4))*R(11, 1000))
    certify(short_bound, R(1924, 1000), R(208, 1000), R(415, 1000), 21)
    certify(V+Z-G, R(1924, 1000), R(182, 1000), R(209, 1000), 37)
    certify(V+Z-G+N, R(1924, 1000), R(156, 1000), R(183, 1000), 42)
    certify(V+Z-G+N, R(19293, 10000), R(131, 1000), R(157, 1000), 42)
    certify(V+Z-G+N, R(1924, 1000), R(119, 1000), R(132, 1000), 42)
    certify(V+Z-G+N2, R(192, 100), R(89, 1000), R(120, 1000), 39)
