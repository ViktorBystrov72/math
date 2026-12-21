"""Точное раскрытие двух многочленов из §3 ASTRA_TWO_BALLS.

Корневые выражения и углы сюда не передаются. После оценок около (22)
остаётся арифметика многочленов над рациональными числами.
"""
import sympy as sym

R = sym.Rational
x, y = sym.symbols("x y")
u = 2*x/(1+x*x)
l = (1-x*x)/(1+x*x)
t = 1/(2*u)
pi = R(31416, 10000)
root_two = R(14142, 10000)
beta = pi/2 - 2*(x-x**3/3+x**5/5)
U = beta-pi/4

# Формулы (16).
I = l*(3-2*u*u)/(8*u) - R(1, 4) - (4*u*u+1)*U/(8*u*u)
J = (-(u**4+3*u*u+2)*l/(12*u*u)
     + (12*U*u*u+2*u**4+12*u*u+1)/(48*u**3))
C = R(2, 3) - u/3 - u**3/12 + (pi-beta)*(l+1/l)/4
D = (root_two/2 - R(2, 3)
     + (4*u**4+(8-3*pi)*u*u+4*root_two*u+6*pi-16)/(48*l))


def lower_coefficients(weight, area):
    """Нижние целые границы коэффициентов K по возрастанию степени."""
    bound = (C+pi*(t-l)/8+I+(t/2-root_two/2)**2/6
             - weight*(D+pi*(t-l)/16-J)+area*(t/2+1/l)+R(63, 1000))
    H = sym.Poly(sym.cancel((R(1924, 1000)-bound)*x**3
                            * (1-x*x)*(1+x*x)**3), x, domain="QQ")
    assert H.degree() <= 18
    substitution = (119+415*y)/(1000*(1+y))
    K = sym.Poly(sym.cancel(10**6*(1+y)**18
                            * H.as_expr().subs(x, substitution)), y, domain="QQ")
    assert K.degree() == 18
    return [sym.floor(v) for v in reversed(K.all_coeffs())]


if __name__ == "__main__":
    print(lower_coefficients(R(2, 5), R(113, 1000)))
    print(lower_coefficients(R(88, 100), R(177, 1000)))
