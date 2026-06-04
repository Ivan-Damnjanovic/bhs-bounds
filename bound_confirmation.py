from sage.all import *
from sage.rings.polynomial.real_roots import real_roots


x = QQ["x"].gen()


def confirm_bound_27():
    poly = (1 + x**5) ** 2 - (3 + 5 * x**8) / QQ(2)
    roots = real_roots(poly, max_diameter=0.0001)
    # There are exactly three distinct real roots.
    assert len(roots) == 3
    # The first real root is simple and it is some negative number.
    assert roots[0][0][1] < -1 and roots[0][1] == 1
    # The second real root is double and it is 1.
    assert roots[1][0][0] > 9 / 10 and roots[1][0][1] < 11 / 10 and roots[1][1] == 2
    # The third real root is simple and it is above 6/5. Therefore,
    # 1 + r^{5/8} \le \sqrt{(3 + 5r) / 2} holds when 0 < r \le (6/5)^8.
    assert roots[2][0][0] > 6 / 5 and roots[2][1] == 1

    poly = (1 + x**5) ** 2 - QQ(3) / QQ(2) * x**16
    roots = real_roots(poly, max_diameter=0.0001)
    # The largest real root is below 9/8. Therefore,
    # 1 + r^{5/8} \le r \sqrt{3 / 2} holds when r \ge (9/8)^8.
    assert roots[-1][0][1] < 9 / 8


def confirm_bound_25():
    poly = (6 * (x**19 - x**3 + 1) ** 2 + 13) ** 2 - 169 - 12 * (x**19 + 1) ** 4
    roots = real_roots(poly, max_diameter=0.0001)
    # There are exactly three distinct real roots.
    assert len(roots) == 3
    # The first real root is simple and it is some negative number.
    assert roots[0][0][1] < -1 and roots[0][1] == 1
    # The second real root is simple and it is some negative number.
    assert roots[1][0][1] < -1 and roots[1][1] == 1
    # The third real root is double and it is 1. Therefore,
    # \left( 6(\beta^{19} - \beta^3 + 1)^2 + 13 \right)^2 - 169 \ge 12(\beta^{19} + 1)^4
    # holds for any \beta > 0.
    assert roots[2][0][0] > 9 / 10 and roots[2][0][1] < 11 / 10 and roots[2][1] == 2


def confirm_bound_26():
    poly = (10 * (x**21 - x**5 + 1) + 11) ** 2 - 121 - 80 * (x**21 + 1) ** 2
    roots = real_roots(poly, max_diameter=0.0001)
    # There are exactly three distinct real roots.
    assert len(roots) == 3
    # The first real root is simple and it is some negative number.
    assert roots[0][0][1] < -1 and roots[0][1] == 1
    # The second real root is simple and it is some negative number.
    assert roots[1][0][1] < -1 and roots[1][1] == 1
    # The third real root is double and it is 1. Therefore,
    # \left( 10(\beta^{21} - \beta^5 + 1) + 11 \right)^2 - 121 \ge 80(\beta^{21} + 1)^2
    # holds for any \beta > 0.
    assert roots[2][0][0] > 9 / 10 and roots[2][0][1] < 11 / 10 and roots[2][1] == 2


if __name__ == "__main__":
    confirm_bound_27()
    confirm_bound_25()
    confirm_bound_26()
    print("Done!")
