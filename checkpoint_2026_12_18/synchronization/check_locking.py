"""Independent numerical integrations of classical phase capture on a circle."""
from math import atan, exp, log, pi, sin, tan

from scipy.integrate import solve_ivp

if not __debug__:
    raise RuntimeError("Enable checks")


def ceiling(w, amount):
    if amount <= log(0.5 / w):
        return w * exp(amount)
    return 1 - exp(-amount) / (4 * w)


def evolve(rhs, start, stop, initial):
    result = solve_ivp(rhs, (start, stop), initial, method="DOP853",
                       rtol=1e-11, atol=1e-13, max_step=0.05)
    assert result.success
    return result.y[:, -1]


def capture(law, amount, width, center=0.0):
    # Integrate two lifted endpoints backward over one unit of time.
    # The nonconstant time weight integrates to one.
    def rhs(t, pair):
        return [2*t*amount*law(x) for x in pair]

    left, right = evolve(rhs, 1, 0, [center - pi*width, center + pi*width])
    assert 0 < right - left < 2*pi
    return (right - left) / (2*pi)


def triangle(x):
    x = (x + pi) % (2*pi) - pi
    return -x if abs(x) <= pi/2 else x - (pi if x > 0 else -pi)


def check():
    w = 1/6400
    for p in [0.5, 0.9, 0.99]:
        best = -log(4*w*(1-p))
        sine = log(tan(pi*p/2) / tan(pi*w/2))
        assert abs(capture(triangle, best, w) - p) < 2e-9
        assert abs(capture(lambda x: -sin(x), sine, w) - p) < 2e-9
        print(f"success={p:.2f} optimal={best:.5f} sine={sine:.5f}")

    for width in (w, 0.02, 0.5):
        for amount in (0, 0.5, 2, 6, 10):
            bound = ceiling(width, amount)
            assert abs(capture(triangle, amount, width) - bound) < 2e-9
            closed = 2*atan(exp(amount)*tan(pi*width/2))/pi
            assert abs(capture(lambda x: -sin(x), amount, width) - closed) < 2e-9
            assert closed <= bound + 1e-12
            # Asymmetric law with a drift and derivative bounded by one.
            for center in [-3.7, 0.4, 2*pi]:
                prob = capture(lambda x: 0.2 - 0.6*sin(x) + 0.2*sin(2*x),
                               amount, width, center)
                assert prob <= bound + 2e-9

    # Backward arc starts in exponential growth, reaches the speed cap,
    # then exits the cap close to full coverage. Integrate endpoints
    # directly with a constant drive and compare all three branches.
    speed = pi/4
    rate = 2
    join = speed / (pi*rate)
    enter = log(join/w) / rate
    leave = enter + (1 - 2*join)*pi/speed
    for t in [enter/2, enter, enter+1, leave, leave+1]:
        def rhs(_, pair):
            return [max(-speed, min(speed, rate*triangle(x))) for x in pair]

        left, right = evolve(rhs, t, 0, [-pi*w, pi*w])
        if t <= enter:
            target = w*exp(rate*t)
        elif t <= leave:
            target = join + (t-enter)*speed/pi
        else:
            target = 1 - join*exp(-rate*(t-leave))
        assert abs((right-left)/(2*pi) - target) < 2e-9
        assert target <= min(ceiling(w, rate*t), w+t*speed/pi) + 1e-12

    assert round(-log(4*w*0.01)*64/(2*pi), 2) == 122.06
    assert w + 1/32 == 0.03140625
    print("Classical phase capture checks passed.")


if __name__ == "__main__":
    check()
