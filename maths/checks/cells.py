"""Compare cell scores with independent lifetime densities and detect wrong terms."""
from sympy import diff, exp, expand, gamma, log, pi, simplify, symbols


def check(name, reference, actual, wrong):
    if simplify(expand(reference - actual)) != 0:
        raise AssertionError(name)
    if simplify(expand(reference - wrong)) == 0:
        raise AssertionError("Undetected error in " + name)
    print(name, "passed, deliberate error rejected")


# Two events and a right censor in one cell. The largest time may be censored.
x, y, h, eta, r = symbols("x y h eta r", real=True)
a, t, s = symbols("a t s", positive=True)
times = (x, y, h)
events = (x, y)
d = ((h - x) + (h - y)) / 2
mean = h - d
hazard = sum(exp(a * (u - h)) for u in times) * exp(a * (h - eta))
weibull = 2 * (log(a) + a * (mean - eta) - mean) - hazard
rows = sum(log(a) + (a - 1) * u - a * eta for u in events)
rows -= sum(exp(a * (u - eta)) for u in times)
check("Weibull", rows, weibull, weibull + 2 * mean)
exponential = -2 * eta - sum(exp(u) for u in times) * exp(-eta)
check("Exponential", rows.subs(a, 1), exponential, exponential + exp(h - eta))

# Only events enter the next two aggregates.
constant = log(a) + log(2 * pi) / 2
ss = sum((u - h + d)**2 for u in events)
normal = -2 * (constant + mean) - (2 * (h - eta - d)**2 + ss) / (2 * a**2)
rows = sum(-constant - u - (u - eta)**2 / (2 * a**2) for u in events)
check("Log-normal", rows, normal, normal + ss / (2 * a**2))
total = sum(exp(u) for u in events)
cell = 2 * (a * (mean - eta) - mean - log(gamma(a))) - total * exp(-eta)
rows = sum((a - 1) * u - a * eta - exp(u - eta) - log(gamma(a)) for u in events)
check("Gamma", rows, cell, cell + 2 * log(gamma(a)))

# Differentiate the time CDF and check both signs of the log odds.
odds = (t / s)**a
density = diff(odds / (1 + odds), t)
check("Log-logistic Jacobian", density, a * odds / (t * (1 + odds)**2),
      a * odds / (1 + odds)**2)
v = symbols("v", positive=True)
for sign in (-1, 1):
    q = exp(-v)
    u = sign * v
    check("Log-logistic event", exp(u) / (1 + exp(u))**2, q / (1 + q)**2, q / (1 + q))
    check("Log-logistic survival", 1 / (1 + exp(u)), exp(-max(sign, 0) * v) / (1 + q),
          exp(-max(-sign, 0) * v) / (1 + q))

check("Gamma mean at the origin", exp(eta), exp(eta - r) * exp(r), exp(eta + r) * exp(r))
