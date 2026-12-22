"""Independent signed-clock returns and the measured walk on the port graph."""
import math

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.special import roots_legendre

from ..comparison_green.instrument import geometry, schedule, stationary

AGES = {1: 512, 20: 8192, 80: 32768, 320: 131072}
EPS = np.finfo(float).eps


def return_sequence(rounds):
    """Two independent fair increments per round at the same clock."""
    t = np.arange(1, rounds + 1, dtype=float)
    return np.r_[1.0, np.cumprod((2*t-1)/(2*t))]


def resolvent_trace(laplacian, source, order):
    """2/pi integral of (cos(theta)^2 L + sin(theta)^2 I)^(-1) on neutral loads."""
    nodes, weights = roots_legendre(order)
    identity = sparse.identity(len(source), format="csc")
    laplacian = laplacian.tocsc()
    result = np.zeros_like(source)
    for node, weight in zip(nodes, weights, strict=True):
        angle = (node + 1)*math.pi/4
        matrix = math.cos(angle)**2*laplacian + math.sin(angle)**2*identity
        solution = spsolve(matrix, source)
        result += (weight/2)*(solution-solution.mean())
    return result


def forward(board):
    """Acquire all ages by iterating local marker probabilities, with the uniform arm subtracted."""
    labels = geometry(board)
    rounds = AGES[board.cells]
    menu = schedule(board)
    alpha = 1/(2*len(menu))
    adj = board.adjacency()
    stay = 1-alpha*board.degree
    source = np.full(board.n, -1/board.n)
    source[0] += 1.
    v = source.copy()
    ungated = np.zeros_like(v)
    returned = np.zeros_like(v)
    weights = return_sequence(rounds)
    cumulative_step_error = 4*EPS
    sum_error = np.zeros(2)
    abs_sum = np.zeros(2)
    for t, wt in enumerate(weights[:-1]):
        amplitude = float(np.max(np.abs(v)))
        ungated += v
        returned += wt*v
        sum_error[0] += cumulative_step_error
        sum_error[1] += wt*cumulative_step_error
        abs_sum[0] += amplitude
        abs_sum[1] += wt*amplitude
        # Each row is a nonnegative convex combination, at most six neighbours.
        cumulative_step_error += 32*EPS*amplitude
        v = stay*v + alpha*(adj @ v)
    # Accumulation and relative roundoff in the binomial coefficient recurrence.
    sum_error += (4*rounds*EPS/(1-4*rounds*EPS))*abs_sum
    fields = {"ungated": alpha*ungated, "returned": math.sqrt(alpha)*returned}

    # For neutral v, sum_{i<j}(vi-vj)^2 = n||v||². A path of length D
    # bounds each square difference by D <v,Lv>. D <= 2 ecc(source).
    gap_floor = 1/((board.n-1)*int(max(labels)))
    terminal = np.linalg.norm(v) + math.sqrt(board.n)*cumulative_step_error
    tails = {"ungated": terminal/gap_floor + alpha*sum_error[0],
             "returned": weights[-1]*terminal/(math.sqrt(alpha)*gap_floor)
                         + math.sqrt(alpha)*sum_error[1]}
    baseline, residual = stationary(board, 0)
    first = resolvent_trace(board.laplacian(), source, 32)
    second = resolvent_trace(board.laplacian(), source, 64)
    error = {name: float(max(abs(fields[name]-array))) for name, array in
             (("ungated", baseline), ("returned", second))}
    compare = {"finite_to_stationary_max_abs": error,
               "upper_including_finite_tail_and_acquisition_roundoff": tails,
               "ungated_solve_residual": float(residual),
               "returned_quadrature_32_vs_64_max_abs": float(max(abs(first-second))),
               "stationary_neutral_projection_residual": abs(float(second.sum())),
               "spectral_gap_floor": gap_floor}
    # Finite recurrence and the held quadrature are distinct computations. The
    # truncation of the quadrature need not be exact; keep its discrepancy visible.
    if error["ungated"] > tails["ungated"] + 2e-8 or error["returned"] > tails["returned"] + 3e-8:
        raise ArithmeticError(f"independent Green forecast disagrees at {board.cells} cells")
    return {"fields": fields, "stationary": {"ungated": baseline, "returned": second},
            "source": source, "labels": labels, "age": rounds, "alpha": alpha,
            "menu": len(menu), "returns": sum(weights[:-1])/rounds,
            "comparison": compare}


def two_point(values, radii):
    a, b, h = radii
    k = (1/b - 1/h)/(1/a - 1/b)
    drop = values[a]-values[b]
    forecast = values[b]-k*drop
    return {"radii": list(radii), "first_drop": drop, "held_minus_fit": values[h]-forecast,
            "held_minus_fit_over_first_drop": (values[h]-forecast)/drop}


def square_control():
    size = 512
    k = np.arange(size)
    line = 4*np.sin(math.pi*k/size)**2
    eigenvalues = line[:,None]+line[None,:]
    values = {}
    for name, power in (("returned", 0.5), ("ungated", 1.)):
        kernel = np.zeros_like(eigenvalues)
        np.power(eigenvalues, -power, out=kernel, where=eigenvalues>0)
        space = np.fft.ifft2(kernel)
        if abs(space.imag).max() > 1e-12:
            raise ArithmeticError("square sheet kernel has nonreal entries")
        v = space.real
        signal = [(v[0,a]+v[0,-a]+v[a,0]+v[-a,0])/4 for a in range(33)]
        values[name] = {"near": two_point(signal, (8,12,16)), "far": two_point(signal, (16,24,32))}
    return {"side": size, "receiver": "four coordinate axes, one link per unit", "arms": values}
