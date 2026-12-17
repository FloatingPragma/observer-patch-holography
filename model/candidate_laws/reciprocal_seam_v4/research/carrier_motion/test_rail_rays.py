"""Proportional traces, independently checked primes and a matched-wave control."""

import sympy as sy
from flint import nmod_mat

from . import rail_rays as rr


def test_all_alignments():
    r = rr.make()
    assert r == rr.read("rail_rays")
    assert r["tested_alignments"] == 10890
    assert len(r["offset_free_residues"]) == 90
    names, tables = rr.tables11()
    bad, cert, missed = rr.scan(names, tables, 1000033)
    assert not bad and not missed and sum(map(len, cert.values())) == 10890


def test_pq_univariate_minors():
    # Independent elimination for P and Q on common visits one through ten.
    # The first and last nine equations would have a common finite root.
    _, T = rr.tables11()
    x = sy.Symbol("x")
    M = T[10][:10, :] * x - T[11][:10, :]
    p, q = [sy.Poly(A.det(method="domain-ge"), x) for A in (M[:9, :], M[1:, :])]
    assert p.degree() == q.degree() == 9 and sy.gcd(p, q).degree() == 0


def test_matching_launch_and_last_sample():
    A = nmod_mat(rr.modular(sy.eye(9)), rr.PRIME)
    B = nmod_mat(rr.modular(sy.diag(*range(2, 11))), rr.PRIME)
    u = nmod_mat([[1] * 9], rr.PRIME)
    v = nmod_mat([[2] + [0] * 8], rr.PRIME)
    assert not rr.pair_certificate(A, u, B, v)  # launch e_1 admits gain two
    assert rr.pair_certificate(A, u, B, v + u)
