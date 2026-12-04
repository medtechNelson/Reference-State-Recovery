"""Tests for the RSR code. Run: python3 -m pytest -q"""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import exp16  # noqa: E402
from rsr.sets import conformal_quantile, contains, ellipsoid, project  # noqa: E402
from rsr.simulation import P, POPULATION, alteration_strengths, draw_person  # noqa: E402


def test_population_is_stable():
    assert np.all(np.linalg.eigvals(POPULATION.Apop).real < -0.4)
    assert np.isclose(np.linalg.norm(POPULATION.S, 2), 1.0)


def test_conformal_quantile():
    v = np.arange(1, 11, dtype=float)
    assert conformal_quantile(v, 0.1) == 10.0            # ceil(0.9 * 11) = 10
    v = np.arange(1, 20, dtype=float)
    assert conformal_quantile(v, 0.1) == 18.0            # ceil(0.9 * 20) = 18
    assert conformal_quantile(np.array([1.0]), 0.1) == np.inf


def test_reference_state_inside_set_when_radius_covers_alteration():
    rng = np.random.default_rng(0)
    common, specific = alteration_strengths(45)
    for _ in range(50):
        q = draw_person(rng, common, specific)
        rho = np.linalg.norm(q["D"], 2)                  # exact radius
        e = ellipsoid(q["Ap"], q["g"], rho)
        assert contains(e, q["m0"], tol=1e-9)


def test_projection_lands_on_set_and_is_closer():
    rng = np.random.default_rng(1)
    common, specific = alteration_strengths(30)
    q = draw_person(rng, common, specific)
    e = ellipsoid(q["Ap"], q["g"], 1.05 * np.linalg.norm(q["D"], 2))
    assert e is not None
    for _ in range(20):
        x = q["m0"] + rng.standard_normal(P)
        px = project(x, e)
        d = px - e.centre
        assert d @ e.L @ d <= e.R2 * (1 + 1e-8)
        assert np.linalg.norm(px - q["m0"]) <= np.linalg.norm(x - q["m0"]) + 1e-9


def test_coordinate_ranges_match_brute_force():
    rng = np.random.default_rng(2)
    q = draw_person(rng, *alteration_strengths(30))
    e = ellipsoid(q["Ap"], q["g"], 0.5 * np.linalg.norm(q["D"], 2))
    r = e.coordinate_ranges()
    # sample the boundary and check no point leaves the box
    U = rng.standard_normal((5000, P))
    Lc = np.linalg.cholesky(e.L)
    for u in U:
        y = np.linalg.solve(Lc.T, u / np.linalg.norm(u)) * np.sqrt(e.R2)
        m = e.centre + y
        assert np.all(m >= r[:, 0] - 1e-9) and np.all(m <= r[:, 1] + 1e-9)


def test_exp16_small_run(monkeypatch):
    monkeypatch.setattr(exp16, "R_COH", 2)
    monkeypatch.setattr(exp16, "N_TEST", 10)
    r = exp16.run(30, 123)
    assert r["n"] == 20
    assert r["max_identity_err"] < 1e-10
    assert r["proj_violations"] == 0 and r["proj_pyth_violations"] == 0


def test_example_reproduces_committed_results(tmp_path, monkeypatch):
    import example
    committed = os.path.join(ROOT, "results", "example_results.json")
    with open(committed) as f:
        expected = json.load(f)
    monkeypatch.setattr(example, "OUT_DIR", str(tmp_path))
    pytest.importorskip("matplotlib")
    example.main()
    with open(tmp_path / "example_results.json") as f:
        got = json.load(f)
    assert got == expected
