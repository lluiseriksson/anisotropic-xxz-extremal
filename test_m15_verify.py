from fractions import Fraction
from pathlib import Path
import pytest

import verify_m15_zero_float as v


@pytest.fixture(scope="module")
def precomp():
    return v.build_precomp(72)


def test_ast_zero_float_audit():
    fc, fl, fi = v.ast_audit(Path(v.__file__))
    assert (fc, fl, fi) == (0, 0, [])


def test_pythagorean_triples():
    for k, (c, sc) in v.PYTH.items():
        assert c * c + sc * sc == 1, f"Not Pythagorean: {k}"


def test_all_10_benchmarks(precomp):
    for Delta, dm, cxy_k, cz_k, lam, alpha in v.BENCHMARKS:
        assert alpha > Fraction(2, 1) / (3 + Delta), f"Benchmark Delta={Delta} does not beat 2/(3+Delta)"
        cxy, scxy = v.PYTH[cxy_k]
        cz, scz = v.PYTH[cz_k]
        ok, margin, _, bad = v.certify_slab(Delta, Delta, cxy, scxy, cz, scz, lam, dm, alpha, precomp)
        assert ok and margin >= 0, f"Failed benchmark Delta={Delta} d={dm}: {margin} at {bad}"


def test_continuous_unconditional_slabs_cover_unit_interval(precomp):
    assert v.CONTINUOUS_SLABS_45[0][0] == 0
    assert v.CONTINUOUS_SLABS_45[-1][1] == 1
    for i, (d0, d1, cxy_k, cz_k, lam, alpha) in enumerate(v.CONTINUOUS_SLABS_45):
        if i > 0:
            assert d0 == v.CONTINUOUS_SLABS_45[i - 1][1]
        assert alpha > Fraction(2, 1) / (3 + d0), f"Slab45 [{d0},{d1}] does not beat 2/(3+d0)"
        cxy, scxy = v.PYTH[cxy_k]
        cz, scz = v.PYTH[cz_k]
        ok, margin, _, bad = v.certify_slab(d0, d1, cxy, scxy, cz, scz, lam, Fraction(4, 5), alpha, precomp)
        assert ok and margin >= 0, f"Failed slab45 [{d0},{d1}]: {margin} at {bad}"


def test_continuous_full_polytope_slabs_cover_unit_interval(precomp):
    assert v.CONTINUOUS_SLABS_10[0][0] == 0
    assert v.CONTINUOUS_SLABS_10[-1][1] == 1
    for i, (d0, d1, cxy_k, cz_k, lam, alpha) in enumerate(v.CONTINUOUS_SLABS_10):
        if i > 0:
            assert d0 == v.CONTINUOUS_SLABS_10[i - 1][1]
        assert alpha > Fraction(2, 1) / (3 + d0), f"Slab10 [{d0},{d1}] does not beat 2/(3+d0)"
        cxy, scxy = v.PYTH[cxy_k]
        cz, scz = v.PYTH[cz_k]
        ok, margin, _, bad = v.certify_slab(d0, d1, cxy, scxy, cz, scz, lam, Fraction(1, 1), alpha, precomp)
        assert ok and margin >= 0, f"Failed slab10 [{d0},{d1}]: {margin} at {bad}"
