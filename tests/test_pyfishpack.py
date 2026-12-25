from __future__ import annotations

import math

import numpy as np
import pytest

import PyFishPack


def test_backend_info_and_exports() -> None:
    assert isinstance(PyFishPack.__version__, str)
    info = dict(PyFishPack.fishpack.backend_info())
    assert info == {
        "backend": "modern-fortran",
        "abi": "fortran-bind-c",
        "wrapper": "numpy-c-api",
    }
    expected_methods = {
        "backend_info",
        "genbun",
        "poistg",
        "pois3d",
        "hwscrt",
        "hstcrt",
        "hw3crt",
        "hwsplr",
        "hwscyl",
        "hstplr",
        "hstcyl",
        "hwsssp",
        "hstssp",
        "hwscsp",
        "hstcsp",
        "sor_standard1d",
        "sor_standard2d",
        "sor_standard3d",
        "sor_general2d",
        "sor_general3d",
        "sor_biharmonic2d",
        "rfftf",
        "rfftb",
        "sint",
        "cost",
        "sinqf",
        "sinqb",
        "cosqf",
        "cosqb",
        "cfftf",
        "cfftb",
    }
    available = {name for name in dir(PyFishPack.fishpack) if not name.startswith("_")}
    assert expected_methods <= available


def test_genbun_ucar_example() -> None:
    m, n = 20, 40
    idimf = m + 2
    dx = 1.0 / m
    dy = 2.0 * math.pi / n
    x = np.arange(m + 1, dtype=np.float64) * dx
    y = -math.pi + np.arange(n, dtype=np.float64) * dy

    a = np.zeros(m, dtype=np.float64)
    b = np.zeros(m, dtype=np.float64)
    c = np.zeros(m, dtype=np.float64)
    rhs = np.zeros((idimf, n), dtype=np.float64, order="F")

    s = (dy / dx) ** 2
    for i in range(1, m - 1):
        t = 1.0 + x[i]
        t2 = t * t
        a[i] = (t2 + t * dx) * s
        b[i] = -2.0 * t2 * s
        c[i] = (t2 - t * dx) * s
    a[0] = 0.0
    b[0] = -2.0 * s
    c[0] = -b[0]
    b[m - 1] = -2.0 * s * (1.0 + x[m - 1]) ** 2
    a[m - 1] = (-b[m - 1] / 2.0) + (1.0 + x[m - 1]) * dx * s
    c[m - 1] = 0.0

    dy2 = dy * dy
    for j in range(n):
        rhs[1 : m - 1, j] = 3.0 * (1.0 + x[1 : m - 1]) ** 4 * dy2 * np.sin(y[j])
    t = 1.0 + x[m - 1]
    t2 = t * t
    t4 = t2 * t2
    rhs[0, :] = (11.0 + 8.0 / dx) * dy2 * np.sin(y)
    rhs[m - 1, :] = (3.0 * t4 * dy2 - 16.0 * t2 * s + 16.0 * t * s * dx) * np.sin(y)

    solution, ierror = PyFishPack.fishpack.genbun(0, n, 1, m, a, b, c, rhs)
    assert ierror == 0
    exact = ((1.0 + x[:m])[:, None] ** 4) * np.sin(y)[None, :]
    error = float(np.max(np.abs(exact - solution[:m, :n])))
    assert abs(error - 0.964062912725572e-2) <= 5e-12


def test_hwscrt_ucar_example() -> None:
    m, n = 40, 80
    idimf = m + 5
    mbdcnd, nbdcnd = 2, 0
    elmbda = -4.0
    x = 2.0 * np.arange(m + 1, dtype=np.float64) / m
    y = -1.0 + 4.0 * np.arange(n + 1, dtype=np.float64) / n
    bda = np.zeros(1, dtype=np.float64)
    bdb = 4.0 * np.cos((y + 1.0) * (math.pi / 2.0))
    bdc = np.zeros(1, dtype=np.float64)
    bdd = np.zeros(1, dtype=np.float64)
    rhs = np.zeros((idimf, n + 1), dtype=np.float64, order="F")

    pi2 = math.pi**2
    for j in range(n + 1):
        rhs[1 : m + 1, j] = (
            2.0 - (4.0 + pi2 / 4.0) * (x[1 : m + 1] ** 2)
        ) * math.cos((y[j] + 1.0) * (math.pi / 2.0))

    solution, pertrb, ierror = PyFishPack.fishpack.hwscrt(
        0.0, 2.0, m, mbdcnd, bda, bdb, -1.0, 3.0, n, nbdcnd, bdc, bdd, elmbda, rhs
    )
    assert ierror == 0
    assert abs(pertrb) <= 5e-14
    exact = (x[:, None] ** 2) * np.cos((y[None, :] + 1.0) * (math.pi / 2.0))
    error = float(np.max(np.abs(exact - solution[: m + 1, : n + 1])))
    assert abs(error - 0.536508246868017e-3) <= 5e-12


def test_sor_kernels_manufactured() -> None:
    ny, nx = 24, 26
    dy, dx = 1.0, 1.0
    y = np.arange(ny, dtype=np.float64)[:, None]
    x = np.arange(nx, dtype=np.float64)[None, :]
    exact = np.sin(math.pi * y / (ny - 1.0)) * np.sin(math.pi * x / (nx - 1.0))
    force = np.zeros_like(exact)
    force[1:-1, 1:-1] = (
        exact[2:, 1:-1] - 2.0 * exact[1:-1, 1:-1] + exact[:-2, 1:-1]
    ) / (dy * dy) + (
        exact[1:-1, 2:] - 2.0 * exact[1:-1, 1:-1] + exact[1:-1, :-2]
    ) / (dx * dx)
    ones = np.ones_like(exact)
    zeros = np.zeros_like(exact)
    solved, _relerr, overflow, _loops = PyFishPack.fishpack.sor_standard2d(
        zeros, ones, zeros, ones, force, dy, dx, "fixed", "fixed", 1.7, -9.99e8, 20000, 1e-12
    )
    assert not overflow
    assert float(np.max(np.abs(solved - exact))) <= 1e-8


def test_fftpack_spectral_transform_roundtrip() -> None:
    angles = np.linspace(0.0, 2.0 * math.pi, 24, endpoint=False)
    signal = np.sin(angles) + 0.25 * np.cos(2.0 * angles)
    coeff = PyFishPack.spectral_transform(signal, kind="rfft", direction="forward")
    restored = PyFishPack.spectral_transform(
        coeff, kind="rfft", direction="inverse", normalize=True
    )
    assert np.allclose(restored, signal, atol=1e-12)

    csignal = np.exp(1j * np.linspace(0.0, 2.0 * math.pi, 18, endpoint=False))
    ccoeff = PyFishPack.spectral_transform(csignal, kind="cfft", direction="forward")
    crestored = PyFishPack.spectral_transform(
        ccoeff, kind="cfft", direction="inverse", normalize=True
    )
    assert np.allclose(crestored, csignal, atol=1e-12)


def test_equation_inversions_numpy() -> None:
    ny, nx = 24, 28
    dy, dx = 1.2, 0.8
    y = np.arange(1, ny + 1, dtype=np.float64)[:, None]
    x = np.arange(1, nx + 1, dtype=np.float64)[None, :]
    exact = np.sin(math.pi * y / (ny + 1.0)) * np.sin(math.pi * x / (nx + 1.0))
    rhs = -2.0 * exact / (dy * dy) - 2.0 * exact / (dx * dx)
    rhs[1:, :] += exact[:-1, :] / (dy * dy)
    rhs[:-1, :] += exact[1:, :] / (dy * dy)
    rhs[:, 1:] += exact[:, :-1] / (dx * dx)
    rhs[:, :-1] += exact[:, 1:] / (dx * dx)

    solved = PyFishPack.invert_Poisson(rhs, spacing=(dy, dx))
    assert np.allclose(solved, exact, atol=1e-10)

    solved_geo = PyFishPack.invert_geostrophic(
        rhs * 1e-4, mParams={"f0": 1e-4, "beta": 0.0}, spacing=(dy, dx)
    )
    assert np.allclose(solved_geo, exact, atol=1e-10)

    solved_geo_beta = PyFishPack.invert_geostrophic(
        rhs * 1e-4,
        mParams={"f0": 1e-4, "beta": 2e-11},
        iParams={"mxLoop": 15000, "tolerance": 1e-10},
        spacing=(dy, dx),
    )
    assert np.all(np.isfinite(solved_geo_beta))


def test_equation_inversions_xarray() -> None:
    xr = pytest.importorskip("xarray")

    ny, nx = 20, 22
    y = np.arange(1, ny + 1, dtype=np.float64)
    x = np.arange(1, nx + 1, dtype=np.float64)
    exact = np.sin(math.pi * y[:, None] / (ny + 1.0)) * np.sin(
        math.pi * x[None, :] / (nx + 1.0)
    )
    rhs = -4.0 * exact
    rhs[1:, :] += exact[:-1, :]
    rhs[:-1, :] += exact[1:, :]
    rhs[:, 1:] += exact[:, :-1]
    rhs[:, :-1] += exact[:, 1:]

    da = xr.DataArray(rhs, coords={"y": y, "x": x}, dims=("y", "x"))
    solved = PyFishPack.invert_Poisson(da, dims=("y", "x"))
    assert isinstance(solved, xr.DataArray)
    assert np.allclose(solved.values, exact, atol=1e-10)


def test_hwsplr_and_hwscyl_ucar_examples() -> None:
    m, n = 50, 48
    idimf = 100
    mp1, np1 = m + 1, n + 1
    r = np.arange(mp1, dtype=np.float64) / m
    theta = np.arange(np1, dtype=np.float64) * ((0.5 * math.pi) / n)
    bda = np.zeros(1, dtype=np.float64)
    bdb = np.zeros(1, dtype=np.float64)
    bdc = np.zeros(mp1, dtype=np.float64)
    bdd = np.zeros(mp1, dtype=np.float64)
    rhs = np.zeros((idimf, m), dtype=np.float64, order="F")
    rhs[mp1 - 1, :np1] = 1.0 - np.cos(4.0 * theta)
    rhs[:m, :np1] = 16.0 * r[:m, None] ** 2

    solution, pertrb, ierror = PyFishPack.fishpack.hwsplr(
        0.0, 1.0, m, 5, bda, bdb, 0.0, 0.5 * math.pi, n, 3, bdc, bdd, 0.0, rhs
    )
    assert ierror == 0
    assert abs(pertrb) <= 5e-14
    exact = (r[:, None] ** 4) * (1.0 - np.cos(4.0 * theta)[None, :])
    error = float(np.max(np.abs(exact - solution[:mp1, :np1])))
    assert abs(error - 0.619134227874629e-3) <= 5e-12
