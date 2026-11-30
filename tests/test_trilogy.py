from __future__ import annotations

from pathlib import Path

import astropy.io.fits as fits
import numpy as np
import pytest

from trilogy import Trilogy, TrilogyConfig
from trilogy.trilogy import ImageStats, apply_scaling, auto_adjust_parameters, compute_scaling_k


def test_compute_scaling_k_exact_root() -> None:
    """When a positive root exists, log10(k*dx1 + 1) / log10(k*dx2 + 1) == noiselum."""
    x0, x1, x2 = -0.005819, 0.182306, 7.495169
    noiselum = 0.08
    k = compute_scaling_k((x0, x1, x2), noiselum)
    assert k > 0
    achieved = np.log10(k * (x1 - x0) + 1.0) / np.log10(k * (x2 - x0) + 1.0)
    assert achieved == pytest.approx(noiselum, rel=1e-6)


def test_compute_scaling_k_no_positive_root_fallback() -> None:
    """When n * dx1 >= dx2 (no positive root), fall back to positive 1 / dx2 without warnings."""
    x0, x1, x2 = -9.029316, 177.421204, 305.357361
    noiselum = 0.175
    k = compute_scaling_k((x0, x1, x2), noiselum)
    assert k == pytest.approx(1.0 / (x2 - x0), rel=1e-9)


def test_compute_scaling_k_half_noiselum_kids_like() -> None:
    """KiDS-like small fluxes where x1 > (x0 + x2)/2 must still return positive k (never blank image)."""
    x0, x1, x2 = -6.96e-12, 6.79e-11, 1.83e-11
    k = compute_scaling_k((x0, x1, x2), 0.5)
    assert k > 0
    rng = np.random.default_rng(0)
    img = rng.normal(0.0, 3e-12, size=(64, 64)).astype(np.float32)
    img[30:35, 30:35] += 2e-11
    scaled = apply_scaling(img, (x0, x1, x2), k)
    assert scaled.max() > 0


def test_auto_adjust_preserves_small_flux_units() -> None:
    """Surveys calibrated in small units (e.g. KiDS ~1e-11) must not have satpercent overwritten."""
    cfg = TrilogyConfig(satpercent=0.001, noiselum=0.5, noisesig=27.5, verbose=False)
    stats = ImageStats(mean=1e-13, std=3e-12, median=0.0, min_val=-1e-11, max_val=2e-11, percentile_99=1.5e-11)
    out = auto_adjust_parameters(cfg, stats, channel="L")
    assert out.satpercent == pytest.approx(0.001)


def test_trilogy_verbose_false_is_silent(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Setting verbose=False must produce no stdout output for both single-band and RGB."""
    rng = np.random.default_rng(42)
    paths = []
    for name in ("g.fits", "r.fits", "i.fits"):
        data = rng.normal(0.0, 1.0, size=(64, 64)).astype(np.float32)
        data[28:36, 28:36] += 50.0
        p = tmp_path / name
        fits.PrimaryHDU(data=data).writeto(p)
        paths.append(p)

    im_l = Trilogy(images=paths[1], noiselum=0.15, satpercent=0.01, verbose=False).run()
    assert im_l.mode == "L"
    assert im_l.size == (64, 64)

    out_png = Trilogy(
        images={"R": [paths[2]], "G": [paths[1]], "B": [paths[0]]},
        outname="rgb",
        outdir=tmp_path,
        noiselum=0.15,
        satpercent=0.01,
        verbose=False,
    ).save()
    assert out_png.exists()
    captured = capsys.readouterr()
    assert captured.out == ""
