"""Survey v0.5 screening, adapted from search.py, periods.py, scale.py and extra/check.py."""
import numpy as np
from astropy.timeseries import BoxLeastSquares, LombScargle
from scipy.optimize import minimize_scalar

# The pilot "clean" threshold was frozen before the million-target scan.
CUT = 6.056901320402092
FREQ = np.linspace(1 / 10.25, 1 / 1.35, 2301)
DUR = np.array([1.5, 2., 3., 4.]) / 24
TAU = 2 * np.pi


def scatter(x):
    return max(1e-10, 1.4826 * np.median(np.abs(x - np.median(x))))


def events(t, y, period, epoch, duration):
    """Count local dips, retaining the survey's sideband fallback."""
    cycle = np.rint((t - epoch) / period).astype(int)
    delta = t - epoch - cycle * period
    inside = np.abs(delta) < duration / 2
    hits = []
    for k in np.unique(cycle[inside]):
        on = inside & (cycle == k)
        if on.sum() < 3:
            continue
        off = (cycle == k) & (abs(delta) > duration * .75) & (abs(delta) < duration * 1.6)
        level = np.median(y[off]) if off.sum() >= 4 else 0.
        hits.append(level - np.mean(y[on]))
    return np.asarray(hits)


def boxes(t, residual):
    """Blind unit-weight BLS for the 1800 s and 600 s branches."""
    if len(t) != len(residual) or len(t) < 30 or not np.all(np.diff(t) > 0):
        raise ValueError("Expected at least 30 finite, strictly ordered samples")
    if not np.all(np.isfinite(residual)) or np.std(residual) == 0:
        raise ValueError("Invalid or constant residuals")
    sigma = scatter(residual)
    y = np.clip(residual, -15 * sigma, 15 * sigma)
    model = BoxLeastSquares(t - t[0], y, dy=sigma / np.ones(len(t)))
    coarse = model.power(1 / FREQ, DUR, objective="snr", oversample=6).power
    if not np.isfinite(coarse).all():
        raise ValueError("Insufficient sampling for the survey grid")
    fine = FREQ[np.argmax(coarse)] + np.arange(-12, 13) * (FREQ[1] - FREQ[0]) / 10
    fine = fine[(fine >= FREQ[0]) & (fine <= FREQ[-1])]
    fit = model.power(1 / fine, DUR, objective="snr", oversample=12)
    j = int(np.argmax(fit.power))
    p = float(fit.period[j])
    epoch = float(fit.transit_time[j] + t[0])
    duration = float(fit.duration[j])
    depth = float(fit.depth[j])
    snr = float(fit.power[j])
    score = float((snr - np.median(coarse)) / scatter(coarse))
    hits = events(t, y, p, epoch, duration)
    dips = int(sum(hits > 0))
    repeated = int(sum(hits * 1e6 > .35 * (depth * 1e6)))
    passed = score >= CUT and dips >= 2
    return dict(period=p, epoch_btjd=epoch, duration_h=24 * duration,
                depth_ppm=depth * 1e6, snr=snr, score=score,
                events=len(hits), dips=dips, noise_ppm=float(sigma * 1e6),
                bins=len(t), passed=int(passed), n_repeated=repeated,
                strong=int(passed and snr >= 9 and repeated >= 3))


def compare(primary, blind):
    """Compare two independently selected periods at the second sector's midpoint."""
    t, result = blind
    # The original inter-sector stage reads 11-significant-digit scan CSVs.
    p, e = (float(f"{primary[k]:.11g}") for k in ("period", "epoch_btjd"))
    ratio = result["period"] / p
    near = abs(ratio - 1) < .01
    cycles = round(((t[0] + t[-1]) * .5 - e) / p)
    ref = e + cycles * p
    period = result["period"]
    offset = abs((ref - result["epoch_btjd"] + period / 2) % period - period / 2) * 24
    return dict(blind_period=period, blind_epoch_btjd=result["epoch_btjd"],
                blind_score=result["score"], blind_passed=result["passed"],
                period_match=int(near), phase_offset_h=float(offset) if near else None,
                strict_phase=int(offset < 1) if near else None,
                pixel_queue=int(bool(result["passed"] and near and offset < 1)))


def remove_trends(t, y):
    """Project out the mean and slope on either side of zero."""
    z = np.array(y, dtype=float, copy=True)
    for h in (t < 0, t >= 0):
        if not h.any():
            continue
        tx = t[h] - np.mean(t[h])
        z[h] -= np.mean(z[h])
        if np.dot(tx, tx) > 0:
            z[h] -= tx * np.dot(tx, z[h]) / np.dot(tx, tx)
    return z


def fit_wave(t, z, frequency):
    angle = TAU * frequency * t
    c = remove_trends(t, np.cos(angle))
    s = remove_trends(t, np.sin(angle))
    design = np.array([[c @ c, c @ s], [c @ s, s @ s]])
    b = np.array([c @ z, s @ z])
    co = np.linalg.solve(design, b)
    return (float((co @ b) / (z @ z)), float(np.hypot(*co)),
            float(np.arctan2(co[1], co[0]) / TAU % 1))


def peak(t, z):
    lo, hi = .2, 23.95
    df = 1 / (10 * np.ptp(t))
    grid = np.arange(lo, hi, df)
    power = LombScargle(t, z).power(grid, method="fast", assume_regular_frequency=True)
    f = float(grid[np.nanargmax(power)])
    return float(minimize_scalar(
        lambda x: -fit_wave(t, z, x)[0],
        bounds=(max(lo, f - df * 2), min(hi, f + df * 2)),
        method="bounded", options={"xatol": 1e-8}).x)


def waves(time, z):
    """Lomb–Scargle stability test on a pre-detrended, quality-zero series."""
    t = time - (time.min() + time.max()) * .5
    i, j = t < 0, t >= 0
    if min(i.sum(), j.sum()) < 4:
        raise ValueError("Insufficient points in one half for a sinusoid")
    f = peak(t, z)
    r2, amp, _ = fit_wave(t, z, f)
    f1, f2 = peak(t[i], z[i]), peak(t[j], z[j])
    r1, a1, h1 = fit_wave(t[i], z[i], f)
    rlast, a2, h2 = fit_wave(t[j], z[j], f)
    _, b, epoch = fit_wave(t[i], z[i], f1)
    pred = remove_trends(t[j], b * np.cos(TAU * (f1 * t[j] - epoch)))
    forecast = 1 - np.sum((z[j] - pred)**2) / np.sum(z[j]**2)
    span = np.ptp(t)
    drift = abs((h1 - h2 + .5) % 1 - .5)
    stable = (r2 >= .1 and min(r1, rlast) >= .05 and min(a1, a2) / max(a1, a2) >= .5
              and drift <= .1 and max(abs(f1 - f), abs(f2 - f)) * span <= 1
              and forecast > 0 and f * span >= 5)
    return dict(ls_n_used=len(t), ls_period=1 / f, ls_r2=r2, ls_amp_ppt=amp,
                ls_phase_drift=drift, ls_forecast_r2=float(forecast), ls_stable=int(stable))


def primary_scan(ksp_series, sap_series, wave_series):
    """Run the two eclipse searches and the independent sinusoid check."""
    result = boxes(*ksp_series)
    sap = boxes(*sap_series)
    result.update(sap_period=sap["period"], sap_pass=sap["passed"],
                  sap_agree=int(abs(sap["period"] / result["period"] - 1) < .01))
    result.update(waves(*wave_series))
    return result
