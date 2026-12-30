"""Event-image localization from the v0.5 registered.py box branch."""
import numpy as np
from scipy.optimize import least_squares

YY, XX = np.indices((9, 9))


def gaussian(image, pos):
    """Fit the dominant peak in the survey search region, in zero-based (x, y)."""
    region = np.hypot(XX - pos[0], YY - pos[1]) < 3.35
    iy, ix = np.unravel_index(np.argmax(np.where(region, image, -np.inf)), image.shape)
    local = np.hypot(XX - ix, YY - iy) < 2.85
    x, y, z = XX[local], YY[local], image[local]
    scale = np.max(np.abs(z)) + 1e-10
    z = z / scale

    def residual(params):
        u, v, w, a, c = params
        return a * np.exp(-((x - u)**2 + (y - v)**2) / (2 * w**2)) + c - z

    def jacobian(params):
        u, v, w, a, _ = params
        g = np.exp(-((x - u)**2 + (y - v)**2) / (2 * w**2))
        return np.column_stack((a * g * (x - u) / w**2, a * g * (y - v) / w**2,
                                a * g * ((x - u)**2 + (y - v)**2) / w**3, g, np.ones_like(g)))

    fit = least_squares(
        residual, [ix, iy, .76, max(z.max() - np.median(z), .01), np.median(z)],
        jac=jacobian, max_nfev=32, ftol=1e-6,
        bounds=([ix - 1.6, iy - 1.6, .38, 0, -np.inf],
                [ix + 1.6, iy + 1.6, 1.58, np.inf, np.inf]))
    u, v, w, a, _ = fit.x
    return np.array([u, v, w, np.sqrt(np.mean(fit.fun**2)) / max(a, 1e-8)])


def locate(tic, sector, maps):
    """Bootstrap whole eclipse images, including a new peak search in each draw."""
    pos = np.asarray(maps["target_xy"])
    blocks = np.asarray(maps["differences"])
    alt = np.asarray(maps["alternative"])
    n = len(blocks)
    if blocks.shape != (n, 9, 9) or n == 0:
        raise ValueError("Expected one 9 by 9 map per usable event")
    if n >= 5:
        center = np.median(blocks, axis=0)
        lim = 4 * 1.4826 * np.median(abs(blocks - center), axis=0)
        blocks = np.clip(blocks, center - lim, center + lim)
    image = blocks.mean(axis=0)
    x, y, w, res = gaussian(image, pos)
    xy = np.array([x, y])
    offset = np.linalg.norm(pos - xy)
    sep = np.linalg.norm(gaussian(alt, pos)[:2] - xy)
    rng = np.random.default_rng([810040, int(tic), int(sector)])
    ids = rng.integers(n, size=(160, n))
    images = blocks[ids].mean(axis=1)
    bs = np.asarray([gaussian(z, pos)[:2] for z in images])
    lo, hi = np.percentile(np.linalg.norm(bs - pos, axis=1), [2.5, 97.5])
    spread = np.percentile(np.linalg.norm(bs - xy, axis=1), 95)
    mask = np.exp(-((XX - x)**2 + (YY - y)**2) / (2 * w * w))
    mask -= mask.mean()
    amp = np.sum(image * mask)
    noise = np.std(np.sum(images * mask, axis=(1, 2)), ddof=1)
    quality = amp / max(noise, 1e-8)
    half = [gaussian(a.mean(axis=0), pos)[:2] for a in np.array_split(blocks, 2) if len(a)]
    split = np.linalg.norm(half[0] - half[-1])
    warn = []
    if n < 4:
        warn.append("few")
    if quality < 5 or amp <= 0:
        warn.append("weak")
    if spread > .5 or split > .65 or sep > .6:
        warn.append("drift")
    if w < .42 or w > 1.5 or res > .24:
        warn.append("shape")
    if min(x, y, 8 - x, 8 - y) < 1.1:
        warn.append("edge")
    if warn:
        status = "uncertain"
    elif offset <= .35 and hi < .55:
        status = "near"
    elif offset > .6 and lo > .4:
        status = "offset"
    else:
        status = "border"
    return dict(blocks=n, status=status, warnings="|".join(warn), x=float(x), y=float(y),
                offset_px=float(offset), lo=float(lo), hi=float(hi), spread=float(spread),
                alt_delta=float(sep), half_delta=float(split), width=float(w),
                rel_resid=float(res), amp_to_scatter=float(quality))
