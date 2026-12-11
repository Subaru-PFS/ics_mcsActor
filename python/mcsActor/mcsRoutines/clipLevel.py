"""Clip level of the Canon reads, measured on frames taken with the light ramped up.

Each read of the Canon detector clips on its own, at a level above its bias that differs from pixel to
pixel (see `saturation`). A coadd pixel whose reads that hold light have all clipped stops rising when the
light rises: it stays at n biases plus k times its clip, where n is the number of reads and k the number of
them that hold light. k depends on the row and on the phase of the frame, so it changes from frame to frame.
At 0.8 s a coadd sums two reads, k is 1 or 2 and is read off the pixel's value in each frame; longer
exposures leave it ambiguous. `measureClip` takes the pixels of the spots' cores that rose over the ramp and
whose value per read that holds light stopped changing between its two brightest levels, and gives the
median of their clips.
"""
import dataclasses

import numpy as np

from mcsActor.mcsRoutines import saturation

CORE_RADIUS = 3
"""Pixels examined: within this many pixels of a spot's centroid along each axis."""

PLATEAU_TOLERANCE = 0.005
"""Largest change, as a fraction of it, of the value per read that holds light of a pixel clipped in every
such read: between the two brightest levels, and between the frames of each of them."""

MIN_RISE = 0.2
"""Smallest rise of an examined pixel from the dimmest level to the brightest, as a fraction of its value
above the biases at the brightest: a pixel that did not rise with the light (a hot pixel) gives no clip."""

MIN_LEVEL = 0.5
"""Lowest value per read that holds light, as a fraction of the configured clip level, of a pixel taken as
clipped."""

MIN_PIXELS = 100
"""Fewer clipped pixels than this: the brightest level clips few pixels, those whose clip is lowest."""


@dataclasses.dataclass
class ClipMeasurement:
    """Clip level measured on a ramp.

    clipLevel : median clip of the clipped pixels (ADU above the bias, one read); NaN when none.
    sigma : robust standard deviation of their clips (ADU); NaN when none.
    nPixels : number of clipped pixels.
    nSpots : number of spots with at least one clipped pixel.
    nReads : reads per coadd.
    """
    clipLevel: float
    sigma: float
    nPixels: int
    nSpots: int
    nReads: int


def levelGroups(frameIds, nExposures):
    """Frames of a ramp, grouped by level.

    Parameters
    ----------
    frameIds : sequence of `int`
        Frames, nExposures per level, dimmest level first.
    nExposures : `int`
        Frames per level, two at least: a pixel is taken only if they agree (see `measureClip`).

    Returns
    -------
    `list` of `list` of `int`

    Raises
    ------
    ValueError
        When there are fewer than two frames per level, or the frames do not fill whole levels, or make fewer
        than two.
    """
    frameIds = [int(frameId) for frameId in frameIds]
    if nExposures < 2:
        raise ValueError(f'the clip level needs two frames per level at least, got {nExposures}')
    if len(frameIds) % nExposures:
        raise ValueError(f'{len(frameIds)} frames do not make levels of {nExposures} frames')
    groups = [frameIds[i:i + nExposures] for i in range(0, len(frameIds), nExposures)]
    if len(groups) < 2:
        raise ValueError(f'the clip level needs two levels at least, got {len(groups)}')
    return groups


def coreBoxes(image, x, y, radius=CORE_RADIUS):
    """Pixels around each spot's centroid.

    Parameters
    ----------
    image : `numpy.ndarray`, shape (ny, nx)
        Frame as read from the camera.
    x, y : `numpy.ndarray`, shape (nSpots,)
        Centroids (pix).
    radius : `int`
        Half size of the box.

    Returns
    -------
    `numpy.ndarray` of `float`, shape (nSpots, 2 radius + 1, 2 radius + 1)
        NaN for a spot whose box is not entirely on the frame, or whose centroid is not finite.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    ny, nx = image.shape
    finite = np.isfinite(x) & np.isfinite(y)
    cols = np.rint(np.where(finite, x, 0.0)).astype(int)
    rows = np.rint(np.where(finite, y, 0.0)).astype(int)
    inside = finite & (rows >= radius) & (rows < ny - radius) & (cols >= radius) & (cols < nx - radius)

    offsets = np.arange(-radius, radius + 1)
    r = np.clip(rows, radius, ny - radius - 1)[:, None, None] + offsets[None, :, None]
    c = np.clip(cols, radius, nx - radius - 1)[:, None, None] + offsets[None, None, :]
    boxes = image[r, c].astype(float)
    boxes[~inside] = np.nan
    return boxes


def measureClip(cores, exptime, clipGuess, tolerance=PLATEAU_TOLERANCE, minRise=MIN_RISE):
    """Clip level of the pixels that stopped rising between the two brightest levels of a ramp.

    In each frame, a pixel's value above the biases is divided by k, the number of its reads that hold
    light, taken as the nearest whole multiple of clipGuess (1 to n). A pixel is taken as clipped in every
    read that holds light when that value per read is at least `MIN_LEVEL` times clipGuess at the brightest
    level, changes by at most tolerance of it between the means of the two brightest levels and between the
    frames of each of them, and when the pixel rose by minRise of its value since the dimmest level. Its
    clip is its mean value per read at the brightest level.

    Parameters
    ----------
    cores : `numpy.ndarray`, shape (nLevels, nExposures, nSpots, ny, nx)
        Raw values of the spots' cores (see `coreBoxes`), dimmest level first; NaN where not measured.
    exptime : `float`
        Exposure time of the frames (s).
    clipGuess : `float`
        Clip level k is read against (ADU above the bias, one read), within about a third of the true one
        at 0.8 s.
    tolerance : `float`
        See above.
    minRise : `float`
        See above.

    Returns
    -------
    `ClipMeasurement`
    """
    cores = np.asarray(cores, dtype=float)
    if cores.ndim != 5 or cores.shape[0] < 2:
        raise ValueError(f'cores must be (nLevels >= 2, nExposures, nSpots, ny, nx), got {cores.shape}')

    nReads = saturation.nReads(exptime)
    net = cores - nReads * saturation.BIAS_PER_READ
    with np.errstate(invalid='ignore', divide='ignore'):
        perRead = net / np.clip(np.rint(net / clipGuess), 1, nReads)
        level = perRead.mean(axis=1)
        top, previous = level[-1], level[-2]
        spread = np.maximum(perRead[-1].max(axis=0) - perRead[-1].min(axis=0),
                            perRead[-2].max(axis=0) - perRead[-2].min(axis=0))
        mean = net.mean(axis=1)

        clipped = ((top >= MIN_LEVEL * clipGuess) &
                   (np.abs(top - previous) <= tolerance * top) &
                   (spread <= tolerance * top) &
                   (mean[-1] - mean[0] >= minRise * mean[-1]))
    clips = top[clipped]

    nSpots = int(clipped.reshape(clipped.shape[0], -1).any(axis=1).sum())
    if len(clips) == 0:
        return ClipMeasurement(np.nan, np.nan, 0, nSpots, nReads)

    median = float(np.median(clips))
    sigma = float(1.4826 * np.median(np.abs(clips - median)))
    return ClipMeasurement(median, sigma, int(len(clips)), nSpots, nReads)


def clipKeyword(frameIds, measured):
    """clipLevel keyword: first and last frame, clip level, sigma (ADU), pixels, spots, reads per coadd."""
    return (f'clipLevel={frameIds[0]},{frameIds[-1]},{measured.clipLevel:.1f},{measured.sigma:.1f},'
            f'{measured.nPixels},{measured.nSpots},{measured.nReads}')
