"""Spots of an MCS frame: background, detection threshold, centroids and fluxes."""
import numpy as np

import mcsActor.windowedCentroid.centroid as centroid

GAIN = 2.24
"""e-/ADU of the Canon camera."""

SPOT_COLUMNS = ('spotId', 'x', 'y', 'x2', 'y2', 'xy', 'background', 'peak', 'flux', 'fluxerr')
"""Columns of the array of spots, in order."""

PEAK_REACH = 3
"""Pixels, along each axis, from a centroid within which the peak of its spot is looked for."""

MIN_THRESHOLD = 1.0
"""Lowest detection threshold (ADU): a frame without noise would otherwise be searched at zero."""


def fluxError(flux, noise, aperture, gain):
    """Statistical error of the flux summed in a circular aperture.

    Parameters
    ----------
    flux : `numpy.ndarray`
        ADU within the aperture, above the background.
    noise : `float`
        Standard deviation of a pixel (ADU).
    aperture : `float`
        Radius of the aperture (pix).
    gain : `float`
        e-/ADU.

    Returns
    -------
    `numpy.ndarray`
        ADU: the noise of the pixels of the aperture and the photon noise of the flux, in quadrature.
        NaN where flux is NaN. Changes of the spot between frames are not in it.
    """
    return np.sqrt(np.pi * aperture ** 2 * noise ** 2 + np.clip(flux, a_min=0, a_max=None) / gain)


def rawPeak(image, x, y):
    """Highest pixel of a frame within `PEAK_REACH` pixels, along each axis, of each position.

    Parameters
    ----------
    image : `numpy.ndarray`, shape (ny, nx)
    x, y : `numpy.ndarray`, shape (n,)
        Positions (pix), a pixel being centred on its indices.

    Returns
    -------
    `numpy.ndarray`, shape (n,)
        In the units of the image; NaN where the nearest pixel is not on the image.
    """
    col = np.rint(np.asarray(x, dtype=float))
    row = np.rint(np.asarray(y, dtype=float))
    onImage = (col >= 0) & (col <= image.shape[1] - 1) & (row >= 0) & (row <= image.shape[0] - 1)
    col = np.where(onImage, col, 0).astype(int)
    row = np.where(onImage, row, 0).astype(int)
    offset = np.arange(-PEAK_REACH, PEAK_REACH + 1)
    rows = np.clip(row[:, None, None] + offset[None, :, None], a_min=0, a_max=image.shape[0] - 1)
    cols = np.clip(col[:, None, None] + offset[None, None, :], a_min=0, a_max=image.shape[1] - 1)
    return np.where(onImage, image[rows, cols].max(axis=(1, 2)), np.nan)


def spotArray(spots, background, peak, fluxerr):
    """The spots of a frame, one row each, with the columns `SPOT_COLUMNS`.

    Parameters
    ----------
    spots : `numpy.ndarray`
        Record array of `centroid.centroid_only`.
    background : `float` or `numpy.ndarray`, shape (n,)
        Background of each spot (ADU); a `float` is given to every spot.
    peak, fluxerr : `numpy.ndarray`, shape (n,)
        Peak value and flux error of each spot (ADU).

    Returns
    -------
    `numpy.ndarray`, shape (n, 10)
        spotId counts from 1.
    """
    return np.column_stack([np.arange(len(spots)) + 1, spots['x'], spots['y'], spots['x2'], spots['y2'], spots['xy'],
                            np.broadcast_to(background, len(spots)), peak, spots['flux'], fluxerr])


def spotBackground(background, shape, x, y):
    """Background subtracted at the pixel nearest to each position.

    Parameters
    ----------
    background : `dict`
        As `centroid.subtractBackground` returns it for an image of `shape`.
    shape : `tuple` of `int`
        Rows and columns of the image.
    x, y : `numpy.ndarray`, shape (n,)
        Positions (pix), a pixel being centred on its indices.

    Returns
    -------
    `numpy.ndarray`, shape (n,)
        ADU: the rounded level of the column plus the rounded deviation of the smooth background; NaN where
        the position is not on the image.
    """
    x = np.asarray(x, dtype=float)
    deviation = centroid.smoothDeviation(background['mesh'], background['meshLevel'], shape, x, y)
    column = np.clip(np.floor(np.where(np.isfinite(x), x, 0) + 0.5).astype(int), a_min=0, a_max=shape[1] - 1)
    return np.floor(background['levels'][column] + 0.5) + deviation


def measureSpots(image, centParms):
    """Spots of a frame, found and measured on the image less its background.

    The background is a smooth background, from the medians of blocks of about 256 pixels, then the level
    of each column, its median; the noise is that of the lower half of the columns' distributions, after
    the smooth background (see `centroid.subtractBackground`). Spots are searched above findSigmaBckSub times
    that noise, `MIN_THRESHOLD` at least, and their flux is summed within `aperture` pixels of the centroid.

    Parameters
    ----------
    image : `numpy.ndarray`, shape (ny, nx)
        Frame as read from the camera; left untouched.
    centParms : `dict`
        fwhmx, fwhmy, boxFind, boxCent, nmin, maxIt, findSigmaBckSub, centSigma, aperture.

    Returns
    -------
    points : `numpy.ndarray`, shape (n, 10)
        See `spotArray`. background is the background subtracted at the centroid (see `spotBackground`);
        peak is read on the frame itself (see `rawPeak`).
    levels : `dict`
        background (median of the column levels), noise, findThresh, centThresh (ADU; the thresholds are
        above the background and are given to the centroid truncated to integers; its detection uses
        findThresh alone).
    """
    work = image.astype('<i4')
    background = centroid.subtractBackground(work)
    noise = background['noise']
    findThresh = max(centParms['findSigmaBckSub'] * noise, MIN_THRESHOLD)
    centThresh = max(centParms['centSigma'] * noise, MIN_THRESHOLD)

    spots = centroid.centroid_only(work, centParms['fwhmx'], centParms['fwhmy'], int(findThresh), int(centThresh),
                                   centParms['boxFind'], centParms['boxCent'], centParms['nmin'], centParms['maxIt'],
                                   0, aperture=centParms['aperture'])

    fluxerr = fluxError(spots['flux'], noise, centParms['aperture'], GAIN)
    points = spotArray(spots, spotBackground(background, image.shape, spots['x'], spots['y']),
                       rawPeak(image, spots['x'], spots['y']), fluxerr)

    return points, dict(background=float(np.median(background['levels'])), noise=noise, findThresh=findThresh,
                        centThresh=centThresh)


def measureSpotsAsIs(image, centParms, findThresh, centThresh, background):
    """Spots of a frame, found on the image as it is; no flux is measured.

    Parameters
    ----------
    image : `numpy.ndarray`, shape (ny, nx)
        Frame as read from the camera.
    centParms : `dict`
        fwhmx, fwhmy, boxFind, boxCent, nmin, maxIt.
    findThresh, centThresh : `float`
        Thresholds (ADU, as in the image), truncated to integers.
    background : `float`
        Background of the frame (ADU).

    Returns
    -------
    `numpy.ndarray`, shape (n, 10)
        See `spotArray`; flux and fluxerr are NaN.
    """
    spots = centroid.centroid_only(image.astype('<i4'), centParms['fwhmx'], centParms['fwhmy'], int(findThresh),
                                   int(centThresh), centParms['boxFind'], centParms['boxCent'], centParms['nmin'],
                                   centParms['maxIt'], 0)

    return spotArray(spots, background, spots['peak'], np.full(len(spots), np.nan))
