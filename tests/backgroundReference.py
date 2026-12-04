"""The background of an image as `centroid.subtractBackground` takes it off, computed with numpy."""
import numpy as np

MESH_SIZE = 256
MESH_STEP = 4


def meshBlocks(n):
    """Blocks of about MESH_SIZE pixels along an axis of n pixels, one at least."""
    return max(1, (n + MESH_SIZE // 2) // MESH_SIZE)


def mesh(image):
    """Median of each block, of every MESH_STEP-th row; shape (row blocks, column blocks)."""
    ny, nx = image.shape
    rows = [b * ny // meshBlocks(ny) for b in range(meshBlocks(ny) + 1)]
    cols = [b * nx // meshBlocks(nx) for b in range(meshBlocks(nx) + 1)]
    return np.array([[np.median(image[rows[j]:rows[j + 1]:MESH_STEP, cols[i]:cols[i + 1]])
                      for i in range(len(cols) - 1)] for j in range(len(rows) - 1)])


def axis(n, pixels):
    """Block whose centre is at or before each pixel, clipped to the one before last, and the next one's weight."""
    nBlocks = meshBlocks(n)
    starts = [b * n // nBlocks for b in range(nBlocks + 1)]
    centres = np.array([0.5 * (starts[b] + starts[b + 1] - 1) for b in range(nBlocks)])
    pixels = np.asarray(pixels, dtype=float)
    if nBlocks == 1:
        return np.zeros(len(pixels), dtype=int), np.zeros(len(pixels)), np.zeros(len(pixels), dtype=int)
    block = np.clip(np.searchsorted(centres, pixels, side='right') - 1, a_min=0, a_max=nBlocks - 2)
    return block, (pixels - centres[block]) / (centres[block + 1] - centres[block]), block + 1


def deviation(image, rows, cols):
    """Smooth background less the median of the blocks, rounded, at pixels (rows, cols); 0 on a flat mesh."""
    blocks = mesh(image)
    level = np.median(blocks)
    if np.all(np.abs(blocks - level) < 0.5):
        return np.zeros(np.broadcast(rows, cols).shape)
    j, wy, j1 = axis(image.shape[0], np.ravel(rows))
    i, wx, i1 = axis(image.shape[1], np.ravel(cols))
    left = (1 - wy) * blocks[j, i] + wy * blocks[j1, i]
    right = (1 - wy) * blocks[j, i1] + wy * blocks[j1, i1]
    value = (1 - wx) * left + wx * right
    return np.floor(value - level + 0.5).reshape(np.broadcast(rows, cols).shape)


def deviationImage(image):
    """Smooth background less the median of the blocks, rounded, at every pixel."""
    rows, cols = np.mgrid[:image.shape[0], :image.shape[1]]
    return deviation(image, rows, cols).astype(np.int64)


def subtracted(image):
    """The image less its smooth background deviation, then less floor(level + 0.5) of each column, and the levels."""
    flat = np.asarray(image, dtype=np.int64) - deviationImage(image)
    levels = np.median(flat, axis=0)
    return (flat - np.floor(levels + 0.5).astype(np.int64)).astype('<i4'), levels
