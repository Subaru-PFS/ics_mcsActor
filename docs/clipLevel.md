# Measuring the clip level

The saturation flags (`docs/saturation.md`) scale with `clipLevel`, the level above its bias at which one
read of the Canon detector clips, in the `saturation` section of pfs_instdata `config/actors/mcs.yaml`. The
level drifts, so it is measured again every two to three months on frames taken with the light ramped up:

```
iic measureClipLevel
```

## The ramp

iic reads the period and duty cycle of the fiducial LEDs (`peb led status`) and the bia power of each enu
(`enu_smN bia status`). Then, at each level of the `measureClipLevel` section of pfs_instdata
`config/actors/iic.yaml`, dimmest first, it sets the bia power (`sps bia on power=`) and the LED duty cycle
(`peb led config`), turns the LEDs on and takes `nExposures` MCS frames of `exptime` seconds, without
centroiding them. It then sends every frame to `mcs measureClipLevel frameIds=... nExposures=N`, which
waits up to 30 s for a frame still being written. At the end, also when the sequence or its finalization
fails, it turns the LEDs and the bia off, restores the LED period and duty cycle and each enu's bia power,
and turns the LEDs off again; a step that does not succeed is named in a warning. peb reports the duty cycle
to 0.1 %, so the LEDs may come back one step of the board (0.1 %) below. The cobras are not moved: they must
be where their spots do not overlap.

| setting | value | |
|---|---|---|
| `exptime` | 0.8 | s; a 0.8 s coadd holds two reads |
| `nExposures` | 2 | frames per level; a pixel is taken only if they agree |
| `ledDutyCycle` | 1, 3, 6, 10 | %, one per level; iic refuses more than 10 % |
| `biaPower` | 10, 25, 50, 100 | %, one per level |

Both must rise at every level; the dimmest level should leave most spots unclipped, and the two brightest
must clip most pixels of the spots' cores, in every read that holds light. The values are a first choice,
to be set on the first run; at the lowest bia power the enu must still see the bia lit to switch it on.

## The clip level

A coadd of n reads, of which k hold light, stops rising once those k reads have clipped: it stays at n
biases plus k times the clip of the pixel. k depends on the row and on the phase of the frame, so it changes
from frame to frame. At 0.8 s n is 2 and k is 1 or 2: in each frame, a pixel's value above the biases is
divided by k, the nearest whole multiple of the configured `clipLevel`, which only needs to be within about
a third of the true one.

`mcs measureClipLevel` finds the spots of the last frame of the brightest level and, in every frame, takes
the pixels within 3 pixels of each centroid along each axis (`clipLevel.measureClip`). A pixel is taken as
clipped in every read that holds light when its value per read

- is at least half the configured `clipLevel` at the brightest level,
- changes by at most 0.5% between the two brightest levels, and between the frames of each of them,

and when the pixel rose since the dimmest level by at least 20% of its value at the brightest, which leaves
out pixels that do not follow the light. The clip level is the median of these pixels' values per read at the brightest
level, and its spread their robust standard deviation.

## Keywords

| keyword | values |
|---|---|
| `clipLevel` | first and last frame, median clip (ADU above the bias, one read), spread (ADU), clipped pixels, spots with a clipped pixel, reads per coadd |

A clip level that cannot be measured is `nan`. `clipLevel` in pfs_instdata is updated by hand from
the keyword, with the date of the measurement.

## Limits

- Pixels with the lowest clip plateau first: a ramp whose brightest levels clip few pixels gives a median
  that is low. The actor warns below 100 clipped pixels; the spots with a clipped pixel should be a large
  part of the bright spots.
- A read that holds a small part of the exposure clips only at proportionally more light. If it has not
  clipped, the pixel still rises and is left out, unless its values happen to match within 0.5% between the
  two brightest levels and between the frames of each: such a pixel can be 10 to 45% off. In simulated full
  frames these are under 1% of the pixels taken, and the median does not move.
- Longer exposures hold more reads, and k can no longer be told from the value: the actor warns above two
  reads.
