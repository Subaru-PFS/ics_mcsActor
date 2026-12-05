# Spot measurement

How the mcsActor finds and measures the spots of a Canon frame (`python/mcsActor/mcsRoutines/spotMeasurement.py`,
on the windowed centroid of `python/mcsActor/windowedCentroid`), and what the columns of `mcs_data` then mean.
Frames measured this way have `mcs_exposure.measurement_algorithm` = `'windowedBckSub'` (quotes included, as
the actor writes it). The bench camera (`rmod_71m`) is measured on the frame as it is, with thresholds from
`findSigma` and `centSigma` computed when there are none (actor start, `resetThreshold`), on the first frame
of a visit and after a change of exposure time, and is labelled `'windowed'`. Frames labelled `'windowed'`
were measured on the frame as it is: their `bgvalue` is one value per frame and their moments include the
background.

## Steps

All steps work on an int32 copy of the frame; the frame written to the PFSC file is the raw one.

1. **Smooth background.** The median of every block of about 256 pixels a side (every fourth row of the
   block) is interpolated bilinearly between block centres, and extrapolated linearly beyond the outer ones.
   Its deviation from the median of all blocks, rounded to an ADU, is subtracted. A frame whose blocks are all
   within half an ADU of their median is left as it is. This removes ramps and broad scattered light.
2. **Column levels.** The median of every column of what is left is subtracted, rounded to an ADU: the level
   of each column and the pattern of every eighth column.
3. **Noise and threshold.** The noise is the root mean square, over the columns, of the median minus the
   15.87th percentile of each column, after step 1. Light only raises pixels, so the lower half of a column
   holds its noise alone; structure the smooth background does not follow (front-lit hardware, a blob of
   light about one block wide) raises it. Spots are regions of 4-connected pixels above `findSigmaBckSub` times
   the noise, 1 ADU at least, of `nmin` pixels at least, searched on every frame; a region whose centre is
   within 3 `boxFind` (42 pixels) of an edge of the frame is dropped.
4. **Centroid.** The windowed centroid (`fwhmx`, `fwhmy`, `boxCent`, `maxIt`) from the centre of each region,
   iterated until both axes move by less than 1e-4 pixel. Of spots closer than `boxFind` + 1 pixels, the one
   with the highest peak is kept.
5. **Flux.** The sum of the pixels whose centre lies within `aperture` pixels of the centroid, after steps 1
   and 2, and its statistical error.

The parameters are the `centroidParams` of pfs_instdata `config/actors/mcs.yaml`: `findSigmaBckSub` 20,
`aperture` 10. `findSigma` is the bench camera's alone.

## The columns of mcs_data

| column | `'windowedBckSub'` |
|---|---|
| `mcs_center_x_pix`, `mcs_center_y_pix` | windowed centroid on the background-subtracted frame |
| `mcs_second_moment_*_pix` | second moments of the region's pixels, weighted by their values after steps 1 and 2 |
| `peakvalue` | highest raw pixel within 3 pixels of the centroid along each axis, ADU |
| `bgvalue` | background subtracted at the centroid: the level of its column plus the deviation of the smooth background, ADU |
| `flux` | sum within `aperture` pixels of the centroid, above the background, ADU; empty when a pixel centred within the square bounding the aperture is off the frame |
| `fluxerr` | noise of an area of pi `aperture`^2 pixels and photon noise of the flux (gain 2.24 e-/ADU), in quadrature, ADU; a saturated spot adds a term for its saturated pixels (`docs/saturation.md`) |
| `flags` | `MCSSpotFlags` bits from the saturated pixels near the spot (`docs/saturation.md`) |

## Known limits

- A blob of light about one block wide is followed only roughly by the bilinear mesh; what is left raises
  the noise, and the threshold with it, over the whole frame. So do a few columns lit over about half to
  most of their rows, since the noise is a root mean square over the columns.
- Block medians of integer pixels can step by one ADU between blocks; the smooth background then takes
  off a deviation of one ADU, which the column levels absorb.
- The column levels include the light of the spots in each column, 0.2 to 0.3 ADU on average and up to 3 ADU
  on a frame of 2,400 fibres, so the fluxes are low by about 0.15 %, about one `fluxerr`, by an amount that
  changes with the positions of the other spots in the same columns.
- The background is subtracted in whole ADU; the rounding left in an aperture of 10 pixels has a standard
  deviation of about 75 ADU over the frame, and is not in `fluxerr`.
- The windowed centroid stops after `maxIt` iterations, and its window stays where the region put it; a spot
  that needs more iterations is measured where it stopped, and nothing flags it.
- `centSigma` sets the `centThresh` the actor reports, but the detection uses `findThresh` alone.
