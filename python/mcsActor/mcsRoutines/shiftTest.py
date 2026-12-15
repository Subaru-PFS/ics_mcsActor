"""Repeated-exposure test for the MCS image shift (INSTRM-2693).

Runs canonexp N times exactly as mcsActor does (co-added, raw pixels on stdout), checks every
image independently of canonexp's own shift detection, and writes an HTML report at the end.
Used by the ``shiftTest`` command of mcsActor and by ``bin/canonShiftTest.py``.

Each exposure is recorded as one line of ``exposures.jsonl`` in the output directory, so an
interrupted run can be resumed and the report rebuilt at any time.

Nothing else may use the camera while this runs.

Independent checks of each image, against a reference image (``--reference``, or the first
clean exposure of the run):

* ``dx``, ``dy``: global offset from phase correlation of 4x4-binned images (4 px resolution).
* ``peak2Sig``: significance of the second correlation peak; a doubled image (some frames of
  the co-add shifted) gives a second peak at the shift.
* ``bandSig``: step in the column profile of the first 64 columns relative to the reference,
  i.e. a band added at the start of each row. The readout has a period-8 column pattern whose
  level, and the scatter of its columns, change from exposure to exposure, so each column is
  compared only with columns of the same phase (column % 8), in units of that phase's scatter.
  Its threshold comes from the same statistic on the other 64-column windows of columns 64-1023
  (``bandNull``), so it needs no warm-up.
* ``rowRatio``: canonexp's own test (std of pixels 0-99 / std of pixels 100-199) applied to every
  16th row of the co-add instead of row 0 of each frame only.
"""

import base64
import datetime
import io
import json
import os
import socket
import subprocess
import time

import numpy as np
import astropy.io.fits as fits

SHAPE = (5778, 8960)          # rows, columns of a Canon co-add
BIN = 4                       # binning for phase correlation
BADRATIO = 6                  # same threshold as canonexp
WARMUP = 20                   # exposures used to set the robust thresholds
NSIGMA = 8                    # robust-threshold width, in units of 1.4826*MAD
MAX_RETRY = 3                 # canonexp's MAX_RETRY


# ---------------------------------------------------------------------------------------------
# Image analysis

def binImage(img, b=BIN):
    h, w = (img.shape[0] // b) * b, (img.shape[1] // b) * b
    return img[:h, :w].reshape(h // b, b, w // b, b).mean(axis=(1, 3), dtype=np.float32)


class Reference:
    """Pre-computed quantities of the reference image."""

    def __init__(self, img):
        self.img = img
        binned = binImage(img)
        self.shape = binned.shape
        wy = np.hanning(binned.shape[0]).astype(np.float32)
        wx = np.hanning(binned.shape[1]).astype(np.float32)
        self.window = np.outer(wy, wx)
        fy = np.fft.fftfreq(binned.shape[0])[:, None]
        fx = np.fft.fftfreq(binned.shape[1])[None, :]
        self.lowpass = np.exp(-(fx**2 + fy**2) / 0.25**2)   # drop the noisiest frequencies
        self.fft = self._fft(binned)
        self.colProfile = columnProfile(img)

    def _fft(self, binned):
        return np.fft.fft2((binned - np.median(binned)) * self.window)


PROFILE_COLUMNS = 1024        # columns in the profile: 0-63 judged, 64-1023 as the baseline
PHASE = 8                     # period of the readout's column pattern


def columnProfile(img):
    # a mean, not a median: medians of integer pixels are quantised, which zeroes the MAD below
    return np.mean(img[::8, :PROFILE_COLUMNS], axis=0, dtype=np.float64)


def bandSignificance(profile, refProfile):
    """Largest deviation in columns 0-63, and the same in each other 64-column window.

    The residual from the reference is normalised phase by phase (column % PHASE): offset and scatter
    of each phase are measured on columns 64 and up, so a change of the period-8 pattern over the
    whole row cancels, and a band confined to the start of the rows does not.

    Returns
    -------
    sig : `float`
        max |z| in columns 0-63.
    null : `list` of `float`
        max |z| in each 64-column window from column 64 on: the distribution sig has without a band.
    """
    resid = profile - refProfile
    z = np.empty_like(resid)
    phase = np.arange(resid.size) % PHASE
    for p in range(PHASE):
        sel = phase == p
        base = resid[sel][64 // PHASE:]
        z[sel] = (resid[sel] - np.median(base)) / (robustSigma(base) + 1e-6)
    null = [float(np.max(np.abs(z[a:a + 64]))) for a in range(64, z.size - 63, 64)]
    return float(np.max(np.abs(z[:64]))), null


def robustSigma(x):
    x = np.asarray(x, dtype=float)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def phaseCorrelation(img, ref):
    """Offset of img relative to ref and the significance of the first two correlation peaks."""
    f = ref._fft(binImage(img))
    cross = f * np.conj(ref.fft)
    cross /= np.abs(cross) + 1e-12
    r = np.fft.fftshift(np.real(np.fft.ifft2(cross * ref.lowpass)))
    cy, cx = r.shape[0] // 2, r.shape[1] // 2
    med, sig = np.median(r), robustSigma(r) + 1e-30

    iy, ix = np.unravel_index(np.argmax(r), r.shape)
    peak1 = (r[iy, ix] - med) / sig

    masked = r.copy()
    masked[max(iy - 3, 0):iy + 4, max(ix - 3, 0):ix + 4] = med
    jy, jx = np.unravel_index(np.argmax(masked), r.shape)
    peak2 = (masked[jy, jx] - med) / sig

    return dict(dx=int(ix - cx) * BIN, dy=int(iy - cy) * BIN, peak1Sig=float(peak1),
                peak2Sig=float(peak2), peak2dx=int(jx - ix) * BIN, peak2dy=int(jy - iy) * BIN)


def analyze(img, ref):
    out = {}
    rows = img[::16, :200].astype(np.float32)
    s2 = np.std(rows[:, 100:200], axis=1)
    ratio = np.std(rows[:, :100], axis=1) / np.maximum(s2, 1e-6)
    out.update(rowRatioP99=float(np.percentile(ratio, 99)), rowRatioMax=float(ratio.max()),
               rowRatioNbad=int(np.sum(ratio > BADRATIO)))
    out['median'] = float(np.median(img[::16, ::16]))

    if ref is not None:
        out['bandSig'], out['bandNull'] = bandSignificance(columnProfile(img), ref.colProfile)
        out['bandVersion'] = 2
        out.update(phaseCorrelation(img, ref))
    return out


# ---------------------------------------------------------------------------------------------
# Flagging (used online to decide what to save, and again in the report over the whole run)

SOFT_METRICS = ('peak2Sig', 'bandSig', 'rowRatioP99')


def thresholds(records):
    """Robust upper limits of the soft metrics from the first WARMUP clean exposures."""
    clean = [r for r in records if r.get('rc') == 0 and r.get('attempts') == 1 and 'dx' in r
             and not r.get('isReference')][:WARMUP]
    if len(clean) < WARMUP:
        return None
    lim = {}
    for m in SOFT_METRICS:
        v = np.array([r[m] for r in clean if not (m == 'bandSig' and r.get('bandVersion'))])
        if len(v) >= WARMUP:     # bandSig of the first version (logs written before bandVersion 2)
            lim[m] = robustLimit(v)
    # bandSig (version 2): from the windows of columns 64-1023, which have no band to find
    null = [w for r in records if r.get('rc') == 0 and r.get('attempts') == 1 and 'bandNull' in r
            and not r.get('isReference') for w in r['bandNull']][:WARMUP * 15]
    if len(null) >= 45:
        lim['bandSig2'] = robustLimit(np.array(null))
    return lim


def robustLimit(v):
    return float(np.median(v) + NSIGMA * max(robustSigma(v), 1e-3 * abs(np.median(v)), 1e-6))


def reasons(rec, lim):
    """Why this exposure is suspicious; empty if it is not."""
    why = []
    if rec.get('rc') != 0:
        why.append('canonexp failed')
    if rec.get('nShift', 0):
        why.append(f"canonexp shift x{rec['nShift']}")
    if rec.get('nTimeout', 0):
        why.append(f"timeout x{rec['nTimeout']}")
    if rec.get('badSize'):
        why.append('wrong image size')
    if 'dx' in rec and max(abs(rec['dx']), abs(rec['dy'])) >= BIN:
        why.append(f"offset ({rec['dx']},{rec['dy']}) px")
    if lim and not rec.get('isReference'):   # the reference correlates perfectly with itself
        for m in SOFT_METRICS:
            key = 'bandSig2' if m == 'bandSig' and rec.get('bandVersion') == 2 else m
            if m in rec and key in lim and rec[m] > lim[key]:
                why.append(f'{m}={rec[m]:.1f}>{lim[key]:.1f}')
    return why


# ---------------------------------------------------------------------------------------------
# Acquisition

def utcNow():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def parseStderr(text):
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    return dict(stderr=lines,
                nShift=sum('image shift detected' in ln for ln in lines),
                nTimeout=sum('timed out' in ln for ln in lines),
                nFailedAttempts=sum('sequence attempt' in ln for ln in lines))


def expose(canonexp, etype, exptime, cwd):
    """One co-added exposure from canonexp; returns its record and the image (None if it failed)."""
    cmd = [canonexp, '-e', etype, '-f', '-', '-t', str(exptime), '-c', '--noheader']
    t0 = time.time()
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd=cwd)
    rec = dict(time=utcNow(),
               duration=round(time.time() - t0, 3), rc=p.returncode)
    rec.update(parseStderr(p.stderr.decode('utf-8', 'replace')))
    rec['attempts'] = rec['nFailedAttempts'] + 1 if p.returncode == 0 else MAX_RETRY

    img = None
    if p.returncode == 0:
        if len(p.stdout) != 2 * SHAPE[0] * SHAPE[1]:
            rec['badSize'] = len(p.stdout)
        else:
            img = np.frombuffer(p.stdout, dtype='<u2').reshape(SHAPE)
    return rec, img


def saveFits(path, img, rec):
    hdu = fits.PrimaryHDU(img)
    for k in ('index', 'time', 'rc', 'attempts', 'nShift', 'dx', 'dy'):
        if k in rec:
            hdu.header[k.upper()[:8]] = rec[k]
    hdu.writeto(path, overwrite=True)


def loadRecords(outdir):
    path = os.path.join(outdir, 'exposures.jsonl')
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return [json.loads(ln) for ln in f if ln.strip()]


MAX_EXPTIME = 12000           # ms, canonexp's limit


def run(outdir, n=1000, exptime=4800, etype='object', interval=0, canonexp='canonexp', config=None,
        initcam=False, reference=None, maxSaved=100, resume=False, maxCutouts=20, log=print,
        warn=None, stop=None):
    """Take the exposures, then write the report.

    Parameters
    ----------
    outdir : `str`
        Directory for the log, the saved images and the report.
    n : `int`
        Number of exposures.
    exptime : `int`
        Exposure time [ms], at most MAX_EXPTIME.
    etype : `str`
        canonexp exposure type.
    interval : `float`
        Pause between exposures [s].
    canonexp : `str`
        canonexp executable.
    config : `str`
        Camera config: its CL_CFG_NORM is reported, and initcam loads it.
    initcam : `bool`
        Run initcam with config before starting.
    reference : `str`
        Reference FITS; default: the first clean exposure of the run.
    maxSaved : `int`
        Most flagged images to save.
    resume : `bool`
        Continue the run in outdir.
    maxCutouts : `int`
        Cutouts shown in the report.
    log, warn : callable
        Called with one line of progress; warn for a flagged exposure (default: log).
    stop : `threading.Event`
        Set to stop after the current exposure; the report is still written.

    Returns
    -------
    `dict`
        The report's summary, as `report` returns it.
    """
    warn = warn or log
    if exptime > MAX_EXPTIME:
        raise ValueError(f'exposure time {exptime} ms exceeds canonexp\'s limit of {MAX_EXPTIME} ms')
    if initcam and not config:
        raise ValueError('initcam needs a camera config')
    os.makedirs(os.path.join(outdir, 'saved'), exist_ok=True)
    records = loadRecords(outdir) if resume else []
    if not resume and os.path.exists(os.path.join(outdir, 'exposures.jsonl')):
        raise RuntimeError(f'{outdir} already has a run: resume it or use another directory')

    meta = dict(start=utcNow(),
                host=socket.gethostname(), n=n, exptime=exptime, etype=etype,
                interval=interval, canonexp=canonexp, config=config,
                reference=reference, configLine=configLine(config),
                versions=canonexpVersions(canonexp))
    metaPath = os.path.join(outdir, 'meta.json')
    if not (resume and os.path.exists(metaPath)):
        with open(metaPath, 'w') as f:
            json.dump(meta, f, indent=1)

    if initcam:
        log(f'initcam -f {config}')
        p = subprocess.run(['/opt/EDTpdv/initcam', '-f', config], stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT)
        if p.returncode != 0:
            raise RuntimeError(f'initcam failed: {p.stdout.decode("utf-8", "replace").strip()}')

    ref = None
    refPath = reference or os.path.join(outdir, 'reference.fits')
    if os.path.exists(refPath):
        ref = Reference(fits.getdata(refPath).astype(np.uint16))

    nSaved = len([r for r in records if r.get('saved')])
    lim = thresholds(records)

    with open(os.path.join(outdir, 'exposures.jsonl'), 'a') as logFile:
        for i in range(len(records), n):
            if stop is not None and stop.is_set():
                log(f'stopped after {i} exposures')
                break
            rec, img = expose(canonexp, etype, exptime, outdir)
            rec['index'] = i
            if img is not None:
                if ref is None and rec['attempts'] == 1:
                    saveFits(refPath, img, rec)
                    ref = Reference(img)
                    rec['isReference'] = True
                rec.update(analyze(img, ref))

            records.append(rec)
            if lim is None:
                lim = thresholds(records)
            why = reasons(rec, lim)
            if why and img is not None and nSaved < maxSaved:
                rec['saved'] = os.path.join('saved', f'exp{i:05d}.fits')
                saveFits(os.path.join(outdir, rec['saved']), img, rec)
                nSaved += 1
            logFile.write(json.dumps(rec) + '\n')
            logFile.flush()

            (warn if why else log)(f"{i + 1}/{n} rc={rec['rc']} att={rec['attempts']} "
                                   f"dx={rec.get('dx', '-')} dy={rec.get('dy', '-')} "
                                   f"{'; '.join(why) if why else 'ok'}")
            if interval > 0:
                if stop is not None:
                    stop.wait(interval)
                else:
                    time.sleep(interval)

    return report(outdir, maxCutouts=maxCutouts, log=log)


def configLine(path):
    if not path:
        return 'unknown'
    try:
        with open(path) as f:
            for ln in f:
                if ln.strip().startswith('CL_CFG_NORM'):
                    return ln.strip()
    except OSError:
        pass
    return 'unknown'


def canonexpVersions(canonexp):
    try:
        p = subprocess.run([canonexp, '-V'], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           timeout=10)
        return p.stdout.decode('utf-8', 'replace').strip()
    except (OSError, subprocess.SubprocessError) as e:
        return f'unavailable: {e}'


# ---------------------------------------------------------------------------------------------
# Report

def upperLimit(k, n, cl=0.95):
    """Upper limit on a rate from k events in n trials (exact for k=0, Wilson otherwise)."""
    if n == 0:
        return float('nan')
    if k == 0:
        return 1 - (1 - cl) ** (1 / n)
    z = 1.96
    p = k / n
    return (p + z * z / (2 * n) + z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / (1 + z * z / n)


def pngTag(fig):
    import matplotlib.pyplot as plt
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=90, bbox_inches='tight')
    plt.close(fig)
    return f'<img src="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}">'


def plots(records, lim):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    idx = np.array([r['index'] for r in records])
    bad = np.array([bool(reasons(r, lim)) for r in records])

    def series(key):
        return np.array([np.nan if r.get('isReference') and key in SOFT_METRICS else r.get(key, np.nan)
                         for r in records], dtype=float)

    fig, axes = plt.subplots(5, 1, figsize=(11, 13), sharex=True)
    ax = axes[0]
    ax.plot(idx, series('dx'), '.', ms=3, label='dx')
    ax.plot(idx, series('dy'), '.', ms=3, label='dy')
    ax.axhspan(-BIN + 0.5, BIN - 0.5, color='0.9', zorder=0)
    ax.set_ylabel('offset [px]')
    ax.legend(loc='upper right')
    lim = lim or {}
    for a, key, thr in ((axes[1], 'peak2Sig', lim.get('peak2Sig')),
                        (axes[2], 'bandSig', lim.get('bandSig')),
                        (axes[3], 'rowRatioP99', lim.get('rowRatioP99'))):
        a.plot(idx, series(key), '.', ms=3, color='C0')
        a.plot(idx[bad], series(key)[bad], 'o', mfc='none', color='C3', ms=6)
        if thr:
            a.axhline(thr, color='C3', ls='--', lw=1)
        if key == 'bandSig' and 'bandSig2' in lim:
            v2 = np.array([r.get('bandVersion') == 2 for r in records])
            a.plot(idx[v2], series(key)[v2], 's', ms=5, color='C2', label='version 2')
            a.axhline(lim['bandSig2'], color='C2', ls=':', lw=1)
            a.legend(loc='upper right')
        a.set_ylabel(key)
        if key != 'rowRatioP99':
            a.set_yscale('log')
    ax = axes[4]
    att = series('attempts')
    ax.plot(idx, series('duration'), '.', ms=3, color='C0')
    retried = att > 1
    ax.plot(idx[retried], series('duration')[retried], 'o', mfc='none', color='C3', ms=6,
            label='retried / failed')
    ax.set_ylabel('canonexp time [s]')
    ax.set_xlabel('exposure index')
    ax.legend(loc='upper right')
    fig.suptitle('Per-exposure metrics (red circles: flagged; dashed: threshold)')
    return pngTag(fig)


def cutouts(outdir, rec, ref):
    """Left edge and centre of a saved exposure, and its difference from the reference."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    img = fits.getdata(os.path.join(outdir, rec['saved'])).astype(np.float32)
    cy, cx = SHAPE[0] // 2, SHAPE[1] // 2
    panels = [('left edge', img[:300, :300]), ('centre', img[cy - 150:cy + 150, cx - 150:cx + 150])]
    if ref is not None:
        d = img - ref.img.astype(np.float32)
        panels += [('left edge - ref', d[:300, :300]),
                   ('centre - ref', d[cy - 150:cy + 150, cx - 150:cx + 150])]
    fig, axes = plt.subplots(1, len(panels), figsize=(3.2 * len(panels), 3.2))
    for a, (title, p) in zip(np.atleast_1d(axes), panels):
        lo, hi = np.percentile(p, [1, 99.5])
        a.imshow(p, origin='lower', cmap='gray', vmin=lo, vmax=hi, interpolation='nearest')
        a.set_title(title, fontsize=9)
        a.set_xticks([])
        a.set_yticks([])
    return pngTag(fig)


def esc(s):
    return str(s).replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')


def recomputeSaved(outdir, records, meta, log=print):
    """Re-analyse the saved images with the current code; the old log is kept as exposures.v1.jsonl."""
    refPath = meta.get('reference') or os.path.join(outdir, 'reference.fits')
    ref = Reference(fits.getdata(refPath).astype(np.uint16))
    path = os.path.join(outdir, 'exposures.jsonl')
    backup = os.path.join(outdir, 'exposures.v1.jsonl')
    if not os.path.exists(backup):
        os.rename(path, backup)
    n = 0
    for r in records:
        if r.get('saved'):
            img = fits.getdata(os.path.join(outdir, r['saved'])).astype(np.uint16)
            if 'v1' not in r:
                r['v1'] = {k: r[k] for k in SOFT_METRICS + ('dx', 'dy') if k in r}
            r.update(analyze(img, ref))
            r['recomputed'] = True
            n += 1
    with open(path, 'w') as f:
        for r in records:
            f.write(json.dumps(r) + '\n')
    log(f'recomputed {n} saved images; previous log in {backup}')


def report(outdir, recompute=False, maxCutouts=20, log=print):
    """Write outdir/report.html from the recorded exposures.

    Parameters
    ----------
    outdir : `str`
        Directory of the run.
    recompute : `bool`
        Re-analyse the saved images with the current code first.
    maxCutouts : `int`
        Cutouts shown in the report.
    log : callable
        Called with one line of progress.

    Returns
    -------
    `dict`
        verdict ('PASS' or 'FAIL'), n (exposures), nFlagged, path (of the report).
    """
    records = loadRecords(outdir)
    metaPath = os.path.join(outdir, 'meta.json')
    meta = json.load(open(metaPath)) if os.path.exists(metaPath) else {}
    if not records:
        raise RuntimeError(f'no exposures recorded in {outdir}')
    if recompute:
        recomputeSaved(outdir, records, meta, log=log)

    lim = thresholds(records)
    n = len(records)
    ok = [r for r in records if r['rc'] == 0 and not r.get('badSize')]
    failed = [r for r in records if r['rc'] != 0 or r.get('badSize')]
    retried = [r for r in records if r['attempts'] > 1]
    shiftExp = [r for r in records if r.get('nShift', 0)]
    timeoutExp = [r for r in records if r.get('nTimeout', 0)]
    independent = [r for r in ok if any(not w.startswith(('canonexp', 'timeout')) for w in reasons(r, lim))]
    missed = [r for r in independent if r['attempts'] == 1]
    anyEvent = {r['index'] for r in shiftExp + timeoutExp + failed + independent}

    verdict = 'PASS' if not anyEvent else 'FAIL'
    color = '#1a7f37' if verdict == 'PASS' else '#cf222e'
    k = len({r['index'] for r in shiftExp + independent})

    ref = None
    refPath = meta.get('reference') or os.path.join(outdir, 'reference.fits')
    if os.path.exists(refPath):
        ref = Reference(fits.getdata(refPath).astype(np.uint16))

    rows = [
        ('Exposures requested / done', f"{meta.get('n', '?')} / {n}"),
        ('canonexp succeeded', len(ok)),
        ('canonexp failed (after retries) or wrong size', len(failed)),
        ('Exposures with a retry', len(retried)),
        ('Exposures where canonexp detected a shift (frames)',
         f"{len(shiftExp)} ({sum(r['nShift'] for r in shiftExp)})"),
        ('Exposures with a timeout', len(timeoutExp)),
        ('Saved images flagged by the independent checks', len(independent)),
        ('&nbsp;&nbsp;of which canonexp reported nothing', len(missed)),
        ('Shift rate per exposure (95% upper limit)',
         f'{k}/{n} = {k / n:.2%} (&lt; {upperLimit(k, n):.2%})'),
    ]
    durations = [r['duration'] for r in ok]
    if durations:
        rows.append(('canonexp time, median / max [s]',
                     f'{np.median(durations):.2f} / {np.max(durations):.2f}'))

    html = [f"""<!DOCTYPE html><html><head><meta charset="utf-8">
<title>MCS image shift test {esc(meta.get('start', ''))}</title>
<style>body{{font-family:sans-serif;max-width:1100px;margin:2em auto;color:#222}}
table{{border-collapse:collapse;margin:1em 0}}td,th{{border:1px solid #ccc;padding:3px 8px;
font-size:13px;vertical-align:top}}th{{background:#f4f4f4}}pre{{font-size:12px;white-space:pre-wrap}}
.v{{font-size:28px;font-weight:bold;color:{color}}}</style></head><body>
<h1>MCS image shift test (INSTRM-2693)</h1>
<p class="v">{verdict}</p>
<p>{esc(meta.get('host', ''))}, started {esc(meta.get('start', ''))}, last exposure
{esc(records[-1]['time'])}. {esc(meta.get('etype', ''))} exposures of {esc(meta.get('exptime', ''))} ms,
{esc(meta.get('interval', 0))} s apart. Config: <code>{esc(meta.get('configLine', ''))}</code>.</p>
<table>{''.join(f'<tr><td>{a}</td><td>{b}</td></tr>' for a, b in rows)}</table>
<p>PASS means: no failure, retry, timeout or shift reported by canonexp, and no image flagged by the
independent checks. Offsets are measured by phase correlation of {BIN}x{BIN}-binned images against
{'<code>' + esc(refPath) + '</code>' if ref is not None else 'no reference'}, so offsets below {BIN} px
are not resolved. Soft thresholds are median + {NSIGMA}&sigma; (robust) of the first {WARMUP} clean
exposures{': ' + ', '.join(f'{m} &gt; {v:.1f}' for m, v in lim.items()) if lim else ' (too few exposures: soft checks off)'}.
</p>"""]

    nre = sum(1 for r in records if r.get('recomputed'))
    if nre:
        html.append(f'<p>{nre} saved images were re-analysed with the current code (previous values in '
                    f'<code>exposures.v1.jsonl</code>); their bandSig (version 2, green squares) is judged '
                    f'against the threshold from the other column windows of those images (dotted). The '
                    f'other exposures were not saved, so they keep the first-version bandSig and its '
                    f'threshold from the warm-up (dashed).</p>')
    html.append('<h2>Per-exposure metrics</h2>' + plots(records, lim))

    events = [r for r in records if reasons(r, lim)]
    html.append(f'<h2>Flagged exposures ({len(events)})</h2>')
    if events:
        html.append('<table><tr><th>#</th><th>time (UTC)</th><th>rc</th><th>attempts</th>'
                    '<th>dx, dy</th><th>peak2 (at)</th><th>reasons</th><th>canonexp stderr</th>'
                    '<th>saved</th></tr>')
        for r in events:
            p2 = (f"{r['peak2Sig']:.1f} ({r['peak2dx']},{r['peak2dy']})" if 'peak2Sig' in r else '-')
            html.append(
                f"<tr><td>{r['index']}</td><td>{esc(r['time'])}</td><td>{r['rc']}</td>"
                f"<td>{r['attempts']}</td><td>{r.get('dx', '-')}, {r.get('dy', '-')}</td><td>{p2}</td>"
                f"<td>{esc('; '.join(reasons(r, lim)))}</td>"
                f"<td><pre>{esc(chr(10).join(r['stderr']))}</pre></td><td>{esc(r.get('saved', ''))}</td></tr>")
        html.append('</table>')

        shown = [r for r in events if r.get('saved')][:maxCutouts]
        if shown:
            html.append(f'<h2>Cutouts of saved flagged images (first {len(shown)})</h2>')
            for r in shown:
                html.append(f"<h3>#{r['index']} &mdash; {esc('; '.join(reasons(r, lim)))}</h3>"
                            + cutouts(outdir, r, ref))
    else:
        html.append('<p>None.</p>')

    html.append(f"<h2>canonexp</h2><pre>{esc(meta.get('versions', ''))}</pre></body></html>")
    out = os.path.join(outdir, 'report.html')
    with open(out, 'w') as f:
        f.write('\n'.join(html))
    log(f'{verdict}: {len(anyEvent)} of {n} exposures flagged; report in {out}')
    return dict(verdict=verdict, n=n, nFlagged=len(anyEvent), path=out)
