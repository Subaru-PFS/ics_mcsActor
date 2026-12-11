from builtins import object
import numpy as np
import time
import subprocess as sub
import astropy.io.fits as pyfits
import os
import shutil


CANON_SHAPE = (5778, 8960)
"""(rows, columns) of a Canon coadd."""


def _quote(text):
    """text made safe inside a double-quoted keyword value."""
    return text.replace('"', "'").replace('\n', ' ').strip()


def runCanonexp(cmd, args, cwd):
    """Run canonexp and return its stdout.

    canonexp writes its warnings (an image shift, the retries) to stderr and exits non-zero when the
    exposure failed, so success is judged on the exit status alone: each stderr line is reported, as a
    warning when it is one, and a non-zero exit raises.

    Parameters
    ----------
    cmd : `actorcore.Command` or None
    args : `list` of `str`
        Arguments after ``canonexp``.
    cwd : `str`
        Working directory.

    Returns
    -------
    `bytes`
        stdout of canonexp.

    Raises
    ------
    RuntimeError
        canonexp could not be started or exited with a non-zero status.
    """
    try:
        p = sub.Popen(['canonexp'] + list(args), cwd=cwd, stdout=sub.PIPE, stderr=sub.PIPE)
    except OSError as e:
        raise RuntimeError(f'canonexp could not be started: {e}') from e
    output, errors = p.communicate()

    lines = [line.strip() for line in (errors or b'').decode('utf-8', 'replace').splitlines() if line.strip()]
    if cmd is not None:
        for line in lines:
            report = cmd.warn if ('Warning' in line or 'Error' in line) else cmd.inform
            report(f'text="canonexp: {_quote(line)}"')

    if p.returncode != 0:
        detail = lines[-1] if lines else 'no message'
        raise RuntimeError(f'canonexp exited with status {p.returncode}: {_quote(detail)}')

    return output


class Camera(object):
    pass


class mcsCamera(Camera):
    def __init__(self):
        # Should read from config file....
        self.imageSize = (8960, 5778)
        self.biasLevel = 100
        self.readNoise = 5.0
        self.name = 'Canon_50M'
        self.expTime = 0
        self.coaddDir = '/tmp/'

    def _readoutTime(self):
        return 0.5

    def _exposureOverheadTime(self):
        return 0.1

    def sendStatusKeys(self, cmd):
        """ Send our status keys to the given command. """

        cmd.inform('cameraName=%s; readNoise=%0.2f' % (self.name, self.readNoise))

    def initialCamera(self, cmd, configPath):
        """ Initial the MCS camera. """

        cmd.inform('text="Starting camera initialization."')
        p = sub.Popen(['/opt/EDTpdv/initcam', '-f',  configPath],
                      stdout=sub.PIPE, stderr=sub.PIPE)
        output, errors = p.communicate()
        string = errors[23:-1]
        if (string == 'done'):
            cmd.inform('text="Camera initialization message: %s"' % (string))

    def setExposureTime(self, cmd, expTime):
        """ Initial the MCS camera. """
        self.expTime = expTime
        cmd.inform('expTime=%f ms' % (expTime))

    def expose(self, cmd, expTime, expType, filename, doCopy=True):
        """ Generate an 'exposure' image. We don't have an actual camera, so generate some 
        plausible image. 

        Args:
           cmd     - a Command object to report to. Ignored if None.
           expTime - the fake exposure time. 
           expType - ("bias", "dark", "object", "flat", "test")
           filename - the template filename
           doCopy  - if True, copy coadd into filename

        Returns:
           - the image.

        Keys:
           exposureState
        """

        if not expType:
            expType = 'test'
        if cmd:
            cmd.inform('exposureState="exposing"')

        if expType in ('dark', 'bias') and expTime > 0:
            cmd.inform('text="ETYPE: %s"' % (expType))
            t1 = time.time()

            # Command camera to do exposure sequence
            slicename = filename[0:33]+'_'
            cmd.inform('text="slice name: %s"' % (slicename))
            output = runCanonexp(cmd, ['-e', expType, '-f', slicename, '-t', str(expTime), '-c'], self.coaddDir)
            t2 = time.time()

        if expType in ('flat') and expTime > 0:
            cmd.inform('text="ETYPE: %s"' % (expType))
            t1 = time.time()
            slicename = filename[0:33]+'_'
            cmd.inform('text="slice name: %s"' % (slicename))
            cmd.inform('text="open shutter"')
            p = sub.Popen(['shutter', '-o'], bufsize=1, stdout=sub.PIPE, stderr=sub.PIPE)
            output, errors = p.communicate()

            expType = 'flat'
            try:
                cmd.inform('text="taking exposure"')
                output = runCanonexp(cmd, ['-e', expType, '-f', slicename, '-t', str(expTime), '-c'],
                                     self.coaddDir)
            finally:
                # the shutter is closed even when the exposure failed
                p = sub.Popen(['shutter', '-c'], bufsize=1, stdout=sub.PIPE, stderr=sub.PIPE)
                p.communicate()
                cmd.inform('text="shutter closed"')
            t2 = time.time()

        if expType in ('test', 'object') and expTime > 0:
            t1 = time.time()

            # Command camera to do exposure sequence
            slicename = filename[0:33]+'_'
            cmd.inform('text="slice name: %s"' % (slicename))
            
            output = runCanonexp(cmd, ['-e', expType, '-f', '-', '-t', str(expTime), '-c', '--noheader'],
                                 self.coaddDir)
            expected = 2 * CANON_SHAPE[0] * CANON_SHAPE[1]
            if len(output) != expected:
                raise RuntimeError(f'canonexp returned {len(output)} bytes, not the {expected} of a '
                                   f'{CANON_SHAPE[1]}x{CANON_SHAPE[0]} image')

            data = np.frombuffer(output, dtype='<u2').reshape(CANON_SHAPE)
            
            t2 = time.time()

            cmd.inform(f'Path="{self.coaddDir}"')
        if (output == 'Exposure sequence is done'):
            cmd.inform('exposureState="done"')

        if cmd:
            cmd.inform('exposureState="reading"')

        image = data
        t3 = time.time()
        cmd.inform('text="Time for exposure = %f." ' % ((t2-t1)/1.))
        cmd.inform('text="Time for image loading= %f." ' % ((t3-t2)/1.))

        return image
