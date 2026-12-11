"""How mcsCamera judges a canonexp run: on its exit status, not on whether it wrote to stderr (INSTRM-2693)."""
import numpy as np
import pytest

import mcsActor.mcsCamera as mcsCamera

NBYTES = 2 * mcsCamera.CANON_SHAPE[0] * mcsCamera.CANON_SHAPE[1]


class Cmd:
    def __init__(self):
        self.informs, self.warns = [], []

    def inform(self, text):
        self.informs.append(text)

    def warn(self, text):
        self.warns.append(text)


def fakePopen(monkeypatch, *, returncode=0, stdout=b'', stderr=b''):
    """Replace subprocess.Popen in mcsCamera; return the list of the commands it was given."""
    calls = []

    class Popen:
        def __init__(self, args, **kwargs):
            calls.append(list(args))
            self.returncode = returncode if args[0] == 'canonexp' else 0

        def communicate(self):
            return (stdout, stderr) if calls[-1][0] == 'canonexp' else (b'', b'')

    monkeypatch.setattr(mcsCamera.sub, 'Popen', Popen)
    return calls


def testObjectImage(monkeypatch):
    """A clean run gives the image and no warning."""
    image = np.arange(NBYTES // 2, dtype='<u2')
    fakePopen(monkeypatch, stdout=image.tobytes())
    cmd = Cmd()
    data = mcsCamera.mcsCamera().expose(cmd, 4800.0, 'object', '/tmp/scratchFile')
    assert data.shape == mcsCamera.CANON_SHAPE
    assert data.reshape(-1)[12345] == 12345
    assert cmd.warns == []


def testRetriedExposureSucceeds(monkeypatch):
    """A shift that canonexp retried is reported as a warning, and the image is kept."""
    stderr = (b'Warning: (canonexp.c:acquireSequence:390) image shift detected in frame 3.\n'
              b'Warning: (canonexp.c:main:637) sequence attempt 1/3 failed (image shift).\n')
    fakePopen(monkeypatch, stdout=bytes(NBYTES), stderr=stderr)
    cmd = Cmd()
    data = mcsCamera.mcsCamera().expose(cmd, 4800.0, 'object', '/tmp/scratchFile')
    assert data.shape == mcsCamera.CANON_SHAPE
    assert len(cmd.warns) == 2 and 'image shift detected in frame 3' in cmd.warns[0]
    assert not any('failed with error' in w for w in cmd.warns)


@pytest.mark.parametrize('returncode, stderr, message', [
    (1, b'Error: (canonexp.c:main:650) acquisition failed after 3 attempts.\n', 'acquisition failed after 3'),
    (1, b'Error: (canonexp.c:main:520) exposure time 15000 ms exceeds the limit of 12000 ms.\n', 'exceeds the limit'),
    (1, b'', 'no message'),
])
def testFailedExposureRaises(monkeypatch, returncode, stderr, message):
    """A non-zero exit raises with canonexp's last message, instead of failing on an empty image."""
    fakePopen(monkeypatch, returncode=returncode, stderr=stderr)
    with pytest.raises(RuntimeError, match=message):
        mcsCamera.mcsCamera().expose(Cmd(), 4800.0, 'object', '/tmp/scratchFile')


def testShortImageRaises(monkeypatch):
    """A clean exit with a truncated image raises."""
    fakePopen(monkeypatch, stdout=bytes(1000))
    with pytest.raises(RuntimeError, match='returned 1000 bytes'):
        mcsCamera.mcsCamera().expose(Cmd(), 4800.0, 'object', '/tmp/scratchFile')


def testCanonexpMissingRaises(monkeypatch):
    def Popen(*args, **kwargs):
        raise FileNotFoundError('canonexp')

    monkeypatch.setattr(mcsCamera.sub, 'Popen', Popen)
    with pytest.raises(RuntimeError, match='could not be started'):
        mcsCamera.mcsCamera().expose(Cmd(), 4800.0, 'object', '/tmp/scratchFile')


def testFlatClosesShutterOnFailure(monkeypatch):
    """A failed flat still closes the shutter."""
    calls = fakePopen(monkeypatch, returncode=1, stderr=b'Error: acquisition failed after 3 attempts.\n')
    with pytest.raises(RuntimeError):
        mcsCamera.mcsCamera().expose(Cmd(), 4800.0, 'flat', '/tmp/scratchFile_something_long_enough_x')
    assert calls[0] == ['shutter', '-o'] and calls[-1] == ['shutter', '-c']
