#!/usr/bin/env python
"""Repeated-exposure test for the MCS image shift (INSTRM-2693), from the command line.

The same test as the mcsActor command ``shiftTest``; see mcsActor.mcsRoutines.shiftTest for the checks::

    canonShiftTest.py run --n 1000 --exptime 4800 --initcam --outdir ~/shiftTest
    canonShiftTest.py report --outdir ~/shiftTest

Nothing else may use the camera while this runs: stop mcsActor's exposures, or use the actor
command instead. Ctrl-C stops after the current exposure and still writes the report.
"""

import argparse
import os
import signal
import sys
import threading

# the mcsActor beside this script (its checkout or product) comes first, even if another is set up
_python = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'python')
if os.path.isdir(os.path.join(_python, 'mcsActor')):
    sys.path.insert(0, _python)
from mcsActor.mcsRoutines import shiftTest  # noqa: E402


def main():
    # the camera config is the one mcsActor uses: $ICS_MCSACTOR_DIR/etc, else the etc beside this script
    productDir = os.environ.get('ICS_MCSACTOR_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    defaultConfig = os.path.join(productDir, 'etc', 'canon-8960x5778.cfg')
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)

    pr = sub.add_parser('run', help='take the exposures, then write the report')
    pr.add_argument('--n', type=int, default=1000, help='number of exposures')
    pr.add_argument('--exptime', type=int, default=4800,
                    help=f'exposure time [ms], at most {shiftTest.MAX_EXPTIME}')
    pr.add_argument('--etype', default='object', choices=['object', 'test', 'flat', 'dark', 'bias'])
    pr.add_argument('--interval', type=float, default=0, help='pause between exposures [s]')
    pr.add_argument('--canonexp', default='canonexp', help='canonexp executable')
    pr.add_argument('--config', default=defaultConfig, help='camera config, reported and used by --initcam')
    pr.add_argument('--initcam', action='store_true', help='run initcam with --config before starting')
    pr.add_argument('--reference', help='reference FITS (default: first clean exposure of the run)')
    pr.add_argument('--max-saved', type=int, default=100, help='maximum number of flagged images to save')
    pr.add_argument('--resume', action='store_true', help='continue the run in --outdir')

    pp = sub.add_parser('report', help='(re)write the report from the recorded exposures')
    pp.add_argument('--recompute', action='store_true',
                    help='re-analyse the saved images with the current code before reporting')

    for p in (pr, pp):
        p.add_argument('--outdir', required=True, help='directory for the log, images and report')
        p.add_argument('--max-cutouts', type=int, default=20, help='cutouts shown in the report')

    args = parser.parse_args()

    def log(line):
        print(line, flush=True)

    try:
        if args.command == 'run':
            stop = threading.Event()
            signal.signal(signal.SIGINT, lambda *a: stop.set())
            shiftTest.run(args.outdir, n=args.n, exptime=args.exptime, etype=args.etype,
                          interval=args.interval, canonexp=args.canonexp, config=args.config,
                          initcam=args.initcam, reference=args.reference, maxSaved=args.max_saved,
                          resume=args.resume, maxCutouts=args.max_cutouts, log=log, stop=stop)
        else:
            shiftTest.report(args.outdir, recompute=args.recompute, maxCutouts=args.max_cutouts, log=log)
    except (ValueError, RuntimeError) as e:
        sys.exit(str(e))


if __name__ == '__main__':
    main()
