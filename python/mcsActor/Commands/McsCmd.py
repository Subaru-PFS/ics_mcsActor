#!/usr/bin/env python

import cv2
import logging
import numpy as np
import pandas as pd
import time
import datetime
import io
import pathlib
import queue
import threading
import sep

import os
import astropy.io.fits as pyfits
import astropy
import fitsio

import opscore.protocols.keys as keys
import opscore.protocols.types as types

from pfs.utils.database import opdb

from ics.utils import versions
from ics.utils.fits import mhs as fitsUtils
from ics.utils.fits import timecards

from opscore.utility.qstr import qstr

import pfs.utils.coordinates.transform as transformUtils
import pfs.utils.coordinates.MakeWCSCards as pfsWcs

from sqlalchemy import text as sqlText

from ics.cobraCharmer.cobraCoach import calculation
from ics.cobraCharmer import homeReference as homeRef

import mcsActor.mcsRoutines.mcsRoutines as mcsTools
import mcsActor.mcsRoutines.fiducials as fiducials
import mcsActor.mcsRoutines.dbRoutinesMCS as dbTools
import mcsActor.mcsRoutines.spotMeasurement as spotMeasurement
import mcsActor.mcsRoutines.saturation as saturation
import mcsActor.mcsRoutines.clipLevel as clipLevel
from pfs.utils.datamodel.mcs import MCSSpotFlags
import multiprocessing

from pfs.utils import butler

# actorConfig['homeReference'] overrides these; the identification of a home reference takes IDENTIFY_KEYS and
# its checks CHECK_KEYS from it, their defaults being those of ics.cobraCharmer.homeReference
HOME_REFERENCE_DEFAULTS = dict(parkedRadius=0.3)
IDENTIFY_KEYS = ('matchRadius', 'maxResidual', 'maxParkedOffset')
CHECK_KEYS = ('minMatchedShare', 'maxClipped', 'maxRmsUm')

class McsCmd(object):
    frameWaitTime = 30.0
    """Longest wait (s) for a frame to be on disk and readable, as it may still be being written."""


    def __init__(self, actor):
        # This lets us access the rest of the actor.
        self.actor = actor
        self.expTime = 1000
        self.prevExpTime = 1000
        self.newTable = None
        self._db = None

        self.centParms = self.actor.actorConfig['centroidParams']
        self.dbOverride = None
        self.findThresh = None
        self.centThresh = None
        self.cMethod = 'win'
        self.fMethod = 'target'

        # Written to mcs_exposure as the version_* keywords report them: git describe of a live
        # checkout, EUPS version otherwise; NULL when they cannot be read.
        try:
            self.softwareVersions = dict(version_actor=self.actor.versionString(self.actor.bcast),
                                         version_instdata=versions.version('pfs_instdata'),
                                         version_pfs_utils=versions.version('pfs_utils'))
        except Exception:
            logging.getLogger('mcscmd').exception('failed to read the software versions')
            self.softwareVersions = dict(version_actor=None, version_instdata=None, version_pfs_utils=None)

        # self.setCentroidParams(None)
        self.adjacentCobras = None
        self.geometrySet = False
        self.geomFile = None

        # frame of self.mmCentroids, None unless they come from a frame identified without error
        self.lastFrameId = None
        self.homeReferenceFrameId = None

        self.fids = None
        self.fidsGood = None
        self.fidsOuterRing = None
        self.prevPos = None
        self.spotFlags = None
        self.spotSaturated = None
        self.saturated = saturation.Saturation(None, 'not measured yet')
        self.centThresh = None

        
        logging.basicConfig(format="%(asctime)s.%(msecs)03d %(levelno)s %(name)-10s %(message)s",
                            datefmt="%Y-%m-%dT%H:%M:%S")
        self.logger = logging.getLogger('mcscmd')
        self.logger.setLevel(logging.INFO)
        self.butler = butler.Butler()

        # Declare the commands we implement. When the actor is started
        # these are registered with the parser, which will call the
        # associated methods when matched. The callbacks will be
        # passed a single argument, the parsed and typed command.
        #
        self.vocab = [
            ('ping', '', self.ping),
            ('status', '', self.status),
            ('expose', '@(bias|test) [<frameId>]', self.expose),
            ('expose', '@(dark|flat) <expTime> [<frameId>]', self.expose),
            ('expose',
                'object <expTime> [<frameId>] [@noCentroid] [@doCentroid] [@doFibreID] '
                '[@newField] [<rerunFrameId>]', self.expose),
            ('biaControl', '@(on|off)', self.biaControl),
            ('runCentroid', '[@newTable]', self.runCentroid),
            #('runFibreID', '[@newTable]', self.runFibreID),
            ('reconnect', '', self.reconnect),
            ('resetThreshold', '', self.resetThreshold),
            ('setCentroidParams', '[<fwhmx>] [<fwhmy>] [<boxFind>] [<boxCent>] [<nmin>] [<maxIt>] [<centSigma>] [<findSigma>]',
             self.setCentroidParams),
            ('setApertureParams', '[<aperture>]', self.setApertureParams),
            ('calcThresh', '[<threshSigma>] [<threshFact>]', self.calcThresh),
            ('switchCMethod', '<cMethod>', self.switchCMethod),
            ('switchFMethod', '<fMethod>', self.switchFMethod),
            ('resetGeometry', '', self.resetGeometry),
            ('resetGeometryFile', '', self.resetGeometryFile),
            ('resetPosition', '', self.resetPosition),
            ('setGeometryFile', '<geomFile>', self.setGeometryFile),
            ('setDb', '[<hostname>] [<username>] [<port>] [<db>]', self.setDb),
            ('homeReference', '[@refresh] [@reset] [<frameId>]', self.homeReferenceStatus),
            ('measureClipLevel', '<frameIds> [<nExposures>]', self.measureClipLevel),
        ]

        # Define typed command arguments for the above commands.
        self.keys = keys.KeysDictionary("mcs_mcs", (1, 1),
                                        keys.Key("expTime", types.Float(), help="The exposure time, seconds"),
                                        keys.Key("expType", types.String(), help="The exposure type"),
                                        keys.Key("cameraName", types.String(), help="The camera used for MCS"),
                                        keys.Key("frameId", types.Int(), help="exposure frameID"),
                                        keys.Key("frameIds", types.Int() * (1,),
                                                 help="frames of a ramp of the light, dimmest level first"),
                                        keys.Key("nExposures", types.Int(), help="frames per level of a ramp"),
                                        keys.Key("rerunFrameId", types.Int(), help="exposure frameID to reprocess"),
                                        keys.Key("filename", types.String(), help="exposure filename"),
                                        keys.Key("fwhmx", types.Float(), help="X fwhm for centroid routine"),
                                        keys.Key("fwhmy", types.Float(), help="Y fwhm for centroid routine"),
                                        keys.Key("boxFind", types.Int(), help="box size for finding spots"),
                                        keys.Key("boxCent", types.Int(),
                                                 help="box size for centroiding spots"),
                                        keys.Key("nmin", types.Int(),
                                                 help="minimum number of points for spot"),
                                        keys.Key("maxIt", types.Int(),
                                                 help="maximum number of iterations for centroiding"),
                                        keys.Key("findSigma", types.Float(),
                                                 help="threshold for finding spots on the bench camera"),
                                        keys.Key("centSigma", types.Float(),
                                                 help="threshhold for calculating moments of spots"),
                                        keys.Key("threshSigma", types.Float(),
                                                 help="threshhold calculating background level"),
                                        keys.Key("threshFact", types.Float(),
                                                 help="factor for engineering threshold measurements"),
                                        keys.Key("matchRad", types.Int(),
                                                 help="radius in pixels for matching positions"),
                                        keys.Key("geomFile", types.String(), help="file for geometry"),
                                        keys.Key("fieldID", types.String(),
                                                 help="fieldID for getting instrument parameters"),
                                        keys.Key("cMethod", types.String(),
                                                 help="method for centroiding (of 'win', 'cent', default 'win')"),
                                        keys.Key("fMethod", types.String(),
                                                 help="method for fibreId (of 'target', 'previous', default 'target')"),
                                        keys.Key("aperture", types.Float(),
                                                 help="radius in pixels of the aperture the flux is summed in"),
                                        keys.Key("hostname", types.String(), help="DB hostname"),
                                        keys.Key("username", types.String(), help="DB name"),
                                        keys.Key("db", types.String(), help="DB name"),
                                        keys.Key("port", types.Int(), help="DB port"),
                                        )

    def setDb(self, cmd):
        """Set parts of the db URI.

        Override the pfs_instadata config parts of the db URI. If not are set
        reverts to the default values.
        """
        config = self.actor.actorConfig
        cmdKeys = cmd.cmd.keywords

        anySet = False
        if 'username' in cmdKeys:
            username = str(cmdKeys['username'].values[0])
            anySet = True
        else:
            username = config['db']['username']

        if 'hostname' in cmdKeys:
            hostname = str(cmdKeys['hostname'].values[0])
            anySet = True
        else:
            hostname = config['db']['hostname']

        if 'port' in cmdKeys:
            port = int(cmdKeys['port'].values[0])
            anySet = True
        else:
            port = config['db']['port']

        if 'db' in cmdKeys:
            dbname = str(cmdKeys['db'].values[0])
            anySet = True
        else:
            dbname = config['db']['dbname']

        if anySet:
            self.dbOverride = (username, hostname, port, dbname)
        else:
            self.dbOverride = None

        self._db = None
        cmd.finish(f'text="set db URI to {self.dbOverride}')

    def resolveDb(self, cmd):

        """ get the database configuration parameters"""
        
        if self.dbOverride is not None:
            username, hostname, port, dbname = self.dbOverride
            cmd.warn(f'text="using overridden db URI: {username}@{hostname}:{port}, db={dbname}"')
        else:
            try:
                config = self.actor.actorConfig
                hostname = config['db']['hostname']
                dbname = config['db']['dbname']
                port = config['db']['port']
                username = config['db']['username']
            except Exception as e:
                raise RuntimeError(f'failed to load opdb configuration: {e}')

        return username, hostname, port, dbname

    def connectToDB(self, cmd=None):
        """connect to the database if not already connected. 

        ALL code should use this method to connect to the database."""

        if self._db is not None:
            return self._db

        if cmd is None:
            cmd = self.actor.bcast

        username, hostname, port, dbname = self.resolveDb(cmd)

        cmd.diag(f'text="connecting to db, {username}@{hostname}:{port}, db={dbname}"')
        try:
            db = opdb.OpDB(host=hostname,
                           port=port,
                           dbname=dbname,
                           user=username)
        except Exception as e:
            raise RuntimeError(f"unable to connect to the database: {e}")

        if cmd is not None:
            cmd.inform('text="Connected to Database"')

        self._db = db
        return self._db

    def ping(self, cmd):
        """Query the actor for liveness/happiness."""
        self.actor.connectCamera(cmd)
        self.actor.camera.setExposureTime(cmd, self.expTime)

        cmd.finish("text='Present and (probably) well'")

    def reconnect(self, cmd):
        self.actor.connectCamera(cmd)
        self.actor.camera.setExposureTime(cmd, self.expTime)

        cmdKeys = cmd.cmd.keywords
        cmdKeys['cameraName'] = self.actor.cameraName

        cmd.finish('text="Camera connected!"')

    def status(self, cmd):
        """Report status and version; obtain and send current data"""

        self.actor.sendVersionKey(cmd)
        self.actor.camera.sendStatusKeys(cmd)
        self.actor.connectCamera(cmd)
        self.actor.camera.setExposureTime(cmd, self.expTime)
        self.actor.biaControl.genKeys(cmd)

        cmd.inform(f'text="MCS camera present! camera name = {self.actor.cameraName}"')
        cmd.finish()

    def biaControl(self, cmd):
        """Activate/deactivate bia control, eg mcs driving the sps bia during its own exposures."""
        cmdKeys = cmd.cmd.keywords

        self.actor.biaControl.declare(cmd, activated='on' in cmdKeys)
        cmd.finish()


    def requestNextFileIds(self, cmd, frameId):
        """ Return a queue which will eventually contain our fileIds. """

        q = queue.Queue()
        cmd.inform('text="frameIds = %s." '%{frameId})

        def worker(q=q, cmd=cmd):
            fileIds = self.getNextFileIds(cmd, frameId)
            q.put(fileIds)
            q.task_done()

        task = threading.Thread(target=worker,
                                name='visitFetcher', daemon=True)
        task.start()

        return q

    def getNextFileIds(self, cmd, frameId):
        """ Fetch next image filename components

        Args
        ----
        cmd : MHS Command
          who to report to
        frameId : `int`
          The full, 8-digit frame number. Or None if we should fetch a new one.

        Returns
        -------
        fileIds : dictionary of ids sufficient for butler.getPath('mcsFile')

        """

        if frameId is None:
            ret = self.actor.cmdr.call(actor='gen2', cmdStr='getVisit caller=mcs', timeLim=15.0)
            if ret.didFail:
                # It is possible that the getVisit got a visit from
                # Gen2 but failed to insert into tel_status. That
                # would be survivable but we can't distinguish it
                # here. So we have to fail, grr.
                self.logger.warn("getNextFilename failed getting a visit number in 15s!")
                return None
            visit = self.actor.models['gen2'].keyVarDict['visit'].valueList[0]
            subframeId = 0
            frameId = visit * 100 + subframeId
            cmd.inform(f'text="gen2.getVisit = {visit}"')
        else:
            visit = frameId // 100
            subframeId = frameId % 100

            t0 = time.time()
            ret = self.actor.cmdr.call(actor='gen2', cmdStr='updateTelStatus caller=mcs', timeLim=10.0)
            if ret.didFail:
                self.logger.warn("getNextFileIds failed updating telescope status in 10s; ignoring error")
            t1 = time.time()
            if t1-t0 >= 2:
                cmd.warn(f'text="it took {t1-t0:0.2f}s to update telescope status"')

        idDict = dict(pfsDay=self.butler.getPfsDay(),
                      visit=visit,
                      frame=subframeId,
                      frameId=frameId)

        return idDict

    def _getInstHeader(self, cmd):
        """ Gather FITS cards from all actors we are interested in. """

        modelNames = set(self.actor.models.keys())
        cmd.debug('text="fetching MHS cards for %s..."' % (modelNames))
        cards = fitsUtils.gatherHeaderCards(cmd, self.actor,
                                            modelNames=modelNames, shortNames=True)
        cmd.debug('text="fetched %d MHS cards..."' % (len(cards)))

        # Until we convert to fitsio, convert cards to pyfits
        pycards = []
        for c in cards:
            if isinstance(c, str):
                pcard = 'COMMENT', c
            else:
                pcard = c['name'], c['value'], c.get('comment', '')
            pycards.append(pcard)
            cmd.debug('text=%s' % (qstr("fetched card: %s" % (str(pcard)))))

        return pycards

    def _constructHeader(self, cmd, filename, expType, expTime, expStart, frameId):

        """ construct the header """
        
        if expType == 'bias':
            expTime = 0.0

        hdr = pyfits.Header()

        try:
            detectorTemp = self.actor.models['meb'].keyVarDict['temps'].valueList[1]
        except Exception as e:
            cmd.warn('text="FAILED to fetch MEB cards: %s"' % (e))
            detectorTemp = str(np.nan)

        try:
            config = pfsConfig.getConfigDict('mcs')
            detectorId = config['serial']
            gain = config['gain']
        except Exception as e:
            cmd.warn('text="FAILED to fetch config cards: %s"' % (e))
            detectorId = 'MCS cam#1'
            gain = 2.24

        visit = frameId // 100
        hdr.append(('DATA-TYP', expType.upper(), 'Type / Characteristics of this data'))
        hdr.append(('FRAMEID', f'PFSC{frameId:08d}', 'Sequence number in archive'))
        hdr.append(('EXP-ID', f'PFSE{visit:08d}', 'PFS exposure visit number'))
        hdr.append(('FILTER01', 'BP635-58', 'Filter name'))
        
        hdr.append(('DETECTOR', detectorId, 'Name of the detector/CCD'))
        hdr.append(('GAIN', gain, '[e-/ADU] AD conversion factor'))
        hdr.append(('DET-TMP', detectorTemp, '[degC] Detector temperature'))

        try:
            expTimeSeconds = expTime / 1000.0
            expStart = astropy.time.Time(expStart, format='unix', scale='utc')
            timeCards = timecards.TimeCards(startTime=expStart)
            timeCards.end(expTime=expTimeSeconds)
            cards = timeCards.getCards()

            # MCS is still pyfits based. So convert cards formats, grr.
            hdr.append(('EXPTIME', expTimeSeconds, '[s] commanded exposure time'))
            pyCards = [(c['name'], c['value'], c['comment']) for c in cards]
            hdr.extend(pyCards)
        except Exception as e:
            cmd.warn(f'text="FAILED to gather time cards: {e}"')

        try:
            instCards = self._getInstHeader(cmd)
            hdr.add_comment('Subaru Device Dependent Header Block for PFS-MCS')
            hdr.extend(instCards, bottom=True)
        except Exception as e:
            cmd.warn(f'text="FAILED to gather instrument cards: {e}"')

        # Stray fixups from the default SPS-oriented headers, per INSTRM-1351
        # Basically, the MCS is an imager at Cass, not a spectrograph at Prime.
        obsmode = hdr['OBS-MOD']
        hdr['OBS-MOD'] =  obsmode.replace('SPEC', 'IMAG')
        hdr['TELFOCUS'] = 'CS_OPT'
        hdr['FOC-POS'] = 'Cassegrain'
        hdr['FOC-VAL'] = 0.0

        return hdr

    def _makeImageHeader(self, cmd):
        """ Create a complete WCS header for the IMAGE HDU

        Notes
        ----
        - We need to get image center from config file.
        - Simply pass along whatever the ics_utils module generates

        Returns
        -------
        hdr : pyfits.Header instance.
        """

        gen2Keys = self.actor.models['gen2'].keyVarDict

        imageCenter = (8960//2, 5778//2)
        rot = gen2Keys['tel_rot'][1]
        alt = gen2Keys['tel_axes'][1]
        az = gen2Keys['tel_axes'][0]

        cmd.debug(f'text="center={imageCenter} axes={az},{alt},{rot}"')

        hdr = None
        wcs, sip = pfsWcs.WCSParameters('mcs_pfi', imageCenter, rot, alt, az)
        hdr = wcs.to_header()
        hdr.append(('WCS-ORIG', 'PFS ics_utils', 'Origin of WCS values'))

        return hdr

    def _makeSpotHDU(self, cmd):
        """ Create a binary table HDU with spot positions, their saturation flags and saturated pixels.

        The header names the flag bits and gives the thresholds of the frame (saturation.spotCards).
        """

        try:
            centroids = self.centroids
        except AttributeError:
            centroids = np.empty((0,3), dtype='f4')
        nspots = min(4000, len(centroids))

        # spots whose saturation was not judged are marked unknown.
        flags, counts = self.spotFlags, self.spotSaturated
        if flags is None or counts is None or len(flags) != len(centroids) or len(counts) != len(centroids):
            counts = np.full(len(centroids), -1, dtype=np.int32)
            flags = saturation.spotFlags(counts, None)

        spots = [pyfits.Column(name='x', format='E', unit='mm', 
                               array=centroids[:nspots, 1]),
                 pyfits.Column(name='y', format='E', unit='mm', 
                               array=centroids[:nspots, 2]),
                 pyfits.Column(name='flags', format='J', array=flags[:nspots]),
                 pyfits.Column(name='nSatPix', format='J', array=counts[:nspots])]
        hdu = pyfits.BinTableHDU.from_columns(spots, name='SPOTS')
        # the thresholds are written for spots that were judged with them
        judged = self.saturated.mask is not None and bool(np.all(counts >= 0))
        hdu.header.extend(saturation.spotCards(self.saturated.spots if judged else None))
        return hdu

    def writeFITS(self, fileIds, hdr, image, cmd, saturated):
        """Arrange to create and save PFSC file in the background.

        Args
        ----
        fileIds : dict
          The filename components for the new file.
        hdr : pyfits.Header
          The PHDU content
        image : np.ndarray
          The image data. This is what takes long to write
        cmd : MHS command
          The command to report to.
        saturated : saturation.Saturation
          The saturated pixels of the image, written as a MASK HDU after the spots.
        """
        filename = fileIds['filename']
        
        t0 = time.time()
        phdu = pyfits.PrimaryHDU(header=hdr)

        try:
            imgHdr = self._makeImageHeader(cmd)
        except Exception as e:
            cmd.warn(f'text="FAILED to generate WCS header: {e}"')
            imgHdr = pyfits.Header()
        imgHdu = pyfits.CompImageHDU(image.astype('uint16'), name='IMAGE', compression_type='RICE_1')
        imgHdu.header.extend(imgHdr)

        spotsHdu = self._makeSpotHDU(cmd)
        hduList = pyfits.HDUList([phdu, imgHdu, spotsHdu])

        # Patch core FITS card comments to match Subaru requirements.
        imgHdr = imgHdu.header
        imgHdr.set('BZERO', comment='Real=fits-value*BSCALE+BZERO')
        imgHdr.set('BSCALE', comment='Real=fits-value*BSCALE+BZERO')
        imgHdr.append(('BUNIT', 'ADU', 'Unit of original pixel values'))
        imgHdr.append(('BLANK', 32767, 'Value used for NULL pixels'))  # 12-bit camera
        imgHdr.append(('BIN-FCT1', 1, '[pixel] Binning factor of X axis'))
        imgHdr.append(('BIN-FCT2', 1, '[pixel] Binning factor of Y axis'))

        # Slightly intricate dance:
        #  - we want the slow disk i/o to be in separate process
        #  - we want to finish the current comand ASAP
        #  - we want the keyword declaring that i/o is finished to be sent after the file is closed.
        #
        # So create a subprocess to write the data, *and* a thread to wait for the subprocess to finish.
        # The subprocess communicates with the thread over a Queue.
        #
        writerQueue = multiprocessing.Queue()
        def reportFinishedFile(fileIds=fileIds, q=writerQueue, 
                               cmd=self.actor.bcast, logger=self.logger):
            """Wait for the subprocess to finish writing, then generate mcsFileIds key.

            Note that we report to the bcast command, so that we can finish the current 
            expose command.
            """
            t0 = time.time()
            try:
                ok, details = q.get(timeout=15)
            except queue.Empty:
                cmd.warn(f'text="probably failed to write {fileIds["filename"]}: {details}"')
                return
            
            t1 = time.time()
            if details != 'ok':
                cmd.warn(f'text={qstr(details)}')
            cmd.inform(f'mcsFileIds={fileIds["pfsDay"]},{fileIds["visit"]},{fileIds["frame"]}; '
                       f'frameId={fileIds["frameId"]}; filename={fileIds["filename"]}')
            cmd.inform(f'text="writing {fileIds["filename"]} took {t1-t0:0.3f}s"')
            
        def write_to_disk(filename, hduList, writerQueue=writerQueue):
            details = 'ok'
            # the mask is built and compressed in the writing process, where it does not delay the
            # command; the image is written even when the mask cannot be.
            try:
                hduList.append(saturation.maskHdu(image.shape, saturated))
            except Exception as e:
                details = f'no MASK HDU in {filename}: {e}'

            try:
                hduList.writeto(filename, checksum=True, overwrite=True)
            except Exception as e:
                if 'MASK' not in hduList:
                    writerQueue.put((False, f'failed to write {filename}: {e}'))
                    return
                del hduList['MASK']
                details = f'no MASK HDU in {filename}: {e}'
                try:
                    hduList.writeto(filename, checksum=True, overwrite=True)
                except Exception as e:
                    writerQueue.put((False, f'failed to write {filename}: {e}'))
                    return
            writerQueue.put((True, details))
            
        reportThread = threading.Thread(target=reportFinishedFile, daemon=True)
        reportThread.start()
        
        write_process = multiprocessing.Process(target=write_to_disk, args=(filename, hduList))
        write_process.start()

        cmd.inform(f'text="triggered writing image to filename={filename}"')
        return filename, image

    def _doExpose(self, cmd, expTime, expType, frameId):
        """ Take an exposure and  """

        fileIdsQ = self.requestNextFileIds(cmd, frameId)
        cmd.diag(f'text="new exposure"')
        expStart = time.time()
        filename = '/tmp/scratchFile'

        biaControl = self.actor.biaControl

        try:
            # bia on, only returns when the cobras are actually illuminated, raise otherwise.
            biaControl.switchOn(cmd, expType)
            image = self.actor.camera.expose(cmd, expTime, expType, filename, doCopy=False)
        finally:
            # camera is done integrating, note that the camera shutter is closed way before that.
            biaControl.switchOff(cmd, expType)

        cmd.inform(f'text="done: image shape = {image.shape}"')

        try:
            fileIds = fileIdsQ.get(timeout=20.0)
        except queue.Empty:
            cmd.warn('text="failed to get fileIds in time"')
        if fileIds is None:
            # get out of this completely failed exposure.
            raise RuntimeError("gen2Actor.getVisit took too long or failed")
        
        frameId = fileIds['frameId']
        filename = self.butler.getPath('mcsFile', **fileIds)
        fileIds['filename'] = filename
        
        pathdir = filename.parent
        if not os.path.isdir(pathdir):
            os.makedirs(pathdir, 0o755, exist_ok=True)
        cmd.inform(f'text="newpath={filename}"')

        hdr = self._constructHeader(cmd, filename, expType, expTime, expStart, frameId)
        cmd.diag(f'text="hdr done: {len(hdr)}"')


        return fileIds, hdr, image

    def resetThreshold(self, cmd):
        """reset the thresholds"""

        self.findThresh = None
        self.centThresh = None
        cmd.finish('Centroid threshold=d=reset')

    def _loadExistingFrame(self, cmd, frameId):
        """ Load an existing frame from disk. """

        fileIds = dict(visit=frameId//100, frame=frameId%100, frameId=frameId)
        filenames = self.butler.search('mcsFile', fileIds, pfsDay='*')
        if len(filenames) == 0:
            raise RuntimeError(f"no MCS files found for {fileIds}")
        fileIds['filename'] = filename = filenames[0]
        cmd.inform(f'text="loading existing frame {filename}"')
        try:
            image = fitsio.read(filename, ext=1)
            hdr = fitsio.read_header(filename, ext=0)
        except Exception as e:
            cmd.warn(f'text="failed to read {filename}: {e}"')
            raise
        expTime = hdr['EXPTIME']
        return fileIds, hdr, image, expTime

    def expose(self, cmd):
        """
        call the sequence of steps for an exposure 
         - take image (or read from disk)
         - if noCentroids not set, do cetnroiding, write to database
         - if doFibreID set, do transformations, fibre identification, write to DB
        """

        cmdKeys = cmd.cmd.keywords
        self.lastFrameId = None

        # Switch from default no centroids to default do centroids
        noCentroidArg = 'noCentroid' in cmdKeys
        if noCentroidArg:
            doCentroid = False
        else:
            doCentroid = True

        doFibreID = 'doFibreID' in cmdKeys
        newField = 'newField' in cmdKeys


        cmd.inform(f'text="doCentroid= {doCentroid} doFibreID = {doFibreID}"')

        # fibre identification matches the centroids of this frame, which noCentroid skips.
        if doFibreID and not doCentroid:
            cmd.fail('text="doFibreID needs this frame\'s centroids: drop noCentroid"')
            return

        if 'rerunFrameId' in cmdKeys:
            if self.dbOverride is None:
                cmd.fail('text="rerunFrameId requires a custom DB connection -- see setDb command"')
                return 
            rerunFrameId = frameId = cmdKeys['rerunFrameId'].values[0]
            fileIds, hdr, image, expTime = self._loadExistingFrame(cmd, frameId)
            exposureSeconds = float(expTime)
            filename = fileIds['filename']
        else:
            rerunFrameId = None
            
            # get frame ID if explicitly set, otherise reset
            expType = cmdKeys[0].name
            if 'frameId' in cmdKeys:
                frameId = cmdKeys['frameId'].values[0]
            else:
                frameId = None

            # set exposure time
            if expType in ('bias', 'test'):
                expTime = self.expTime
                
            else:
                expTime = cmd.cmd.keywords["expTime"].values[0] * 1000

            if (expTime != self.expTime):
                self.actor.camera.setExposureTime(cmd, expTime)
                
            # Put exposure time to class attribute.
            self.expTime = expTime
            exposureSeconds = expTime / 1000.0
            
            cmd.inform('text="Exposure time now is %d ms." ' % (expTime))
            try:
                fileIds, hdr, image = self._doExpose(cmd, expTime, expType, frameId )
            except Exception as e:
                cmd.fail(f'text="failed to take exposure: {e}"')
                return
            cmd.inform('exposureState=done')
            filename = fileIds['filename']
            
            if frameId is None:
                filename = pathlib.Path(filename)
                frameId = int(filename.stem[4:], base=10)

            self.handleTelescopeGeometry(cmd, filename, frameId, expTime)

        # set visitID
        self.visitId = frameId // 100
        self.actor.image = image

        saturated = self.measureSaturation(cmd, frameId, image, exposureSeconds)
        self.saturated = saturated

        # load telescope values from the DB
        cmd.inform(f'text="loading telescope parameters for frame={frameId}"')
        db = self.connectToDB(cmd)

        zenithAngle, insRot = dbTools.loadTelescopeParametersFromDB(db, int(frameId))

        # get the geometry if it hasn't been loaded yet
        cmd.inform('text="loading geometry"')
        self.getGeometry(cmd)
       
        # no spots of an earlier frame may stand for those of this one
        self.centroids = np.empty((0, len(spotMeasurement.SPOT_COLUMNS)))
        self.spotFlags = self.spotSaturated = None

        # if the centroid flag is set
        if doCentroid:
            cmd.inform('text="Setting centroid parameters." ')
            self.setCentroidParams(cmd)

            # the bench camera's thresholds are computed when there are none (actor start, resetThreshold), on
            # the first frame of a visit and after a change of exposure time; any other camera gets them from
            # each frame, in runCentroid.
            if self.actor.cameraName == 'rmod_71m':
                if self.findThresh is None or frameId % 100 == 0 or self.prevExpTime != self.expTime:
                    cmd.inform('text="Calculating threshold." ')
                    self.calcThresh(cmd, frameId, zenithAngle, insRot, self.centParms)
            self.prevExpTime = expTime

            cmd.inform('text="Running centroid on current image" ')

            # switch for different centroid methods. Call with switchCMethod
            t1 = time.time()
        
            
            # Use only one version of Centroid code.
            #self.runCentroidSEPMP(cmd)
            self.runCentroid(cmd, self.centParms)

            if not cmd.isAlive(): # command might have failed in runCentroid, so do not proceed further.
                self.logger.warning('Centroiding failed; writing FITS file for inspection')
                self.writeFITS(fileIds, hdr, image, cmd, saturated)
                return

            t2 = time.time()
            cmd.inform(f'text="Centroids done in {t2-t1} second" ')

            self.flagSaturatedSpots(cmd, frameId, saturated)

            # dumpCentroidtoDB
            self.dumpCentroidtoDB(cmd, frameId, self.spotFlags)
        
            cmd.inform('text="Sending centroid data to database" ')
                
        # the image is saved whether or not fibre identification succeeds; its failure
        # then fails the command.
        try:
            if doFibreID:
                self.identifyFibres(cmd, frameId, zenithAngle, insRot)
        finally:
            cmd.inform(f'frameId={frameId}; filename={filename}')
            if rerunFrameId is None:
                self.writeFITS(fileIds, hdr, image, cmd, saturated)

        cmd.finish('text="expose command finished"')

    def identifyFibres(self, cmd, frameId, zenithAngle, insRot):
        """Establish the MCS-to-PFI transform and match the frame's spots to cobras.

        Parameters
        ----------
        cmd : `actorcore.Command`
        frameId : `int`
        zenithAngle, insRot : `float`
            Telescope zenith angle and instrument rotation for the frame, degrees.
        """
        cmd.inform(f'text="zenith angle={zenithAngle}"')
        cmd.inform(f'text="instrument rotation={insRot}"')

        self.establishTransform(cmd, 90 - zenithAngle, insRot, frameId)

        if self.adjacentCobras is None:
            self.adjacentCobras = mcsTools.makeAdjacentList(self.centrePos, self.armLength)
            cmd.inform('text="made adjacent lists"')

        self.fibreID(cmd, frameId, zenithAngle, insRot)
        self.lastFrameId = frameId

    def _homeReferenceConfig(self):
        config = dict(HOME_REFERENCE_DEFAULTS)
        config.update(self.actor.actorConfig.get('homeReference') or {})
        return config

    def homeReferenceStatus(self, cmd):
        """Report the frame of the calibration model.

        With refresh frameId=N, make frame N the home reference (`setHomeReference`), failing if it is not one;
        with reset, return the model to the XML frame (`resetHomeReference`).
        """
        self.getGeometry(cmd)
        cmdKeys = cmd.cmd.keywords
        if 'reset' in cmdKeys:
            self.resetHomeReference(cmd)
        elif 'refresh' in cmdKeys:
            if 'frameId' not in cmdKeys:
                cmd.fail('text="homeReference refresh needs frameId"')
                return
            frameId = int(cmdKeys['frameId'].values[0])
            try:
                self.setHomeReference(cmd, frameId)
            except Exception as e:
                reason = str(e).replace('"', "'")
                cmd.fail(f'text="frame {frameId} not a home reference: {reason}"')
                return
        where = ('the XML frame' if self.homeReferenceFrameId is None else
                 f'the frame of home reference {self.homeReferenceFrameId}')
        cmd.finish(f'text="model in {where}; {len(self.parkedIds)} parked cobras"')

    def setHomeReference(self, cmd, frameId):
        """Make frame `frameId`, the last one identified, the home reference.

        The frame is identified by the calibration model's FIBER_REFERENCE (`ics.cobraCharmer.homeReference.identify`)
        and recorded in mcs_home_reference; when it passes the checks, the model is carried into its frame and the
        parked cobras are matched where it found them.

        Raises
        ------
        `ValueError` with the reasons the frame is not a home reference; the model is then in the XML frame.
        """
        if frameId != self.lastFrameId:
            raise ValueError(f'the last frame identified is {self.lastFrameId}')
        self.resetHomeReference(cmd)
        config = self._homeReferenceConfig()
        spots = self._cobraSpots()
        ident = homeRef.identify(self.calibModel, spots, **{k: config[k] for k in IDENTIFY_KEYS if k in config})
        notOk = (self.calibModel.status & self.calibModel.COBRA_OK_MASK) == 0
        cmd.inform(f'text="frame {frameId} by reference: {ident.nMatched}/{ident.nWorking} working cobras matched, '
                   f'{ident.nClipped} clipped, rms {ident.rmsUm:.1f} um, {ident.nLeftover} within reach, '
                   f'{ident.nSpotsLeft} spots left; non-working cobras matched to their reference '
                   f'{int((notOk & (ident.stage == 1)).sum())}, within reach '
                   f'{int((notOk & (ident.stage == 2)).sum())}"')

        reasons = ident.failures(**{k: config[k] for k in CHECK_KEYS if k in config})
        if not reasons:
            try:
                self.calibModel.setHomeReference(ident.transform)
            except ValueError as e:
                reasons.append(str(e))
        row = ident.row(frameId, homeRef.calibModelName(self.calibModel), validated=not reasons)
        try:
            self.connectToDB(cmd).insert_kw('mcs_home_reference', **row)
        except Exception:
            self.calibModel.resetHomeReference()
            raise
        if reasons:
            raise ValueError('; '.join(reasons))

        positions = homeRef.parkedPositions(self.calibModel, ident, spots)
        self.parkedIds, self.parkedPos = mcsTools.parkedTargets(self.calibModel, positions=positions)
        self.homeReferenceFrameId = frameId
        self.geometryFromModel(cmd)
        cmd.inform(f'text="model carried into the frame of home reference {frameId}"')

    def resetHomeReference(self, cmd):
        """Return the calibration model to the XML frame; the parked cobras are then matched at their
        Geometry_center."""
        self.calibModel.resetHomeReference()
        self.homeReferenceFrameId = None
        self.parkedIds, self.parkedPos = mcsTools.parkedTargets(self.calibModel)
        self.geometryFromModel(cmd)

    def _cobraSpots(self):
        """The spots of the last frame identified (complex mm), those of the fiducial fibres left out."""
        spots = self.mmCentroids[:, 1] + 1j * self.mmCentroids[:, 2]
        fidPos = self.fids.x_mm.to_numpy() + 1j * self.fids.y_mm.to_numpy()
        fidPos = fidPos[np.isfinite(fidPos)]
        if not len(fidPos):
            return spots
        # as fibreId: a spot within 1 mm of a fiducial is the fiducial's
        return spots[np.abs(spots[:, None] - fidPos[None, :]).min(axis=1) >= 1.0]

    def geometryFromModel(self, cmd):
        """Set the centres, arm lengths and dots used by the identification from the calibration model, in
        the frame of its geometry."""
        dots = self.butler.get("black_dots", moduleName="ALL", version="")
        self.centrePos, self.armLength, self.dotPos, self.goodIdx, _ = mcsTools.readCobraGeometry(self.calibModel,
                                                                                                 dots)
        dotPos = self.calibModel.toCurrentFrame(self.dotPos[:, 1] + 1j * self.dotPos[:, 2])
        self.dotPos[:, 1], self.dotPos[:, 2] = dotPos.real, dotPos.imag
        self.adjacentCobras = None

    def measureSaturation(self, cmd, frameId, image, exptime):
        """Find the saturated pixels of a frame.

        Parameters
        ----------
        cmd : `actorcore.Command`
        frameId : `int`
        image : `numpy.ndarray`
            Raw image of the frame.
        exptime : `float`
            Exposure time, seconds.

        Returns
        -------
        `saturation.Saturation`
            Without a mask when the saturation could not be measured, which is reported.
        """
        saturated = saturation.measureConfigured(self.actor.actorConfig.get('saturation'), image, exptime)
        if saturated.reason:
            # only a Canon coadd is modelled: any other image is expected not to be measured.
            report = cmd.warn if image.shape == saturation.CANON_SHAPE else cmd.inform
            report(f'text={qstr(f"saturation of frame {frameId} not measured: {saturated.reason}")}')

        return saturated

    def flagSaturatedSpots(self, cmd, frameId, saturated):
        """Flag the frame's spots from the saturated pixels near them, add the saturation to their flux
        errors and report how many there are.

        Sets spotSaturated (saturated pixels within the radius of each centroid, -1 when unknown) and
        spotFlags (MCSSpotFlags bits), one per centroid, and updates the fluxerr column of centroids.

        Parameters
        ----------
        cmd : `actorcore.Command`
        frameId : `int`
        saturated : `saturation.Saturation`
            Saturated pixels of the frame; without a mask when they could not be measured.
        """
        x, y = self.centroids[:, 1], self.centroids[:, 2]
        # a failure here must not cost the exposure: its spots are then marked unknown.
        try:
            thresholds = saturated.spots if saturated.mask is not None else None
            radius = thresholds.radius if thresholds is not None else 0.0
            counts = saturation.pixelsNearSpots(saturated.mask if thresholds is not None else None, x, y, radius)
            flags = saturation.spotFlags(counts, thresholds)
            self.centroids[:, 9] = saturation.fluxErrors(self.centroids[:, 8], self.centroids[:, 9], counts,
                                                         thresholds)
        except Exception as e:
            self.logger.exception('failed to flag the saturated spots')
            cmd.warn(f'text={qstr(f"failed to flag the saturated spots of frame {frameId}: {e}")}')
            counts = np.full(len(x), -1, dtype=np.int32)
            flags = saturation.spotFlags(counts, None)

        self.spotSaturated, self.spotFlags = counts, flags
        cmd.inform(saturation.countKeyword('saturatedSpots', frameId, flags))

    def reportSaturated(self, cmd, what, frameId, spotIds):
        """Report how many of the frame's spots matched to fiducials, or to cobras, carry each saturation flag.

        Parameters
        ----------
        cmd : `actorcore.Command`
        what : `str`
            What the spots are matched to, 'fiducials' or 'cobras': the keyword is saturatedFiducials
            or saturatedCobras.
        frameId : `int`
        spotIds : `numpy.ndarray`
            spot_id of the matched spots; a value that is not positive stands for no spot.
        """
        # a failure here must not fail the command that matched the spots.
        try:
            flags = saturation.flagsOfSpots(self.spotFlags, self.centroids[:, 0], spotIds)
            cmd.inform(saturation.countKeyword(f'saturated{what.capitalize()}', frameId, flags))
        except Exception as e:
            self.logger.exception(f'failed to report the saturated {what}')
            cmd.warn(f'text={qstr(f"failed to report the saturated {what} of frame {frameId}: {e}")}')

    def measureClipLevel(self, cmd):
        """Measure the clip level of the reads on frames taken with the light ramped up.

        `mcs measureClipLevel frameIds=... [nExposures=N]`: the frames, N per level (2 by default), dimmest
        level first, as written to disk. Generates clipLevel; the clip level the number of reads holding light
        is read against is the configured saturation clipLevel. See docs/clipLevel.md.
        """
        cmdKeys = cmd.cmd.keywords
        frameIds = [int(frameId) for frameId in cmdKeys['frameIds'].values]
        nExposures = cmdKeys['nExposures'].values[0] if 'nExposures' in cmdKeys else 2

        try:
            groups = clipLevel.levelGroups(frameIds, nExposures)
            clipGuess = float((self.actor.actorConfig.get('saturation') or {})['clipLevel'])
            if not (np.isfinite(clipGuess) and clipGuess > 0):
                raise ValueError(f'the configured clipLevel ({clipGuess}) must be positive')
            clip = self._measureClipLevel(cmd, groups, clipGuess)
        except Exception as e:
            self.logger.exception('failed to measure the clip level')
            cmd.fail(f'text={qstr(f"failed to measure the clip level: {e}")}')
            return

        cmd.inform(clipLevel.clipKeyword(frameIds, clip))
        if clip.nReads > 2:
            cmd.warn(f'text="{clip.nReads} reads per frame: how many hold light is ambiguous, use 0.8 s frames"')
        if clip.nPixels < clipLevel.MIN_PIXELS:
            cmd.warn(f'text="only {clip.nPixels} pixels clipped in every read that holds light: the brightest '
                     f'level clips the pixels whose clip is lowest, and the median is low"')
        cmd.finish(f'text="clip level {clip.clipLevel:.1f} ADU, configured {clipGuess:.1f} ADU"')

    def _measureClipLevel(self, cmd, groups, clipGuess):
        """Spots' cores in every frame of a ramp, and the clip level they give.

        Parameters
        ----------
        cmd : `actorcore.Command`
        groups : `list` of `list` of `int`
            Frames of each level, dimmest level first.
        clipGuess : `float`
            Configured clip level (ADU above the bias, one read).

        Returns
        -------
        `clipLevel.ClipMeasurement`
        """
        reference = groups[-1][-1]

        class Quiet:
            def inform(self, text):
                pass

            warn = inform

        quiet = Quiet()

        def read(frameId):
            """The frame, read again while it is missing or unreadable, quietly until frameWaitTime is up."""
            deadline = time.time() + self.frameWaitTime
            while time.time() < deadline:
                try:
                    _, _, image, expTime = self._loadExistingFrame(quiet, frameId)
                    return image, expTime
                except (RuntimeError, OSError):
                    time.sleep(1.0)
            _, _, image, expTime = self._loadExistingFrame(cmd, frameId)
            return image, expTime

        # the spots, and their positions, are those of the last frame of the brightest level.
        referenceImage, exptime = read(reference)
        exptime = float(exptime)
        spots, _ = spotMeasurement.measureSpots(referenceImage, self.centParms)
        x, y = spots[:, 1], spots[:, 2]
        cmd.inform(f'text="{len(x)} spots in frame {reference}"')

        cores = []
        for group in groups:
            levelCores = []
            for frameId in group:
                if frameId == reference:
                    image = referenceImage
                else:
                    image, expTime = read(frameId)
                    if not np.isclose(float(expTime), exptime):
                        raise ValueError(f'frame {frameId} has an exposure time of {expTime} s, not {exptime} s')
                levelCores.append(clipLevel.coreBoxes(image, x, y))
            cores.append(levelCores)

        return clipLevel.measureClip(np.array(cores), exptime, clipGuess)

    def dumpCentroidtoDB(self, cmd, frameId, spotFlags):
        """Write the frame's centroids, with their MCSSpotFlags bits, to the database."""

        conn = self.connectToDB(cmd)
        cmd.diag(f'text="dumping centroids to db {conn}"')

        # The section should be removed, replaced by the createTables command.
        if self.newTable:
            self._makeTables(conn, doDrop=True)
            cmd.inform('text="Centroid table created. "')
        else:
            #self._makeTables(conn, doDrop=False)
            cmd.inform('text="Attaching centroid to exsiting table. "')

        buf = self._writeCentroids(self.centroids, spotFlags, frameId, 1, conn=conn)

        cmd.inform('text="Centroids of exposure ID %08d dumped."' % (frameId))

    def switchFMethod(self, cmd):

        """ switch the method for fibre identification """
        cmdKeys = cmd.cmd.keywords
        self.fMethod = cmdKeys['fMethod'].values[0]
        cmd.inform(f'text="fMethod = {self.fMethod}"')
        cmd.finish('switchFMethod=done')

    def switchCMethod(self, cmd):
        """ switch the method for centroiding """
        cmdKeys = cmd.cmd.keywords
        self.cMethod = cmdKeys['cMethod'].values[0]
        cmd.inform(f'text="cMethod = {self.cMethod}"')
        cmd.finish('switchCMethod=done')

    def setApertureParams(self, cmd):
        """ tweak aperture parameters for photometry """

        cmdKeys = cmd.cmd.keywords

        if('aperture' in cmdKeys):
            self.centParms['aperture'] = cmdKeys['aperture'].values[0]

        cmd.inform(f'text="setting aperture to {self.centParms["aperture"]} pixels"')
        cmd.finish('setApertureParams=done')

    def resetGeometry(self):
        """
        reset the geometry flag. Next call of getGeometry will reload parameters.
        """

        self.geometrySet = False

    def getGeometry(self, cmd):

        """ load cobra geometry and put in the expected format for fibreID """
        
        cmd.inform(f'text="getting geometry"')

        if(self.geometrySet == True):
            cmd.inform('text="geometry is already set"')
            return

        # read boresight from YAML
        boresight = self.butler.get("mcsBoresight")
        self.rotCent = [boresight['xCenter'],boresight['yCenter']]
        
        # boresight centre in pixels
        cmd.inform(f'text="boresight={self.rotCent[0]},{self.rotCent[1]}"')

        # read xmlFile
        instPath = os.path.join(os.environ['PFS_INSTDATA_DIR'])
        #if(self.geomFile == None):
        #    self.geomFile = os.path.join(instPath, 'data/pfi/modules/ALL/ALL_final_20210920_mm.xml')
        
        if self.geomFile == None:
            self.geomFile = self.butler.get("moduleXml", moduleName="ALL", version="")
        pfi = self.geomFile


        dots = self.butler.get("black_dots", moduleName="ALL", version="")

        cmd.inform(f'text="loading XML from butler"')
        cmd.inform(f'text="loading DOT location from butler"')
        self.centrePos, self.armLength, self.dotPos, self.goodIdx, self.calibModel = mcsTools.readCobraGeometry(pfi, dots)
        self.parkedIds, self.parkedPos = mcsTools.parkedTargets(self.calibModel)
        self.homeReferenceFrameId = None
        self.invisible = mcsTools.invisibleCobras(self.calibModel)
        cmd.inform(f'text="{len(self.parkedIds)} parked cobras matched against their Geometry_center; '
                   f'{int(self.invisible.sum())} invisible cobras left out of the matching"')

        # not used anymore.
        # fids = self.butler.get('fiducials')
        # self.outerRingIds, self.badFidIds = mcsTools.readFiducialMasks(fids)

        cmd.inform('text="cobra geometry read"')
        self.geometrySet = True

    def _safe_unpack_transform_result(self, result):
        """Unpack the result of updateTransform safely."""
        if len(result) >= 2:
            return result[0], result[1]  # ffid, dist
        else:
            raise RuntimeError(f"updateTransform returned unexpected number of values: {len(result)}")

    def establishTransform(self, cmd, altitude, insrot, frameID):

        """load the basic transformation and refine based on the fiducial fibre positions"""
        
        if self.fids is None:
            # Read fiducial and spot geometry
            fids = fiducials.Fiducials.read(self.butler)

            # need for fibreID later
            self.fids = fids
            
            # applying FF tweaks
            x_fid_mm = self.fids.x_mm.to_numpy().copy()
            y_fid_mm = self.fids.y_mm.to_numpy().copy()
            #x_fid_mm , y_fid_mm = tweakFiducials(x_fid_mm, y_fid_mm, inr=insrot, za=90.-altitude)
            self.fids.x_mm = x_fid_mm
            self.fids.y_mm = y_fid_mm
            cmd.inform(f'text="tweaked fiducials: {len(x_fid_mm)}, {len(y_fid_mm)}"')
            self.fids['fiducial_tweaked_x_mm'] = x_fid_mm
            self.fids['fiducial_tweaked_y_mm'] = y_fid_mm

        db = self.connectToDB(cmd)
        mcsData = db.query_dataframe(f'select spot_id, mcs_center_x_pix, mcs_center_y_pix '
                                     f'from mcs_data where mcs_frame_id = {frameID}')

        self.logger.info(f'Initiating the transformation function')
        
        # make sure pfiTransform is defined
        if 'rmod' in self.actor.cameraName.lower():
            altitude = 90.0
            insrot = 0
            pfiTransform = transformUtils.fromCameraName('usmcs', 
                altitude=altitude, insrot=insrot,nsigma=0, alphaRot=0)
        else:
            pfiTransform = transformUtils.fromCameraName(self.actor.cameraName, 
                altitude=altitude, insrot=insrot,nsigma=0, alphaRot=1)

        self.logger.info(f'Camera name: {self.actor.cameraName}')
        cmd.inform(f'text="camera name: {self.actor.cameraName} altitude = {altitude}"')
        cmd.inform(f'text="camera name: {self.actor.cameraName} rotation = {insrot}"')


        self.logger.info(f'Calcuating transformation using FF at outer region')
        
        fidMask = np.zeros(len(self.fids), dtype=int)
        # mcsData row of each fiducial's spot, from the last pass that matched it; -1 if none did
        fidSpot = np.full(len(self.fids), -1, dtype=int)

        # 使用 self.fids 而不是 fids
        self.fidsGood = self.fids[self.fids.goodMask]
        self.fidsOuterRing = self.fids[self.fids.goodMask & self.fids.outerRingMask]

        nFidsGood = len(self.fidsGood)
        nFidsOuterGood = len(self.fidsOuterRing)

        # check the exsitence of pfiTransformConfig
        try:
            pfiTransformConfig = self.actor.actorConfig['pfiTransform']
        except KeyError:
            raise RuntimeError("actorConfig['pfiTransform'] is missing")

        if 'rmod' in self.actor.cameraName.lower():
            result = pfiTransform.updateTransform(mcsData, self.fidsOuterRing,
                                                matchRadius=8.0,
                                                nMatchMin=0.1)
            ffid, dist = self._safe_unpack_transform_result(result)
        else:
            result = pfiTransform.updateTransform(mcsData, self.fidsOuterRing,
                                                matchRadius=pfiTransformConfig['matchRadiusOuterRing'],
                                                nMatchMin=pfiTransformConfig['nMatchMinOuterRing'])
            ffid, dist = self._safe_unpack_transform_result(result)

        nMatch = len(np.where(ffid > 0)[0])
        ffdist = dist[np.where(ffid > 0)[0]]
        q25, q75 = np.nanpercentile(ffdist, [25, 75])
        std = 0.741*(q75 - q25) 
        distThres=np.mean(ffdist)+3*std
        mcsTools.recordFiducialMatches(ffid, 1, fidMask, fidSpot)

        self.logger.info(f'Matched {nMatch} of {nFidsOuterGood} outer ring fiducial fibres')

        nsigma = 0
        pfiTransform.nsigma = nsigma
        pfiTransform.alphaRot = 0

        self.logger.info(f'Re-calcuating transformation using ALL FFs.')
        for i in range(2):
            if 'rmod' in self.actor.cameraName.lower():
                result = pfiTransform.updateTransform(mcsData, self.fidsGood,
                                                    matchRadius=distThres,
                                                    nMatchMin=0.1)
            else:
                result = pfiTransform.updateTransform(mcsData, self.fidsGood, 
                                                    matchRadius=distThres,
                                                    nMatchMin=pfiTransformConfig['nMatchMinAll'])
        
            ffid, dist = self._safe_unpack_transform_result(result)
            
            nMatch = len(np.where(ffid > 0)[0])
            self.logger.info(f'Matched {nMatch}  of {nFidsGood}  fiducial fibres with distance threshold {distThres}')
            ffdist = dist[np.where(ffid > 0)[0]]
            q25, q75 = np.nanpercentile(ffdist, [25, 75])
            std = 0.741*(q75 - q25) 
            distThres=np.mean(ffdist)+3*std
            mcsTools.recordFiducialMatches(ffid, 2*(i + 1), fidMask, fidSpot)

        nMatch = len(np.where(ffid > 0)[0])
        self.logger.info(f'Matched {nMatch}  of {nFidsGood}  fiducial fibres')

        self.logger.info(f'Writing transformation coefficients to DB.')
        db = self.connectToDB(cmd)
        t_frame,t_x0,t_y0,t_dscale,t_scale2,t_theta,t_alpha_rot,t_camera_name = dbTools.writeTransformToDB(db,
                                                                                                           frameID,
                                                                                                           pfiTransform,
                                                                                                           self.actor.cameraName,
                                                                                                           doCloseTransaction=True)
        cmd.inform(f'text="wrote transform to DB"')

        # Fix the format to avoid too many digits
        cmd.inform(f'text="parameters = {t_frame} {t_x0} {t_y0} {t_dscale} {t_scale2} {t_theta} {t_alpha_rot} {t_camera_name}"')
        
        self.logger.info(f'Apply transformation to MCS data points.')
        x_mm, y_mm = pfiTransform.mcsToPfi(mcsData['mcs_center_x_pix'].values,mcsData['mcs_center_y_pix'].values)
        mcsData['pfi_center_x_mm'] = x_mm.astype(np.float32)
        mcsData['pfi_center_y_mm'] = y_mm.astype(np.float32)

        # Preparing fids for writing to DB
        self.fids['match_mask']=fidMask

        db = self.connectToDB(cmd)
        dbTools.writeFidToDB(db, fidSpot, mcsData, frameID, self.fids)
        cmd.inform(f'text="wrote matched FF to opdb."')

        self.reportSaturated(cmd, 'fiducials', frameID, mcsData['spot_id'].to_numpy()[fidSpot[fidSpot >= 0]])
        
        # save pfiTransform to class attribute
        self.pfiTrans = pfiTransform

        cmd.inform(f'text="PFI transformation method built"')


    def resetGeometryFile(self, cmd):

        """ reset the geometry """
        self.geomFile = None
        self.geometrySet = False
        self.getGeometry(cmd)
        cmd.finish(f'text="geometry file set to {self.geomFile}"')

    def setGeometryFile(self, cmd):

        """ set the geometry to custom file """
        
        from ics.cobraCharmer import pfiDesign

        geomFilename = pathlib.Path(cmd.cmd.keywords["geomFile"].values[0])
        self.geomFile = pfiDesign.PFIDesign(geomFilename)
        self.geometrySet = False
        self.getGeometry(cmd)
        cmd.finish(f'text="geometry file set to {self.geomFile}"')

    def resetPosition(self, cmd):
        """Declare that we do not know where the cobras are. """

        self.prevPos = None
        cmd.finish('text="cleared known position"')

    def fibreID(self, cmd, frameId, zenithAngle, insRot):

        """ do fibre identification """
        db = self.connectToDB(cmd)

        self.mmCentroids = np.copy(self.centroids)
        #transformthe coordinates to mm in place
        self.mmCentroids[:,1], self.mmCentroids[:,2] = self.pfiTrans.mcsToPfi(self.centroids[:,1],
                                                                              self.centroids[:,2])
        # a frame with targets in cobra_target is matched against them; any other one against
        # fake targets written here: the previous positions under fMethod=previous, else the centres,
        # with the parked cobras where they are parked in both cases.
        isCommanded = len(dbTools.loadTargetsFromDB(db, int(frameId))) > 0
        fMethod = 'target' if isCommanded else self.fMethod

        if isCommanded and self.fMethod == 'previous':
            cmd.warn(f'text="fMethod=previous ignored: frame {frameId} has commanded targets"')

        if not isCommanded:
            if self.fMethod == 'previous' and self.prevPos is not None:
                fakeTargets = self.prevPos[:, 1] + self.prevPos[:, 2] * 1j
            else:
                fakeTargets = self.calibModel.centers.copy()
            fakeTargets[self.parkedIds - 1] = self.parkedPos
            dbTools.writeFakeTargetToDB(db, fakeTargets, int(frameId))

        # a broken cobra's target is where its fibre is parked, whatever cobra_target holds for it
        tarPos, nParked = mcsTools.withParkedTargets(dbTools.loadTargetsFromDB(db, int(frameId)),
                                                     self.parkedIds, self.parkedPos)
        cmd.debug(f'text="{nParked} parked cobras targeted where they are parked"')

        # do the identification
        cmd.inform(f'text="Starting Fiber ID"')
        t0 = time.time()
        if self.homeReferenceFrameId is None:
            cobraMatch, unaPoints, nAmbiguous = mcsTools.fibreId(self.mmCentroids, self.centrePos,
                                                                 self.armLength, tarPos,
                                                                 self.fids, self.dotPos,
                                                                 self.goodIdx, self.adjacentCobras,
                                                                 fMethod, invisible=self.invisible)
        else:
            # in the frame of a home reference, a parked cobra keeps the spot where the reference found it
            cobraMatch, nAmbiguous, nKept = mcsTools.fibreIdKeepingParked(
                self.mmCentroids, self.centrePos, self.armLength, tarPos, self.fids, self.dotPos, self.goodIdx,
                self.adjacentCobras, fMethod, self.parkedIds, self.parkedPos,
                self._homeReferenceConfig()['parkedRadius'], invisible=self.invisible)
            cmd.debug(f'text="{nKept} parked cobras kept the spot at their parked position"')

        # cobras left with several candidate spots: the input is very unexpected, such as
        # targets outside the patrol region.
        if nAmbiguous > 0:
            raise RuntimeError(f'cobra matching failed: {nAmbiguous} cobras left with more than one '
                               'candidate spot. The design file and/or the cobra_target positions are '
                               'probably wrong; check them before restarting, convergence should not continue.')

        t1 = time.time()
        cmd.inform(f'text="Fiber ID finished in {t1-t0:0.2f}s"')

        dbTools.writeMatchesToDB(db, cobraMatch, int(frameId))
        cmd.inform(f'text="wrote matched cobras to database"')

        self.reportSaturated(cmd, 'cobras', frameId, cobraMatch[:, 1])

        # save the values to the previous position
        self.prevPos = cobraMatch[:, [0, 2, 3]]

        if not isCommanded:
            dbTools.writeFakeMoveToDB(db, int(frameId))
            cmd.inform(f'text="wrote fake cobra move to DB"')


    def handleTelescopeGeometry(self, cmd, filename, frameId, expTime):

        """aquire and write telescope geometry"""
        
        # We are live: use Gen2 telescope info.
        gen2Model = self.actor.models['gen2'].keyVarDict

        axes = gen2Model['tel_axes'].getValue()
        az, alt, *_ = axes

        rot = gen2Model['tel_rot'].getValue()
        posAngle, instrot = rot
        adc_type, adc_pa = gen2Model['tel_adc'].getValue()

        dome_humidity, dome_pressure, dome_temperature, dome_wind = gen2Model['dome_env'].getValue()
        outside_humidity, outside_pressure, outside_temperature, outside_wind = gen2Model['outside_env'].getValue()
        
        mebModel = self.actor.models['meb'].keyVarDict
        _,_,m1_temperature, m1_cover_temperature, _, _, _ = mebModel['temps'].getValue()

        startTime = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")

        visitId = frameId // 100
        cmd.inform(f'text="frame={frameId} visit={visitId} az={az} alt={alt} instrot={instrot} adc_pa={adc_pa}"')
        # Packing information into data structure
        telescopeInfo = {'frameid': frameId,
                         'visitid': visitId,
                         'starttime': startTime,
                         'exptime': expTime,
                         'altitude': alt,
                         'azimuth': az,
                         'instrot': instrot,
                         'adc_pa': adc_pa,
                         'dome_humidity': dome_humidity,
                         'dome_pressure': dome_pressure,
                         'dome_temperature': dome_temperature,
                         'dome_wind': dome_wind,
                         'outside_humidity': outside_humidity,
                         'outside_pressure': outside_pressure,
                         'outside_temperature': outside_temperature,
                         'outside_wind': outside_wind,
                         'mcs_m1_temperature': m1_temperature,
                         'mcs_cover_temperature': m1_cover_temperature,
                         }                     

        self._writeTelescopeInfo(cmd, telescopeInfo)

    def calcThresh(self, cmd, frameId, zenithAngle, insRot, centParms):
        """  Calculate thresholds for finding/centroiding from an image of the bench camera
        """        
        image = self.actor.image

        self.findThresh, self.centThresh, self.avBack = mcsTools.getThreshBench(
            image, self.rotCent, self.centParms['threshSigma'], self.centParms['findSigma'], self.centParms['centSigma'])

        cmd.inform(f'text="findThresh ={self.findThresh:.2}, centThresh = {self.centThresh:.2}"')

        a1 = self.centParms['threshSigma']
        a2 = self.centParms['findSigma']
        a3 = self.centParms['centSigma']
       
        cmd.inform(f'text="threshSigma={a1} findSigma={a2} centSigma={a3}"')

    def setCentroidParams(self, cmd):
        """
        top level routine for setting centroid parameters. Reads the defaults from the config fi,e
        then changes any specified in the keywords argument. 

        """

        self.centParms = mcsTools.getCentroidParams(cmd, self.actor.actorConfig['centroidParams'])
        self.logger.info(f'centParms: {self.centParms}')
    

    def runCentroidSEP(self, cmd):

        """ legacy routine to use SEP for centroiding; this is kept mostly for debugging in case something
        goes extremely wonky """
        
        cmdKeys = cmd.cmd.keywords
        self.newTable = "newTable" in cmdKeys

        cmd.debug('text="newTable value = %s"' % (self.newTable))

        image = self.actor.image

        cmd.inform(f'state="measuring cached image: {image.shape}"')
        
        # Run centroid

        bkg = sep.Background(image.astype(float), bw=64, bh=64, fw=3, fh=3)
        #bkg_image = bkg.back()

        data_sub = image - bkg

        #sigma = np.std(data_sub)
        centroids = sep.extract(data_sub.astype(float), 20 , err=bkg.globalrms,
            filter_type='conv', minarea=10)
        
        
        npoint = centroids.shape[0]
        tCentroids = np.zeros((npoint, 8))

        tCentroids[:, 0] = np.arange(npoint)+1
        tCentroids[:, 1] = centroids['x']
        tCentroids[:, 2] = centroids['y']
        tCentroids[:, 3] = centroids['x2']
        tCentroids[:, 4] = centroids['y2']
        tCentroids[:, 5] = centroids['xy']
        tCentroids[:, 6] = centroids['thresh']
        tCentroids[:, 7] = centroids['peak']

        self.centroids = tCentroids
        self.nCentroid = len(centroids)
        cmd.inform('text="%d centroids"' % (len(centroids)))
        cmd.inform('state="centroids measured"')

    def runCentroid(self, cmd, centParms):
        """ Measure centroids on the last acquired image. """

        cmdKeys = cmd.cmd.keywords
        self.newTable = "newTable" in cmdKeys

        cmd.debug('text="newTable value = %s"' % (self.newTable))

        image = self.actor.image

        cmd.inform(f'state="measuring cached image: {image.shape}"')

        if self.actor.cameraName == 'rmod_71m':
            points = spotMeasurement.measureSpotsAsIs(image, centParms, self.findThresh, self.centThresh, self.avBack)
        else:
            points, levels = spotMeasurement.measureSpots(image, centParms)
            self.findThresh, self.centThresh, self.avBack = levels['findThresh'], levels['centThresh'], levels['background']
            cmd.inform(f'text="background {self.avBack:0.1f} ADU, noise {levels["noise"]:0.2f} ADU"')

        cmd.inform(f'text="centroidParms: findThresh {self.findThresh:0.2f} centThresh {self.centThresh:0.2f}"')
        cmd.inform(f'text="centroidParms: nmin {centParms["nmin"]} maxIt {centParms["maxIt"]} boxFind {centParms["boxFind"]} boxCent {centParms["boxCent"]}"')
        cmd.inform(f'text="centroidParms: fwhmx {centParms["fwhmx"]} fwhmy {centParms["fwhmy"]}"')

        nSpots = len(points)

        # check for no illumination
        if(nSpots == 0):
            cmd.fail('text="No spots detected; check the illuminator and light path"')
            return

        if(nSpots > 4000):
            cmd.fail('text="More than 4000 spots detected; something is likely wrong"')
            return

        maxSize = (points[:, 3] * points[:, 4]).max()
        if(maxSize > 1000):
            cmd.warn('text="Anomalous spot sizes detected; check for scattered light"')

        self.centroids = points

        self.nCentroid = len(points)
        cmd.inform('text="%d centroids"' % (len(points)))
        cmd.inform('state="centroids measured"')

    def _writeTelescopeInfo(self, cmd, telescopeInfo, conn=None):

        """ write telescope information to database """
        
        # Let the database handle the primary key
        db = self.connectToDB(cmd)

        taken_at = "'"+telescopeInfo['starttime']+"'"
        if self.actor.cameraName == 'canon_50m':
            mcs_camera_id = 0
        if self.actor.cameraName == 'rmod_71m':
            mcs_camera_id = 1
        # spots of the bench camera are measured on the frame as it is (see runCentroid)
        if self.actor.cameraName == 'rmod_71m':
            measurement_algorithm = "'windowed'"
        else:
            measurement_algorithm = "'windowedBckSub'"
        db.insert_kw('mcs_exposure',
                     mcs_frame_id=telescopeInfo['frameid'],
                     pfs_visit_id=telescopeInfo['visitid'],
                     mcs_exptime=telescopeInfo['exptime']/1000.0,
                     altitude=telescopeInfo['altitude'],
                     azimuth=telescopeInfo['azimuth'],
                     insrot=telescopeInfo['instrot'],
                     adc_pa=telescopeInfo['adc_pa'],
                     dome_temperature=telescopeInfo['dome_temperature'],
                     dome_pressure=telescopeInfo['dome_pressure'],
                     dome_humidity=telescopeInfo['dome_humidity'],
                     outside_temperature=telescopeInfo['outside_temperature'],
                     outside_pressure=telescopeInfo['outside_pressure'],
                     outside_humidity=telescopeInfo['outside_humidity'],
                     mcs_cover_temperature=telescopeInfo['mcs_cover_temperature'],
                     mcs_m1_temperature=telescopeInfo['mcs_m1_temperature'],
                     taken_at=taken_at,
                     taken_in_hst_at=taken_at,
                     mcs_camera_id=mcs_camera_id,
                     measurement_algorithm=measurement_algorithm,
                     **self.softwareVersions,
                     )

        cmd.inform('text="Telescope information for frame %s populated."' % (telescopeInfo['frameid']))

    def _writeData(self, tableName, columnNames, dataBuf):
        """Wrap a direct COPY_FROM via sqlalchemy. """

        raise NotImplementedError()

        columns = ','.join('"{}"'.format(k) for k in columnNames)
        sql = 'COPY {} ({}) FROM STDIN WITH CSV'.format(
            tableName, columns)

        #try:
        #    db = self.connectToDB(None)
        #    with db.engine.connect() as conn:
        #        with conn.connection.cursor() as cursor:
        #            cursor.copy_expert(sql, dataBuf)
        #except Exception as e:
        #    self.logger.warn(f"failed to write with {sql}: {e}")
        
        try:
            db = self.connectToDB(None)
            session = db.session
            with session.connection().connection.cursor() as cursor:
                cursor.copy_expert(sql, dataBuf)
                cursor.close()
            session.execute(sqlText('commit'))
        except Exception as e:
            self.logger.warn(f"failed to write with {sql}: {e}")

    def _writeCentroids(self, centArr, flags, frameId, moveId, conn=None):
        """ Write all measurements for a given (frameId, moveId); flags holds one value per row of centArr. """

        # if too many centroids have been returned, only save the first 4000

        nItems = len(centArr)

        if(nItems > 4000):
            nItems = 4000
            
        df = pd.DataFrame(dict(mcs_frame_id=frameId,
                               spot_id=np.arange(nItems)+1,
                               mcs_center_x_pix=centArr[:,1],
                               mcs_center_y_pix=centArr[:,2],
                               mcs_second_moment_x_pix=centArr[:,3],
                               mcs_second_moment_y_pix=centArr[:,4],
                               mcs_second_moment_xy_pix=centArr[:,5],
                               bgvalue=centArr[:,6],
                               peakvalue=centArr[:,7],
                               flags=np.asarray(flags, dtype='i4'),
                               flux=centArr[:,8],
                               fluxerr=centArr[:,9]))

        # Deranged idiom for appending a row. In this case other callers expect there to be a spot_id = -1 row, ugh.
        df.loc[len(df)] = (frameId, -1, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan,
                           int(MCSSpotFlags.NO_SAT_CHECK), np.nan, np.nan)

        db = self.connectToDB(None)
        db.insert_dataframe('mcs_data', df)
