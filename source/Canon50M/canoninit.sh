#!/bin/bash
# the camera config is the one mcsActor uses: $ICS_MCSACTOR_DIR/etc
/opt/EDTpdv/initcam -f "${ICS_MCSACTOR_DIR:?setup ics_mcsActor first}/etc/canon-8960x5778.cfg"
