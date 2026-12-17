# Author: Zane Thornburg

import lm
from lm import GillespieDSolver
import sys

CSIMfilename = sys.argv[1]

# The caller passes the device: this used to be [0], although the main script
# has a -cd flag whose choice never reached the CME.
cudaDevice = int(sys.argv[2]) if len(sys.argv) > 2 else 0

lm.runSolver(CSIMfilename, 1, solver=GillespieDSolver(), cudaDevices=[cudaDevice], checkpointInterval=0)
