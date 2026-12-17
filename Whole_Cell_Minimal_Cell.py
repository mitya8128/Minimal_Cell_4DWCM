
import argparse

import os

#########################################################################################
ap = argparse.ArgumentParser()

ap.add_argument('-od', '--outputDir', required = True) # output directory name
ap.add_argument('-t', '--simTime', type=int, required= True) # Simulation Time: in seconds, e.g. 120

ap.add_argument('-cd', '--cudaDevices', type=int, default=0) # cuda device for simulation

ap.add_argument('-drs', '--dnaRngSeed', type=int, default=1) # RNG seed modifier for btree chromo

ap.add_argument("-dsd", "--dnaSoftwareDirectory", default='/home/zane/Software/BRGDNA/') # Directory containing btree_chromo/ used to generate chromosome configurations 

ap.add_argument("-m", "--membrane", type=int, default=1)

ap.add_argument("-wd", "--workingDirectory", default=None)

ap.add_argument("-cfg", "--config", default=None) # cell file, cells/syn3A/cell.toml by default

ap.add_argument("-mh", "--maximumHours", type=float, default=None)

args = ap.parse_args()
#########################################################################################


#########################################################################################
totalTime = args.simTime #s
workingDirectoryName = args.outputDir
if args.workingDirectory is None:
    headDirectory =  os.getcwd() + '/'
else:
    headDirectory = args.workingDirectory + '/'

import cellconfig

# The cell, its geometry and the schedule come from the configuration file.
cellConfig = cellconfig.activate(args.config, headDirectory)

hook_step = int(cellConfig.schedule('hook_steps')) #steps
write_step = int(cellConfig.schedule('write_steps')) #steps
#########################################################################################


#########################################################################################
import jLM

from jLM.Solvers import makeSolver

import lm

from lm import IntMpdRdmeSolver
# from lm import MGPUIntMpdRdmeSolver

# import MC_RDME_initialization as initialization

import RegionsAndComplexes as InitGeom

import MC_RDME_initialization as MCRDME

import ImportInitialConditions as IC

import Communicate as communicate

import FileSaving as save
#########################################################################################


#########################################################################################
sim, sim_properties = MCRDME.initSim(hook_step, write_step, totalTime, workingDirectoryName, headDirectory, configFile=args.config)

save.saveSimArgs(sim_properties, args)

sim_properties['dna_rng_seed'] = int(args.dnaRngSeed)

sim_properties['dna_software_directory'] = str(args.dnaSoftwareDirectory)

sim_properties['membrane_directory'] = cellconfig.get().path_to('cell.data.membrane_template').format(args.membrane)

sim_properties['cuda_device'] = int(args.cudaDevices)
    
sim_properties['division_started'] = False

region_dict, ribo_site_dict = InitGeom.buildRegions(sim, sim_properties)

IC.initializeParticles(sim, region_dict, sim_properties)

MCRDME.createParticleIdxMap(sim, sim_properties)

MCRDME.constructGIP(sim, sim_properties)

MCRDME.createParticleIdxMap(sim, sim_properties)

MCRDME.constructAssemblyReactions(sim, sim_properties)

MCRDME.createParticleIdxMap(sim, sim_properties)

MCRDME.mapTranslationStates(sim_properties)

IC.initializeRdmeCounts(sim, sim_properties)

communicate.updateSA(sim_properties)

# save.saveParticleCounts(0, sim_properties)
save.saveCountsAndFluxes(0, sim_properties, None, None, None)
#########################################################################################


#########################################################################################
import Hook

mc4dSolver = Hook.MyOwnSolver

termination_time = args.maximumHours

Solver = makeSolver(IntMpdRdmeSolver, mc4dSolver)
solver = Solver(sim, sim_properties, region_dict, ribo_site_dict, termination_time=termination_time)

sim.finalize()

sim.run(solver=solver, cudaDevices=[int(args.cudaDevices)])

# The row file is appended every second; the wide counts_and_fluxes.csv is
# rebuilt from it here, since a run can end between rebuilds.
save.writeWideCounts(sim_properties)
#########################################################################################

