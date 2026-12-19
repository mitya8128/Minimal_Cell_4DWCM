"""
Authors: Zane Thornburg

Rate constant caluculations for genetic information processing reactions
"""

import csv
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
import importlib
from collections import defaultdict, OrderedDict

import pandas as pd
import numpy as np

import cellconfig

#################################################################################################

# FIX PART TO MM#

#################################################################################################


##################
# Define how to calculate transcription rate constants for transcription reactions.
# Uses mature transcript length and proteomics for promoter strength.


#########################################################################################
def TranscriptionRate(sim_properties, locusTag, rnasequence):
    """
    Inputs:
    sim_properties - Dictionary of simulation variables and state trackers
    
    Returns:
    Called by:
    Description:
    """
    
    # Count how many times each base is used
    baseCount = defaultdict(int)
    for base in set(rnasequence):
        baseCount[base] = rnasequence.count(base)
        
    proxyPromoterStrength = sim_properties['promoters'][locusTag]
    
    kcat_mod = min(rnaPolKcat*(proxyPromoterStrength/promoterStrengthRef),rnaPolKcatCap)

    kcat_mod = max(10,kcat_mod)

    # Add total number of monomers to parameter dict
    
    CMono1 = baseMap[ rnasequence[0] ]
    
    CMono2 = baseMap[ rnasequence[1] ]

    n_tot = sum(list(baseCount.values()))

    NMono_A = baseCount["A"]
    
    NMono_U = baseCount["U"]
    
    NMono_C = baseCount["C"]
    
    NMono_G = baseCount["G"]
    
    pmap = sim_properties['counts']
    
    atp = partTomM(max(1,pmap['M_atp_c']), sim_properties)
    ctp = partTomM(max(1,pmap['M_ctp_c']), sim_properties)
    gtp = partTomM(max(1,pmap['M_gtp_c']), sim_properties)
    utp = partTomM(max(1,pmap['M_utp_c']), sim_properties)
    
    NMonoSum = NMono_A*rnaPolKd/atp + NMono_C*rnaPolKd/ctp + NMono_U*rnaPolKd/utp + NMono_G*rnaPolKd/gtp
    
    k_transcription = kcat_mod / ((rnaPolKd**2)/(CMono1*CMono2) + NMonoSum + n_tot - 1)
    
#     k_transcription = k_transcription * NaV
    
    return k_transcription
#########################################################################################


#########################################################################################
def RNAP_binding(sim, sim_properties, locusTag):
    """
    Inputs:
    sim_properties - Dictionary of simulation variables and state trackers
    
    Returns:
    Called by:
    Description:
    """
    
    proxyPromoterStrength = sim_properties['promoters'][locusTag]
    
    # 10, 765 and 11400 calibrate this formula to E. coli data; not cell parameters
    binding_rate = 10*(180/765)*(proxyPromoterStrength/promoterStrengthRef)*Ecoli_V*avgdr/11400/60
    #4
    
    return binding_rate
#########################################################################################


#########################################################################################
def RNAP_binding_wellmixed(sim_properties, locusTag):
    """The same binding constant for a well-mixed compartment.

    RNAP_binding returns a deterministic second-order constant in M^-1 s^-1.
    jLM takes it as such and divides it by N_A times the volume of ONE
    subvolume, because in RDME the gene and the polymerase have to meet inside
    one voxel. The global CME takes stochastic constants instead, and its
    compartment is the whole cell, so the same constant is divided by N_A times
    the cell volume. That is the D -> infinity limit of the RDME reaction: the
    polymerase is equally likely to be anywhere, so the binding flux no longer
    depends on where the gene sits. The ratio of the two is the ratio of the
    volumes, about 3e-5 for a 10 nm voxel in a 3.4e-17 L cell.

    The cell volume grows during a run, and the global CME is rebuilt every
    simulated second, so this is recomputed from the current volume each time.
    """

    k_deterministic = RNAP_binding(None, sim_properties, locusTag) # M^-1 s^-1

    return k_deterministic / (avgdr * sim_properties['volume_L'])
#########################################################################################


#########################################################################################
def TranslationRate(aasequence):
    """
    Inputs:
    Returns:
    Called by:
    Description:
    """
    
    # Add translation reaction
    
    # Considers amino acids up to the first stop codon.
#     aasequence = aasequence[0:aasequence.find("*")]
    
    # Check that we know all residues used in the sequence
#     if ( set(aasequence) - set(aaMap.keys()) ):
#         raise Exception("Unknown residue(s) in Protein sequence {}".format(set(aasequence) - set(aaMap.keys())) )
    
    # Count how many times each residue is used
    aaCount = defaultdict(int)
    for aa in set(aasequence):
        aaCount[aa] = aasequence.count(aa)
    
    NMono_A = aaCount["A"]
    NMono_R = aaCount["R"]
    NMono_N = aaCount["N"]
    NMono_D = aaCount["D"]
    NMono_C = aaCount["C"]
    NMono_E = aaCount["E"]
    NMono_Q = aaCount["Q"]
    NMono_H = aaCount["H"]
    NMono_I = aaCount["I"]
    NMono_L = aaCount["L"]
    NMono_K = aaCount["K"]
    NMono_M = aaCount["M"]
    NMono_P = aaCount["P"]
    NMono_S = aaCount["S"]
    NMono_T = aaCount["T"]
    NMono_W = aaCount["W"]
    NMono_Y = aaCount["Y"]
    NMono_G = aaCount["G"]
    NMono_F = aaCount["F"]
    NMono_V = aaCount["V"]
    
    NStop = aaCount["*"]
    
    if NStop > 1:
        print("EXTRA STOP CODON: MISTAKE IN TRANSLATION")
    
    NMonoDict = [NMono_A,NMono_R,NMono_N,NMono_D,NMono_C,NMono_E,NMono_Q,NMono_H,
                 NMono_I,NMono_L,NMono_K,NMono_M,NMono_P,NMono_S,NMono_T,NMono_W,
                 NMono_Y,NMono_G,NMono_F,NMono_V]
    
    NMonoSum = 0
    
    for nmono in range(0,len(NMonoDict)):
        NMonoSum = NMonoSum + NMonoDict[nmono]*riboKd/ctRNAconc
        
    n_tot = sum(list(aaCount.values()))
    
    kcat_mod = riboKcat #*ribo_num #*0.4
    
    k_translation = kcat_mod / ((riboKd**2)/(ctRNAconc**2) + NMonoSum + n_tot - 1)
    
    return k_translation
#########################################################################################


#########################################################################################
def mrnaDegradationRate(rnasequence):
    """
    Inputs:
    Returns:
    Called by:
    Description:
    """
    
    # Count how many times each base is used
    baseCount = defaultdict(int)
    for base in set(rnasequence):
        baseCount[base] = rnasequence.count(base)
    
    kcat = 88 #1/s

    n_tot = sum(list(baseCount.values()))

    k_deg = kcat / n_tot 
    
    return k_deg
#########################################################################################


#########################################################################################
def TranslocationRate(aasequence):
    """
    Inputs:
    Returns:
    Called by:
    Description:
    """
    
    # Count how many times each residue is used
    aaCount = defaultdict(int)
    for aa in set(aasequence):
        aaCount[aa] = aasequence.count(aa)
    
    ptnLen = sum(list(aaCount.values()))
    
    k_transloc = 50/ptnLen #secyNum*
    
    return k_transloc
#########################################################################################


#########################################################################################
def ReplicationRate(sim_properties, dnasequence):
    """
    Inputs:
    sim_properties - Dictionary of simulation variables and state trackers
    
    Returns:
    Called by:
    Description:
    """
    
    # Count how many times each base is used
    baseCount = defaultdict(int)
    for base in set(dnasequence):
        baseCount[base] = dnasequence.count(base)
        
#     proxyPromoterStrength = sim_properties['promoters'][locusTag]
    
    kcat = 100 * 4 # bp/4*s

    # Add total number of monomers to parameter dict
    
#     CMono1 = baseMap[ rnasequence[0] ]
    
#     CMono2 = baseMap[ rnasequence[1] ]

    n_tot = sum(list(baseCount.values()))
    
    if n_tot == 0:
        
        return 0

    NMono_A = baseCount["A"]
    
    NMono_T = baseCount["T"]
    
    NMono_C = baseCount["C"]
    
    NMono_G = baseCount["G"]
    
    pmap = sim_properties['counts']
    
    datp = partTomM(max(1,pmap['M_datp_c']), sim_properties)
    dctp = partTomM(max(1,pmap['M_dctp_c']), sim_properties)
    dgtp = partTomM(max(1,pmap['M_dgtp_c']), sim_properties)
    dttp = partTomM(max(1,pmap['M_dttp_c']), sim_properties)
    
    NMonoSum = NMono_A*dnaPolKd/datp + NMono_C*dnaPolKd/dctp + NMono_T*dnaPolKd/dttp + NMono_G*dnaPolKd/dgtp
    
    base_rep_rate = kcat / n_tot
    
    k_replication = kcat / (NMonoSum + n_tot - 1)
    
    rep_rate = int((k_replication / base_rep_rate) * (kcat / 10))
    
    return rep_rate
#########################################################################################



baseMap = OrderedDict({ "A":"M_atp_c", "U":"M_utp_c", "G":"M_gtp_c", "C":"M_ctp_c" })
# baseMapToMonoP = OrderedDict({ "A":"M_amp_c", "U":"M_ump_c", "G":"M_gmp_c", "C":"M_cmp_c" })

# The kinetic constants come from the cell config: the [kinetics] section and
# the radius from [geometry]. The names are unchanged, so the formulas above read
# exactly as before. Values are assigned at import (syn3A by default) and again
# on every cellconfig.activate(), that is whenever another cell is selected.
def _apply_config(cfg):
    global dnaPolKd, rnaPolKcat, rnaPolKd, rnaPolKcatCap, rrnaPolKcat
    global krnadeg, rnaDegRate, ptnDegRate
    global ATPconc, UTPconc, CTPconc, GTPconc, baseMap
    global r_cell, CytoVolume, cellVolume, avgdr, Avognum, NaV, subvolume_vol
    global countToMiliMol, RnaPconc, Ecoli_V, degrad_bind_rate
    global riboKcat, riboKd, ribosomeConc, ctRNAconc
    global promoterStrengthRef, defaultPtnCount

    dnaPolKd = cfg.kinetics("dna_pol_kd_mM") #mM

    # Global parameters for transcription
    rnaPolKcat = cfg.kinetics("rnap_kcat_nt_s") # nt/s
    rnaPolKd = cfg.kinetics("rnap_kd_mM") #mM
    rnaPolKcatCap = cfg.kinetics("rnap_kcat_cap_nt_s") # nt/s, the kcat cap

    rrnaPolKcat = cfg.kinetics("rrna_kcat_nt_s") # nt/s

    krnadeg = cfg.kinetics("mrna_degradation_rate_s") # 1/s
    ptnDegRate = cfg.kinetics("protein_degradation_rate_s") # 1/s

    ntp = cfg.ntp_mM
    ATPconc = ntp["A"] #mM
    UTPconc = ntp["U"] #mM
    CTPconc = ntp["C"] #mM
    GTPconc = ntp["G"] #mM

    # Cell radius (meters):
    r_cell = cfg.radius_m # m

    CytoVolume = (4*np.pi/3)*1000*r_cell**3 # L
    cellVolume = CytoVolume

    # Avogadro:
    avgdr   = cfg.kinetics("avogadro") # molec/mol
    Avognum = avgdr

    countToMiliMol = 1000/(avgdr*cellVolume)

    RnaPconc = cfg.kinetics("rnap_count")*countToMiliMol # mM

    # Global parameter for degradation of mRNAs
    rnaDegRate = krnadeg # 1/s

    Ecoli_V = cfg.kinetics("reference_cell_volume_L") #L
    degrad_bind_rate = (cfg.kinetics("degradosome_kcat_s")*avgdr*Ecoli_V
                        /60/cfg.kinetics("degradosome_count")) #1/M/s 7800

    # Create a map for rna sequence to NTP concentration.
    baseMap = OrderedDict({ "A":ATPconc, "U":UTPconc, "G":GTPconc, "C":CTPconc })

    # Global parameters for translation
    riboKcat = cfg.kinetics("ribosome_kcat_s") # 1/s
    riboKd = cfg.kinetics("ribosome_kd_mM") # mM

    ribosomeConc = cfg.kinetics("ribosome_count")*countToMiliMol # mM

    # Concentration of charged tRNA
    ctRNAconc = cfg.kinetics("charged_trna_count")*countToMiliMol # mM

    # The promoter strength the proteomics is normalised to
    promoterStrengthRef = cfg.kinetics("promoter_strength_reference")

    defaultPtnCount = cfg.kinetics("default_protein_count")

    # Below are quantities that take no part in the calculations; kept so as
    # not to change behaviour: rnaPolK0, riboK0, subvolume_vol, NaV.
    subvolume_vol = 1000*(8e-9)**3 # L
    NaV = Avognum * subvolume_vol


cellconfig.on_activate(_apply_config)

rnaPolK0 = 1e-4 #mM - unused
riboK0 = 4*25e-6 # mM - unused

# Create Dictionaries to map tRNAs to associated aa abbreviations in protein sequences.
aaMap = OrderedDict({"A":"M_ala__L_c", "R":"M_arg__L_c", 
    "N":"M_asn__L_c", "D":"M_asp__L_c", "C":"M_cys__L_c", "E":"M_glu__L_c", "Q":"M_gln__L_c", "G":"M_gly_c", 
    "H":"M_his__L_c", "I":"M_ile__L_c", "L":"M_leu__L_c", "K":"M_lys__L_c", "M":"M_met__L_c", "F":"M_phe__L_c", 
    "P":"M_pro__L_c", "S":"M_ser__L_c", "T":"M_thr__L_c", "W":"M_trp__L_c", "Y":"M_tyr__L_c", "V":"M_val__L_c",
    "*":"Stop_Codon"})

aaTRNAMap = OrderedDict({"A":"M_alatrna_c", "R":"M_argtrna_c", 
    "N":"M_asntrna_c", "D":"M_asptrna_c", "C":"M_cystrna_c", "E":"M_glutrna_c", "Q":"M_glntrna_c", "G":"M_glytrna_c", 
    "H":"M_histrna_c", "I":"M_iletrna_c", "L":"M_leutrna_c", "K":"M_lystrna_c", "M":"M_mettrna_c", "F":"M_phetrna_c", 
    "P":"M_protrna_c", "S":"M_sertrna_c", "T":"M_thrtrna_c", "W":"M_trptrna_c", "Y":"M_tyrtrna_c", "V":"M_valtrna_c"})

aaTRNAFreeMap = OrderedDict({"A":"M_trnaala_c", "R":"M_trnaarg_c", 
    "N":"M_trnaasn_c", "D":"M_trnaasp_c", "C":"M_trnacys_c", "E":"M_trnaglu_c", "Q":"M_trnagln_c", "G":"M_trnagly_c", 
    "H":"M_trnahis_c", "I":"M_trnaile_c", "L":"M_trnaleu_c", "K":"M_trnalys_c", "M":"M_trnamet_c", "F":"M_trnaphe_c", 
    "P":"M_trnapro_c", "S":"M_trnaser_c", "T":"M_trnathr_c", "W":"M_trnatrp_c", "Y":"M_trnatyr_c", "V":"M_trnaval_c"})


# ribo_init = 30*Ecoli_V*avgdr/60/6800


#########################################################################################
def partTomM(particles, sim_properties):
    """
    Convert particle counts to mM concentrations for the ODE Solver

    Parameters:
    particles (int): The number of particles for a given chemical species

    Returns:
    conc (float): The concentration of the chemical species in mM
    """

    ### Constants
    NA = 6.022e23 # Avogadro's

    conc = (particles*1000.0)/(NA*sim_properties['volume_L'])

    return conc
#########################################################################################
# Inputs:
# Returns:
# Called by:
# Description:
#########################################################################################

