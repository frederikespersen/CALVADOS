import os
import pandas as pd
from calvados.cfg import Config, Job, Components
import subprocess
import numpy as np
from argparse import ArgumentParser

parser = ArgumentParser()
parser.add_argument('--name',nargs='?',required=True,type=str)
args = parser.parse_args()

cwd = os.getcwd()
sysname = f'{args.name:s}'

# set the side length of the cubic box
L = 20

# saving interval in integration steps (dt = 0.01 ps, so 1000 steps = 10 ps/frame)
stride = 1000

# number of frames to save -> total time = n_frames * stride * 0.01 ps = 15 ns
n_frames = 1500

config = Config(
  # GENERAL
  sysname = sysname, # name of simulation system
  box = [L, L, L], # nm
  temp = 298, # K
  ionic = 0.15, # molar
  pH = 7.0,
  topol = 'grid', # two molecules -> grid placement

  # RUNTIME SETTINGS
  wfreq = stride, # dcd writing interval, 1 = 10 fs
  steps = n_frames*stride, # number of simulation steps
  runtime = 0, # overwrites 'steps' keyword if > 0
  platform = 'CPU', # or CUDA
  restart = 'checkpoint',
  frestart = 'restart.chk',
  verbose = True,

  # SPECIFIC INTERACTIONS
  specific_interactions = True,
  specific_interaction_type = 'go', # 'go' or 'harmonic'
  fspecific_interactions = f'{cwd}/input/specific_interactions.txt',
  specific_cutoff = 2.0, # nm; must be >= the largest equilibrium distance
)

# PATH
path = f'{cwd}/{sysname:s}'
subprocess.run(f'mkdir -p {path}',shell=True)

config.write(path,name='config.yaml')

components = Components(
  # Defaults shared by both species
  molecule_type = 'protein',
  nmol = 1, # one copy of each
  charge_termini = 'both', # charge N and C termini
  fresidues = f'{cwd}/input/residues.csv', # residue definitions
  ffasta = f'{cwd}/input/fastalib.fasta', # sequence of the IDP (PRM)
  pdb_folder = f'{cwd}/input', # directory for SH3.pdb and SH3.json
)
# PRM: disordered proline-rich motif (sequence from fastalib.fasta)
components.add(name='PRM', restraint=False)
# SH3: folded domain via the AF-CALVADOS flow (Go restraints from pLDDT + PAE)
components.add(
  name='SH3',
  restraint = True,
  restraint_type = 'go',
  use_com = True, # restrain centres of mass
  colabfold = 0, # PAE format (AlphaFold3 server JSON)
  k_go = 15., # restraint force constant
)

components.write(path,name='components.yaml')

# job = Job(envname='calvados-public')
# job.write(path,config,components)
# job.submit(path,njobs=1)
