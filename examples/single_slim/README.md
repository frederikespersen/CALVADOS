This example runs a single PRM peptide and a single SH3 domain with specific
inter-residue (SLiM) interactions between them:

```bash
python prepare.py --name <system name>
python <system name>/run.py --path <system name>
```

System:

* `PRM` -- a disordered proline-rich peptide (`CGGSWGGSKKKKTAPTPPKRS`), modelled
  as an IDP (no restraints). Its sequence is in `input/fastalib.fasta`.
* `SH3` -- a folded SH3 domain modelled via the AF-CALVADOS flow: Go restraints
  scaled by pLDDT and PAE. `input/SH3.pdb` (AlphaFold3 model, pLDDT in the
  B-factor column) and `input/SH3.json` (PAE in EBI AlphaFold format, read with
  `colabfold=0`) are provided.

The PRM--SH3 contacts are listed in `input/specific_interactions.txt`, one per
line:

```
species_i bead_i | species_j bead_j | s k
```

where `bead` is the 1-based residue position within a chain, `s` is the
equilibrium distance (nm) and `k` the Go well depth (kJ/mol). These were derived
from `slim.csv` (equilibrium distances converted from Angstrom to nm) with a
common `k = 2.5`. Both proteins are numbered from 1, so the SH3/PRM indices in
`slim.csv` map directly onto bead positions.

Specific interactions are realised as a single tabulated `CustomNonbondedForce`
keyed on a per-residue type shared across copies, added on top of the generic
non-bonded (Ashbaugh-Hatch / Debye-Huckel) interactions. See `specific_cutoff`
in `prepare.py` (must exceed the largest equilibrium distance).
