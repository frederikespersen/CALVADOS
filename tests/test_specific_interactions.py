import pytest
import os
import numpy as np
from calvados.cfg import Config, Components
from calvados import sim
import subprocess
import openmm


@pytest.mark.parametrize(("name"), [("slim_test")])
def test_specific_interactions(name):
    """ Two species (slimA x2 copies, slimB x3 copies) with three specific
    interactions, including one slimA residue (bead 3) bound to two different
    slimB residues (beads 2 and 3) plus a distinct pair (bead 4 -- bead 5).
    The resulting tabulated CustomNonbondedForce should:
      - share one rtype across all copies of each participating role,
      - encode each (role_i, role_j) pair at its own s/k table entry, so a role
        can have several partners,
      - restrict its interaction group to the participating beads only. """

    cwd = os.getcwd()
    L = 12

    residues_file = f'{cwd}/tests/data/residues_CALVADOS2.csv'
    fasta_file = f'{cwd}/tests/data/fastalib.fasta'

    config = Config(
        sysname = name,
        box = [L, L, L],
        temp = 298,
        ionic = 0.15,
        pH = 7.0,
        topol = 'grid',
        wfreq = 10,
        logfreq = 10,
        steps = 100,
        platform = 'CPU',
        restart = None,
        verbose = True,
        random_number_seed = 12345,

        specific_interactions = True,
        specific_interaction_type = 'go',
        fspecific_interactions = f'{cwd}/tests/data/specific_interactions.txt',
        specific_cutoff = 2.0,
    )

    path = f'{cwd}/tests/data/{name}'
    subprocess.run(f'mkdir -p {path}', shell=True)
    config.write(path, name='config.yaml')

    components = Components(
        nmol = 1,
        fresidues = residues_file,
        ffasta = fasta_file,
        restraint = False,
        charge_termini = 'none',
    )
    components.add(name='slimA', molecule_type='protein', nmol=2)
    components.add(name='slimB', molecule_type='protein', nmol=3)
    components.write(path, name='components.yaml')

    sim.run(path=path, fconfig='config.yaml', fcomponents='components.yaml')

    system = openmm.XmlSerializer.deserialize(
        open(f"{path}/{name}.xml").read())

    # locate the specific-interaction force by its per-particle parameter
    force = None
    for f in system.getForces():
        if (isinstance(f, openmm.CustomNonbondedForce)
                and f.getNumPerParticleParameters() == 1
                and f.getPerParticleParameterName(0) == 'rtype'):
            force = f
            break
    assert force is not None, 'specific-interaction force not found'

    # 5 beads/chain: slimA copies at abs 0-4, 5-9; slimB at 10-14, 15-19, 20-24.
    # bead indices are 1-based, so within-chain index = bead - 1:
    #   slimA bead 3 -> abs 2, 7      slimA bead 4 -> abs 3, 8
    #   slimB bead 2 -> abs 11,16,21  slimB bead 3 -> abs 12,17,22
    #   slimB bead 5 -> abs 14,19,24
    rtypes = [int(force.getParticleParameters(i)[0])
              for i in range(force.getNumParticles())]
    roles = {
        'A3': [2, 7], 'A4': [3, 8],
        'B2': [11, 16, 21], 'B3': [12, 17, 22], 'B5': [14, 19, 24],
    }
    # each role maps to a single non-zero rtype, shared across all its copies
    rtype_of = {}
    for label, beads in roles.items():
        ts = {rtypes[b] for b in beads}
        assert len(ts) == 1, f'role {label} not shared across copies'
        t = ts.pop()
        assert t != 0, f'role {label} has sentinel rtype'
        rtype_of[label] = t
    # the five roles are five distinct types; everyone else is the sentinel 0
    assert len(set(rtype_of.values())) == 5
    participating = sum(roles.values(), [])
    assert sum(1 for t in rtypes if t != 0) == len(participating)

    # table values: each pair stored symmetrically at its own (type,type) entry
    sfunc = force.getTabulatedFunction(0)
    kfunc = force.getTabulatedFunction(1)
    nx, ny, s_vals = sfunc.getFunctionParameters()
    _, _, k_vals = kfunc.getFunctionParameters()
    s_tab = np.array(s_vals).reshape((nx, ny), order='F')
    k_tab = np.array(k_vals).reshape((nx, ny), order='F')

    expected = [('A3', 'B2', 0.8, 5.0), ('A3', 'B3', 0.8, 5.0), ('A4', 'B5', 1.0, 7.0)]
    for li, lj, s, k in expected:
        ti, tj = rtype_of[li], rtype_of[lj]
        assert np.isclose(s_tab[ti, tj], s) and np.isclose(s_tab[tj, ti], s)
        assert np.isclose(k_tab[ti, tj], k) and np.isclose(k_tab[tj, ti], k)
    # one slimA role bound to two slimB roles -> two entries in its row
    assert np.count_nonzero(k_tab[rtype_of['A3']]) == 2
    # only the three (symmetric) pairs are non-zero
    assert np.isclose(s_tab.sum(), 2 * (0.8 + 0.8 + 1.0))
    assert np.isclose(k_tab.sum(), 2 * (5.0 + 5.0 + 7.0))

    # interaction group restricted to participating beads only
    assert force.getNumInteractionGroups() == 1
    g1, g2 = force.getInteractionGroupParameters(0)
    assert set(g1) == set(g2) == set(participating)
