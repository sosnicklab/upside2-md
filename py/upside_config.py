#!/usr/bin/env python
import numpy as np
import tables as tb
import sys,os
import _pickle as cPickle
from upside_nodes import *
from scipy.spatial.transform import Rotation

#---------------------------------------------------------------------------
#                     Predefined variables, types
#---------------------------------------------------------------------------

def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)

def bstring(string):
    return bytes(string, encoding="ascii")

three_letter_aa = dict(
        A='ALA', C='CYS', D='ASP', E='GLU',
        F='PHE', G='GLY', H='HIS', I='ILE',
        K='LYS', L='LEU', M='MET', N='ASN',
        P='PRO', Q='GLN', R='ARG', S='SER',
        T='THR', V='VAL', W='TRP', Y='TYR')

aa_num = dict([(k,i) for i,k in enumerate(sorted(three_letter_aa.values()))])
one_letter_aa = dict([(v,k) for k,v in three_letter_aa.items()])
one_letter_aa['CPR'] = 'P' # add entry for cis proline
deg=np.deg2rad(1)
default_filter = tb.Filters(complib='zlib', complevel=5, fletcher32=True)
n_bit_rotamer = 4

backbone_group4 = { 'ALA': 0,  'ARG': 0,  'ASN': 0,  'ASP': 0,
                    'CYS': 0,  'GLN': 0,  'GLU': 0,  'GLY': 1,
                    'HIS': 0,  'ILE': 0,  'LEU': 0,  'LYS': 0,
                    'MET': 0,  'PHE': 0,  'PRO': 2,  'SER': 0,
                    'THR': 0,  'TRP': 0,  'TYR': 0,  'VAL': 0  }

#---------------------------------------------------------------------------
#                            Utility functions
#---------------------------------------------------------------------------

def highlight_residues(name, fasta, residues_to_highlight):
    fasta_one_letter = [one_letter_aa[x] for x in fasta]
    residues_to_highlight = set(residues_to_highlight)
    print ('%s:  %s' % (name, ''.join((f.upper() if i in residues_to_highlight else f.lower()) for i,f in enumerate(fasta_one_letter))))

def vmag(x):
    assert x.shape[-1] == 3
    return np.sqrt(x[...,0]**2+x[...,1]**2+x[...,2]**2)

def create_array(grp, nm, obj=None):
    return t.create_earray(grp, nm, obj=obj, filters=default_filter)


def rotate_to_axis(init_vec, end_vec):
    """
    the rotation that transform the init_vec to end_vec
    basically the cross product gives the axis of the rotation, and the dot product gives the angle
    """

    # normalize the vectors
    init_vec_hat = init_vec / np.linalg.norm(init_vec)
    end_vec_hat = end_vec / np.linalg.norm(end_vec) 

    # compute the rotation axis
    rot_axis = np.cross(init_vec_hat, end_vec_hat)
    rot_axis_mag = np.linalg.norm(rot_axis)

    if rot_axis_mag == 0:
        if np.dot(init_vec_hat, end_vec_hat) > 0:
            # check if the init_vec and end_vec are already aligned
            return Rotation.from_matrix(np.eye(3))
        # anti-parallel: a half turn about any axis perpendicular to init_vec
        rot_axis = np.cross(init_vec_hat, np.eye(3)[np.argmin(np.abs(init_vec_hat))])

    # normalize the rotation axis
    rot_axis_hat = rot_axis/np.linalg.norm(rot_axis)

    # compute the rotation angle; the dot product of two unit vectors can round past +-1
    theta = np.arccos(np.clip(np.dot(init_vec_hat, end_vec_hat), -1., 1.))

    # construct the rotation using axis-angle representation
    rotation = Rotation.from_rotvec(rot_axis_hat*theta)

    return rotation


def apply_spatial_transformation(pos, spatial_tranform_table):
    fields = [ln.split() for ln in open(spatial_tranform_table, 'r')]
    header = 'resid1 resid2 axis_x axis_y axis_z offset_x offset_y offset_z'
    actual_header = [x.lower() for x in fields[0]]
    if actual_header != header.split():
        raise ValueError('First line of spatial transform table must be "%s" but is "%s"'
                %(header," ".join(actual_header)))
    if not all(len(f)==len(fields[0]) for f in fields):
        raise ValueError('Invalid format for spatial transform table')
    if len(fields) > 2:
        raise ValueError('the spatial transformation table can not be more than 2 lines')

    resid1, resid2 = np.array(fields[1][:2]).astype('int')
    axis_x, axis_y, axis_z, offset_x, offset_y, offset_z = np.array(fields[1][2:]).astype('float')
    assert resid1 != resid2, "please use different residues to specify the spatial transformation axis"
    CA1, CA2 = resid1*3 + 1, resid2*3 + 1  # the three-atom backbone, before any carbonyl O is inserted
    dist_12 = np.linalg.norm(pos[CA2]-pos[CA1])
    assert  dist_12 > 2, f"the chosen residues' Calphas have to be separated more than 2 angstrom! Right now it is {dist_12} angstrom."
    rotation = rotate_to_axis(pos[CA2]-pos[CA1], np.array([axis_x, axis_y, axis_z]))
    pos = rotation.apply(pos)
    pos += np.array([offset_x, offset_y, offset_z]) - (pos[CA1]+pos[CA2])/2
    return pos




# -------------------------------------
# build the random initial structure

def make_tab_matrices(phi, theta, bond_length):
    '''TAB matrices are torsion-angle-bond affine transformation matrices'''
    phi         = np.asarray(phi)
    theta       = np.asarray(theta)
    bond_length = np.asarray(bond_length)

    assert phi.shape == theta.shape == bond_length.shape
    r = np.zeros(phi.shape + (4,4), dtype=(phi+theta+bond_length).dtype)

    cp = np.cos(phi  ); sp = np.sin(phi  )
    ct = np.cos(theta); st = np.sin(theta)
    l  = bond_length

    r[...,0,0]=   -ct; r[...,0,1]=    -st; r[...,0,2]=   0; r[...,0,3]=   -l*ct;
    r[...,1,0]= cp*st; r[...,1,1]= -cp*ct; r[...,1,2]= -sp; r[...,1,3]= l*cp*st;
    r[...,2,0]= sp*st; r[...,2,1]= -sp*ct; r[...,2,2]=  cp; r[...,2,3]= l*sp*st;
    r[...,3,0]=     0; r[...,3,1]=      0; r[...,3,2]=   0; r[...,3,3]=       1;

    return r

def construct_equilibrium_structure(rama, angles, bond_lengths):
    assert rama.shape == angles.shape == bond_lengths.shape
    n_res = rama.shape[0]
    n_atom = 3*n_res
    assert rama.shape == (n_res,3)

    t = np.zeros(n_atom)
    a = angles.ravel()
    b = bond_lengths.ravel()

    t[3::3] = rama[:-1,1]
    t[4::3] = rama[:-1,2]
    t[5::3] = rama[1: ,0]

    transforms = make_tab_matrices(t,a,b)
    curr_affine = np.eye(4)
    pos = np.zeros((3*n_res,3))

    # right apply all transformations

    for i,mat in enumerate(transforms):
        curr_affine = np.dot(curr_affine, mat)
        pos[i] = curr_affine[:3,3]
    return pos


def random_initial_config(n_res):
    # a reasonable model where the chain grows obeying sensible angles and omegas
    rama    = np.random.random((n_res,3))*2*np.pi - np.pi
    angles  = np.zeros_like(rama)
    lengths = np.zeros_like(rama)

    rama[:,2] = np.pi   # all trans omega's

    angles[:,0] = 120.0*deg  # CA->C->N angle
    angles[:,1] = 120.0*deg  # C->N->CA angle
    angles[:,2] = 109.5*deg  # N->CA->C angle

    lengths[:,0] = 1.300  # C->N bond
    lengths[:,1] = 1.453  # N->CA bond
    lengths[:,2] = 1.526  # CA->C bond
    return construct_equilibrium_structure(rama, angles, lengths)
#-------------------------------------

def read_fasta(file_obj):
    ''' The residue types and, per residue, whether the peptide bond before it is cis: a * before the residue's
    letter.  A cis proline is the residue type CPR, which has its own Ramachandran maps. '''
    lines = list(file_obj)
    assert lines[0][0] == '>'
    one_letter_seq = ''.join(x.strip().replace('\r','') for x in lines[1:])
    seq = []
    cis = []
    cis_state = False
    for a in one_letter_seq:
        if a == "*":
            cis_state = True
            continue
        seq.append('CPR' if cis_state and a == 'P' else three_letter_aa[a])
        cis.append(cis_state)
        cis_state = False
    return np.array(seq), np.array(cis)

def parse_segments(s):
    ''' Parse segments of the form 10-30,50-60 '''
    import argparse
    import re

    if re.match('^([0-9]+(-[0-9]+)?)(,[0-9]+(-[0-9]+)?)*$', s) is None:
        raise argparse.ArgumentTypeError('segments must be of the form 10-30,45,72-76 or similar')

    def parse_seg(x):
        atoms = x.split('-')
        if len(atoms) == 1:
            return np.array([int(atoms[0])])
        elif len(atoms) == 2:
            if int(atoms[1]) < int(atoms[0]):
                raise argparse.ArgumentTypeError('segment %s runs backwards' % x)
            return np.arange(int(atoms[0]),1+int(atoms[1]))  # inclusive on both ends
        else:
            raise RuntimeError('the impossible happened.  oops.')

    ints = np.concatenate([parse_seg(a) for a in s.split(',')])
    ints = np.array(sorted(set(ints)))   # remove duplicates and sort
    return ints


def chain_endpts(n_res, chain_first_residue, i):
    n_chains = chain_first_residue.size+1
    if i == 0:
        first_res = 0
        next_first_res = chain_first_residue[i]
    elif i == n_chains-1:
        first_res = chain_first_residue[i-1]
        next_first_res = n_res
    else:
        first_res = chain_first_residue[i-1]
        next_first_res = chain_first_residue[i]

    return first_res, next_first_res

def sequence_id(residue, chain_first_residue):
    # the key by which every pair list excludes sequence neighbours (up.md 6): the residue number plus 2 per chain
    # break before it, so residues across a break lie 3 or more apart, beyond every node's window (2 at most)
    residue = np.asarray(residue, dtype='i')
    return residue + 2*np.searchsorted(chain_first_residue, residue, side='right')

# The atom layout of pos (up.md 5): N, CA and C of residue i at 3i, 3i+1 and 3i+2, with the carbonyl O at 4i+3 as
# well when --integrated-o makes it a degree of freedom.  Every writer takes its atom indices from here.
atoms_per_res = 3
O_BOND_LENGTH = 1.24

# The node that supplies the H-bond sites; --integrated-o swaps it for the one that reads the O out of pos
hbond_node_name = 'infer_H_O'

def atom_N (res): return atoms_per_res*np.asarray(res) + 0
def atom_CA(res): return atoms_per_res*np.asarray(res) + 1
def atom_C (res): return atoms_per_res*np.asarray(res) + 2
def atom_O (res): return atoms_per_res*np.asarray(res) + 3

def insert_carbonyl_O(pos):
    # The O rows of a four-atom layout, placed where infer_H_O places them so the config starts at the three-atom
    # energy.  The last residue of each chain has no next N: its O goes in the N-CA-C plane at the same 120 degrees
    # from CA-C, on the far side from N, which is where its springs put it and leaves its azimuth free.
    assert pos.shape[0] % 3 == 0
    pos = np.asarray(pos, dtype='f8')
    n_res = pos.shape[0]//3
    N, CA, C = pos[0::3], pos[1::3], pos[2::3]
    def unit(v): return v/np.linalg.norm(v, axis=-1, keepdims=True)

    chain_last = np.array(sorted(set(int(i) for i in chain_first_residue) | {n_res}), dtype='i') - 1
    last = np.zeros(n_res, dtype=bool)
    last[chain_last] = True

    a = unit(CA-C)
    d = np.zeros((n_res,3))
    inner = np.where(~last)[0]
    d[inner] = -unit(a[inner] + unit(N[inner+1]-C[inner]))
    b = N[last] - CA[last]
    perp = b - (b*a[last]).sum(-1, keepdims=True)*a[last]
    d[last] = np.cos(120.*deg)*a[last] - np.sin(120.*deg)*unit(perp)

    out = np.zeros((4*n_res, 3))
    out[0::4], out[1::4], out[2::4] = N, CA, C
    out[3::4] = C + O_BOND_LENGTH*d
    return out

def find_multichain_terms(ids, chain_starts):
    assert len(ids.shape) == 2
    chain_starts = np.array(chain_starts, dtype='i')
    assert len(chain_starts.shape) == 1
    chain_num = (ids[:][:,:,None] >= chain_starts[None,None,:]).sum(axis=-1)
    multichain = np.array([len(set(x)) <= 1 for x in chain_num])
    return multichain

#---------------------------------------------------------------------------
#                                CoordNodes
#---------------------------------------------------------------------------

def write_affine_alignment(n_res):
    grp = t.create_group(potential, 'affine_alignment')
    grp._v_attrs.arguments = np.array([b'pos'])

    ref_geom = np.zeros((n_res,3,3))
    ref_geom[:,0] = (-1.19280531, -0.83127186, 0.)  # N
    ref_geom[:,1] = ( 0.,          0.,         0.)  # CA
    ref_geom[:,2] = ( 1.25222632, -0.87268266, 0.)  # C
    ref_geom -= ref_geom.mean(axis=1)[:,None]

    res = np.arange(n_res)
    N, CA, C = atom_N(res), atom_CA(res), atom_C(res)

    atoms = np.column_stack((N,CA,C))
    create_array(grp, 'atoms', obj=atoms)
    create_array(grp, 'ref_geom', obj=ref_geom)

def hbond_residues(fasta, excluded_residues):
    # Donor i is placed from C(i-1), N(i), CA(i) and acceptor i from CA(i), C(i), N(i+1), so neither may span a
    # chain break.  Proline is not a donor since it has no NH.
    n_res = len(fasta)
    starts = set(int(i) for i in chain_first_residue)
    donors    = np.array([i for i in range(n_res)
                          if i>0 and i not in starts and i not in excluded_residues and fasta[i]!='PRO'])
    acceptors = np.array([i for i in range(n_res)
                          if i<n_res-1 and i+1 not in starts and i not in excluded_residues])
    return donors, acceptors

def write_infer_H_O(fasta, excluded_residues):
    donor_residues, acceptor_residues = hbond_residues(fasta, excluded_residues)

    print()
    print ('hbond, %i donors, %i acceptors in sequence' % (len(donor_residues), len(acceptor_residues)))

    H_bond_length = 0.88
    O_bond_length = O_BOND_LENGTH

    grp = t.create_group(potential, 'infer_H_O')
    grp._v_attrs.arguments = np.array([b'pos'])

    donors    = t.create_group(grp, 'donors')
    acceptors = t.create_group(grp, 'acceptors')

    create_array(donors,    'residue', obj=donor_residues)
    create_array(acceptors, 'residue', obj=acceptor_residues)

    create_array(donors,    'bond_length', obj=H_bond_length*np.ones(len(   donor_residues)))
    create_array(acceptors, 'bond_length', obj=O_bond_length*np.ones(len(acceptor_residues)))

    d_id = np.column_stack((atom_C(donor_residues-1), atom_N(donor_residues), atom_CA(donor_residues)))
    a_id = np.column_stack((atom_CA(acceptor_residues), atom_C(acceptor_residues), atom_N(acceptor_residues+1)))
    create_array(donors,    'id', obj=d_id)
    create_array(acceptors, 'id', obj=a_id)

def write_infer_H_read_O(fasta, excluded_residues):
    # The same sites with the carbonyl O integrated: the H is still placed from the backbone, while an acceptor
    # names its carbonyl C and its O and the node reads the position and the C=O direction from pos.
    donor_residues, acceptor_residues = hbond_residues(fasta, excluded_residues)

    print()
    print ('hbond, %i donors, %i acceptors in sequence, O integrated' % (len(donor_residues), len(acceptor_residues)))

    grp = t.create_group(potential, 'infer_H_read_O')
    grp._v_attrs.arguments = np.array([b'pos'])

    donors    = t.create_group(grp, 'donors')
    acceptors = t.create_group(grp, 'acceptors')

    create_array(donors,    'residue', obj=donor_residues)
    create_array(acceptors, 'residue', obj=acceptor_residues)

    create_array(donors,    'bond_length', obj=0.88*np.ones(len(donor_residues)))

    create_array(donors,    'id', obj=np.column_stack((
        atom_C(donor_residues-1), atom_N(donor_residues), atom_CA(donor_residues))))
    create_array(acceptors, 'id', obj=np.column_stack((
        atom_C(acceptor_residues), atom_O(acceptor_residues))))

def write_weighted_pos(sc_node_name, pl_node_name): 
    # Bring position and probability together for the side chains
    wgrp = t.create_group(potential, 'weighted_pos')
    wgrp._v_attrs.arguments = np.array([bstring(sc_node_name), bstring(pl_node_name)])
    sc_node = t.get_node(t.root.input.potential, sc_node_name)
    n_sc = sc_node.affine_residue.shape[0]
    create_array(wgrp, 'index_pos',   np.arange(n_sc))
    create_array(wgrp, 'index_weight', np.arange(n_sc))

def write_CB(fasta):
    # Place CB
    pgrp = t.create_group(potential, 'placement_fixed_point_only_CB')
    pgrp._v_attrs.arguments = np.array([b'affine_alignment'])
    ref_pos = np.zeros((4,3))
    ref_pos[0] = (-1.19280531, -0.83127186,  0.)        # N
    ref_pos[1] = ( 0.,          0.,          0.)        # CA
    ref_pos[2] = ( 1.25222632, -0.87268266,  0.)        # C
    ref_pos[3] = ( 0.,          0.94375626,  1.2068012) # CB
    ref_pos -= ref_pos[:3].mean(axis=0,keepdims=1)

    placement_data = np.zeros((1,3))
    placement_data[0,0:3] = ref_pos[3]

    create_array(pgrp, 'affine_residue',  np.arange(len(fasta)))
    create_array(pgrp, 'layer_index',     np.zeros(len(fasta),dtype='i'))
    create_array(pgrp, 'placement_data',  placement_data)

def write_rama_coord2():
    n_res = n_atom//atoms_per_res
    res = np.arange(n_res)
    prev_C, N, CA, C, next_N = atom_C(res-1), atom_N(res), atom_CA(res), atom_C(res), atom_N(res+1)
    prev_C[0]  = -1  # the first residue has no previous C
    next_N[-1] = -1  # and the last no next N
    id1 = np.column_stack((prev_C,N,CA,C))
    id2 = np.column_stack((N,CA,C,next_N))
    id3 = np.column_stack((prev_C,N,CA,C,next_N))

    if n_chains > 1:
        multichain_locs = (1-find_multichain_terms(id3, chain_starts)).nonzero()[0]
        print ()
        print ('Editing %s (%i rows)' %('rama_coord', len(multichain_locs)))
        for loc in multichain_locs:
            ids = id3[loc]
            assert ids.shape == (5,)
            chain_num = (ids[:,None]>=chain_starts).sum(axis=-1)
            if not (chain_num[1] == chain_num[2] == chain_num[3] and (chain_num[0]==chain_num[1] or chain_num[3]==chain_num[4])): 
                raise ValueError("Weird rama_coord %i, unable to proceed" % loc)

            if chain_num[0]==chain_num[1]: 
                id3[loc,4] = -1  # cut psi
                id2[loc,3] = -1  # cut psi
            else: 
                id3[loc,0] = -1  # cut phi
                id1[loc,0] = -1  # cut phi

    phi_grp = t.create_group(potential, 'Dihedral_phi')
    phi_grp._v_attrs.arguments = np.array([b'pos'])
    create_array(phi_grp, 'id', obj=id1)

    psi_grp = t.create_group(potential, 'Dihedral_psi')
    psi_grp._v_attrs.arguments = np.array([b'pos'])
    create_array(psi_grp, 'id', obj=id2)

    grp = t.create_group(potential, 'rama_coord')
    grp._v_attrs.arguments = np.array([b'Dihedral_phi', b'Dihedral_psi'])
    create_array(grp, 'index_pos1', np.arange(id1.shape[0]))
    create_array(grp, 'index_pos2', np.arange(id2.shape[0]))
    create_array(grp, 'id', id3)

#---------------------------------------------------------------------------
#                               Bonded terms
#---------------------------------------------------------------------------

# write dist_spring potential
def write_dist_spring(args):
    # create a linear chain
    dgrp = t.create_group(potential, 'Distance3D')
    dgrp._v_attrs.arguments = np.array([b'pos', b'pos'])

    n_res = n_atom//atoms_per_res
    rows = []
    for r in range(n_res):
        rows.append((atom_N(r),  atom_CA(r), 1.453))          # N->CA
        rows.append((atom_CA(r), atom_C(r),  1.526))          # CA->C
        if r+1 < n_res:
            rows.append((atom_C(r), atom_N(r+1), 1.300))      # C->N of the next residue
        if atoms_per_res == 4:
            rows.append((atom_C(r), atom_O(r), O_BOND_LENGTH))  # the carbonyl C=O
    id = np.array([(a,b) for a,b,d in rows])
    equil_dist = np.array([d for a,b,d in rows])

    if n_chains > 1:
        between_chain = find_multichain_terms(id, chain_starts)
        ndx = np.where(between_chain)[0]
        id = id[ndx]
        equil_dist = equil_dist[ndx]
    create_array(dgrp, 'id', obj=id)

    grp = t.create_group(potential, 'Spring_bond')
    grp._v_attrs.arguments = np.array([b'Distance3D'])
    grp._v_attrs.integrator_level = 0
    grp._v_attrs.dim1 = 0
    grp._v_attrs.pbc  = 0
    grp._v_attrs.box_len  = 0

    spring_const = args.bond_stiffness*np.ones(id.shape[0])
    create_array(grp, 'id',           obj=np.arange(id.shape[0]))
    create_array(grp, 'equil_dist',   obj=equil_dist)
    create_array(grp, 'spring_const', obj=spring_const)

def write_angle_spring(args):

    agrp = t.create_group(potential, 'Angle')
    agrp._v_attrs.arguments = np.array([b'pos'])
    n_res = n_atom//atoms_per_res
    rows = []
    for r in range(n_res):
        rows.append((atom_N(r), atom_C(r), atom_CA(r), np.cos(109.5*deg), args.angle_stiffness))      # N->CA->C
        if r+1 < n_res:
            rows.append((atom_CA(r), atom_N(r+1), atom_C(r),    np.cos(120.0*deg), args.angle_stiffness))  # CA->C->N
            rows.append((atom_C(r), atom_CA(r+1), atom_N(r+1),  np.cos(120.0*deg), args.angle_stiffness))  # C->N->CA
        if atoms_per_res == 4:
            rows.append((atom_CA(r), atom_O(r), atom_C(r), np.cos(120.0*deg), args.o_angle_stiffness))     # CA->C->O
            if r+1 < n_res:
                rows.append((atom_O(r), atom_N(r+1), atom_C(r), np.cos(120.0*deg), args.o_angle_stiffness))  # O->C->N
    id = np.array([x[:3] for x in rows])
    equil_angles = np.array([x[3] for x in rows])
    stiffness    = np.array([x[4] for x in rows])

    if n_chains > 1:
        between_chain = find_multichain_terms(id, chain_starts)
        ndx = np.where(between_chain)[0]
        id  = id[ndx]
        equil_angles = equil_angles[ndx]
        stiffness    = stiffness[ndx]
    create_array(agrp, 'id', obj=id)

    grp = t.create_group(potential, 'Spring_angle')
    grp._v_attrs.arguments = np.array([b'Angle'])
    grp._v_attrs.integrator_level = 0
    grp._v_attrs.dim1 = 0
    grp._v_attrs.pbc  = 0
    grp._v_attrs.box_len  = 0

    create_array(grp, 'id',           obj=np.arange(id.shape[0]))
    create_array(grp, 'equil_dist',   obj=equil_angles)
    create_array(grp, 'spring_const', obj=stiffness)

def write_omega_spring1(args, cis):
    # this is primarily used for omega bonds
    dgrp = t.create_group(potential, 'Dihedral_omega')
    dgrp._v_attrs.arguments = np.array([b'pos'])

    res = np.arange(n_atom//atoms_per_res - 1)
    id = np.column_stack((atom_CA(res), atom_C(res), atom_N(res+1), atom_CA(res+1)))
    ndx = np.arange(id.shape[0])
    if n_chains > 1:
        between_chain = find_multichain_terms(id, chain_starts)
        ndx = np.where(between_chain)[0]
        id  = id[ndx]
    create_array(dgrp, 'id', obj=id)

    grp = t.create_group(potential, 'Spring_omega')
    grp._v_attrs.arguments = np.array([b'Dihedral_omega'])
    grp._v_attrs.integrator_level = 0
    grp._v_attrs.dim1 = 0
    grp._v_attrs.pbc  = 1
    grp._v_attrs.box_len  = np.pi*2
    target_angle = np.where(cis[1:], 0.*deg, 180.*deg)
    create_array(grp, 'id',           obj=np.arange(id.shape[0]))
    create_array(grp, 'equil_dist',   obj=target_angle[ndx])
    create_array(grp, 'spring_const', obj=args.omega_stiffness*np.ones(id.shape[0]))

def write_o_planarity_spring(args):
    # The carbonyl O in the plane of CA, C and the next N.  The dihedral about the C-N bond between the O and the CA
    # is exactly pi wherever infer_H_O would place the O, whatever the backbone geometry is, so this term and the
    # CA-C-O and O-C-N angles put their minimum at that placement.
    n_res = n_atom//atoms_per_res
    res = np.arange(n_res-1)
    id = np.column_stack((atom_O(res), atom_C(res), atom_N(res+1), atom_CA(res)))

    if n_chains > 1:
        id = id[np.where(find_multichain_terms(id, chain_starts))[0]]

    dgrp = t.create_group(potential, 'Dihedral_oop')
    dgrp._v_attrs.arguments = np.array([b'pos'])
    create_array(dgrp, 'id', obj=id)

    grp = t.create_group(potential, 'Spring_oop')
    grp._v_attrs.arguments = np.array([b'Dihedral_oop'])
    grp._v_attrs.integrator_level = 0
    grp._v_attrs.dim1 = 0
    grp._v_attrs.pbc  = 1
    grp._v_attrs.box_len  = np.pi*2
    create_array(grp, 'id',           obj=np.arange(id.shape[0]))
    create_array(grp, 'equil_dist',   obj=np.pi*np.ones(id.shape[0]))
    create_array(grp, 'spring_const', obj=args.o_planarity_stiffness*np.ones(id.shape[0]))

def read_pro_state_file(parser, pro_state_file, seq):
    # the switching prolines sorted by residue (0 is the first residue), with their energy, k and width
    n_res = len(seq)
    fields = [ln.split() for ln in open(pro_state_file)]
    header_fields = 'residue energy k width'.split()
    if [x.lower() for x in fields[0]] != header_fields:
        parser.error('First line of restraint table must be "%s"'%(" ".join(header_fields)))
    if not all(len(f)==len(header_fields) for f in fields):
        parser.error('Invalid format for restraint file')

    rows = sorted((int(f[0]), float(f[1]), float(f[2]), float(f[3])) for f in fields[1:])
    pro_res_id = np.array([r[0] for r in rows], dtype=int)
    energy     = np.array([r[1] for r in rows])  # the height from the trans state to the transition state
    k          = np.array([r[2] for r in rows])  # k*energy is the height from the cis state to the transition state
    width      = np.array([r[3] for r in rows])  # compact_sigmoid cuts off at angle +/- width (degree)

    msg = 'Double wall energy specified for residue %i (zero is first residue) but there are only %i residues in the FASTA'
    for r in pro_res_id:
        if not (0 <= r < n_res): raise ValueError(msg % (r, n_res))
        if r == 0 or r in chain_first_residue:
            raise ValueError('Residue %i starts a chain, so it has no omega to switch between trans and cis' % r)
        if seq[r] not in ('PRO', 'CPR'):
            raise ValueError('Residue %i is %s, not a proline, so it cannot switch between trans and cis' % (r, seq[r]))
    if len(set(pro_res_id)) != len(pro_res_id): raise ValueError('A residue appears twice in %s' % pro_state_file)
    if np.any(width <= 0.): raise ValueError('Cannot have negative width value')
    # each of the four sigmoid windows spans 90 degrees, so the double wall is continuous only while the
    # sigmoid reaches its plateau inside its window
    if np.any(width > 45.): raise ValueError('The width of the trans-cis wall cannot exceed 45 degrees')
    return pro_res_id, energy, k, width

def write_omega_spring2(parser, args, fasta_seq, cis, pro_state_file):

    n_res = len(fasta_seq)
    pro_res_id, energy, k, width = read_pro_state_file(parser, pro_state_file, fasta_seq)
    n_pro = len(pro_res_id)

    highlight_residues('residues that participate in any double wall potential in uppercase', fasta_seq, pro_res_id.ravel())
    # 0-based indexing sometimes trips up users, so give them a quick check
    S = 1/(width*deg)

    ndx1 = pro_res_id*1
    ndx0 = []
    for n in range(n_res):
        if not (n in ndx1):
            ndx0.append(n)
    ndx0 = np.array(ndx0)

    # this is primarily used for omega bonds
    res = np.arange(n_atom//atoms_per_res - 1)
    id = np.column_stack((atom_CA(res), atom_C(res), atom_N(res+1), atom_CA(res+1)))
    if n_chains > 1:
        between_chain = find_multichain_terms(id, chain_starts)
        ndx = np.where(between_chain)[0]
        id  = id[ndx]

    id0 = []
    id1 = []
    target_angle = []
    for i,ii in enumerate(id):
        rid = (ii[3]-1)//atoms_per_res
        if rid in ndx0:
            id0.append(id[i])
            target_angle.append(0.*deg if cis[rid] else 180.*deg)
        if rid in ndx1:
            id1.append(id[i])
    id0 = np.array(id0)
    id1 = np.array(id1)
    target_angle = np.array(target_angle)

    dgrp = t.create_group(potential, 'Dihedral_omega')
    dgrp._v_attrs.arguments = np.array([b'pos'])
    create_array(dgrp, 'id', obj=id0)

    grp = t.create_group(potential, 'Spring_omega')
    grp._v_attrs.arguments = np.array([b'Dihedral_omega'])
    grp._v_attrs.integrator_level = 0
    grp._v_attrs.dim1 = 0
    grp._v_attrs.pbc  = 1
    grp._v_attrs.box_len  = np.pi*2
    create_array(grp, 'id',           obj=np.arange(id0.shape[0]))
    create_array(grp, 'equil_dist',   obj=target_angle)
    create_array(grp, 'spring_const', obj=args.omega_stiffness*np.ones(id0.shape[0]))

    dgrp = t.create_group(potential, 'Dihedral_OmegaTransCis')
    dgrp._v_attrs.arguments = np.array([b'pos'])
    create_array(dgrp, 'id', obj=id1)

    one = np.ones(n_pro)
    ids = np.arange(n_pro)
    border = np.linspace(-np.pi, np.pi, 9)
    a = [ energy, energy*(1.-k),    energy, energy*0. ]
    b = [-energy,      energy*k, -energy*k, energy    ]
    node_name = ['trans1', 'cis0', 'cis1', 'trans0']
    for si in range(4):
        grp = t.create_group(potential, 'SigmoidEnergy_{}'.format(node_name[si]))
        grp._v_attrs.arguments = np.array([b'Dihedral_OmegaTransCis'])
        grp._v_attrs.integrator_level = 0
        grp._v_attrs.dim1 = 0
        create_array( grp, 'id',  obj = ids                )
        create_array( grp, 'a',   obj = a[si]              )
        create_array( grp, 'b',   obj = b[si]              )
        create_array( grp, 'c',   obj = one*border[si*2+1] )
        create_array( grp, 's',   obj = S                  )
        create_array( grp, 'min', obj = one*border[si*2]   )
        create_array( grp, 'max', obj = one*border[si*2+2] )

#---------------------------------------------------------------------------
#                               RAMA
#---------------------------------------------------------------------------

def mixture_potential(weights, potentials):
    ''' potentials must be normalized to the same value, preferably 1 '''
    potentials = np.array(potentials)
    assert len(weights) == len(potentials)
    weights = np.array(weights)
    weights = weights / weights.sum(axis=0)

    # ensure that we broadcast correctly against the potential
    weight_broadcast_shape = weights.shape + (1,)*(len(potentials.shape)-len(weights.shape))
    weights = weights.reshape(weight_broadcast_shape)

    potentials = potentials - np.log(weights)

    min_pot = potentials.min(axis=0)
    return min_pot - np.log(np.exp(min_pot-potentials).sum(axis=0))

def read_rama_maps_and_weights(seq, rama_group, mode='mixture', allow_CPR=True, chain_first_residue=()):
    assert mode in ['mixture', 'product']
    restype = rama_group._v_attrs.restype
    dirtype = rama_group._v_attrs.dir

    if type(restype[0]) == str:
        ridx_dict = dict([(x,i) for i,x in enumerate(restype)])
    else:
        ridx_dict = dict([(x.decode('utf-8'),i) for i,x in enumerate(restype)])
    if type(restype[0]) == str:
        didx = dict([(x,i) for i,x in enumerate(dirtype)])
    else:
        didx = dict([(x.decode('utf-8'),i) for i,x in enumerate(dirtype)])
    ridx = lambda resname, keep_cpr=True: (ridx_dict[resname] if resname!='CPR' or keep_cpr else ridx_dict['PRO'])

    dimer_pot    = rama_group.dimer_pot[:]
    dimer_weight = rama_group.dimer_weight[:]

    assert len(seq) >= 3   # avoid bugs

    # cis-proline is only CPR when it is the central residue, otherwise just use PRO

    V = lambda r,d,n: dimer_pot   [ridx(r,allow_CPR), didx[d], ridx(n,False)]
    W = lambda r,d,n: dimer_weight[ridx(r,allow_CPR), didx[d], ridx(n,False)]

    pots    = np.zeros((len(seq), dimer_pot.shape[-2], dimer_pot.shape[-1]), dtype='f4')
    weights = np.zeros((len(seq),),dtype='f4')

    # the first and last residue of each chain see only their neighbour within the chain
    first = set([0]) | set(int(i) for i in chain_first_residue)
    last  = set([len(seq)-1]) | set(int(i)-1 for i in chain_first_residue)
    if first & last: raise ValueError('chains of a single residue are not supported')

    for i,c in enumerate(seq):
        if i in first:
            pots[i]    = V(c,'right',seq[i+1])
            weights[i] = W(c,'right',seq[i+1])
            continue
        if i in last:
            pots[i]    = V(c,'left',seq[i-1])
            weights[i] = W(c,'left',seq[i-1])
            continue
        l,r = seq[i-1], seq[i+1]
        if   mode == 'product':
            pots[i]    = V(c,'left',l) + V(c,'right',r) - V(c,'right','ALL')
            weights[i] = 0.5*(W(c,'left',l) + W(c,'right',r))  # always just average weights
        elif mode == 'mixture':
            # it's a little sticky to figure out what the mixing proportions should be
            # there is basically a one-sided vs two-sided problem (what if we terminate a sheet?)
            # I am going with one interpretation that may not be right
            pots[i]    = mixture_potential([W(c,'left',l), W(c,'right',r)], [V(c,'left',l), V(c,'right',r)])
            weights[i] = 0.5*(W(c,'left',l) + W(c,'right',r))
        else:
            raise RuntimeError('impossible')

    # Ensure normalization
    pots -= -np.log(np.exp(-1.0*pots).sum(axis=(-2,-1), keepdims=1))

    return pots, weights

def read_weighted_maps(seq, rama_library_h5, sheet_mixing=None, mode='mixture', chain_first_residue=()):
    with tb.open_file(rama_library_h5) as tr:
        coil_pots, coil_weights = read_rama_maps_and_weights(seq, tr.root.coil, mode=mode,
                                                             chain_first_residue=chain_first_residue)

        if sheet_mixing is None:
            return coil_pots
        else:
            sheet_pots, sheet_weights = read_rama_maps_and_weights(seq, tr.root.sheet, allow_CPR=False,
                                                                   chain_first_residue=chain_first_residue)
            return mixture_potential([coil_weights, sheet_weights*np.exp(-sheet_mixing)],
                                     [coil_pots,    sheet_pots])

def write_rama_map_pot(seq, rama_library_h5, sheet_mixing_energy=None, secstr_bias='', mode='mixture', param_deriv=False):
    grp = t.create_group(potential, 'rama_map_pot')
    grp._v_attrs.arguments = np.array([b'rama_coord'])
    grp._v_attrs.integrator_level = 0

    # create a sheet array for all the residures
    with tb.open_file(rama_library_h5) as tr:
        sheet_restype    = tr.root.sheet._v_attrs.restype
        sheet_rid_dict   = dict([(x,i) for i,x in enumerate(sheet_restype)])

    sheet_rids = np.array([sheet_rid_dict["PRO" if s == "CPR" else s] for s in seq])

    if sheet_mixing_energy:
        sheet_mixing_values = np.loadtxt(sheet_mixing_energy)
        assert sheet_mixing_values.size == len(sheet_restype)
        sheet = sheet_mixing_values[sheet_rids]
    else:
        sheet = None  # coil maps only

    rama_pot   = read_weighted_maps(seq, rama_library_h5, sheet, mode, chain_first_residue)

    # support finite differencing for potential derivative
    if param_deriv:
        if sheet is None: raise ValueError('--rama-param-deriv requires --rama-sheet-mixing-energy')
        eps = 5e-4
        grp._v_attrs.restype   = sheet_restype
        grp._v_attrs.sheet_eps = eps
        for s in sheet_restype:

            if s == "PRO":
                if (s not in seq) and ("CPR" not in seq):
                    continue
            else:
                if s not in seq:
                    continue

            rid = sheet_rid_dict[s]

            more_sheet = sheet.copy()
            more_sheet[sheet_rids == rid] += eps
            less_sheet = sheet.copy()
            less_sheet[sheet_rids == rid] -= eps
            create_array(grp, 'more_sheet_rama_pot_'+s, read_weighted_maps(seq, rama_library_h5, more_sheet, mode, chain_first_residue))
            create_array(grp, 'less_sheet_rama_pot_'+s, read_weighted_maps(seq, rama_library_h5, less_sheet, mode, chain_first_residue))
 
    if secstr_bias:
        assert len(rama_pot.shape) == 3
        phi = np.linspace(-np.pi,np.pi,rama_pot.shape[1],endpoint=False)[:,None]
        psi = np.linspace(-np.pi,np.pi,rama_pot.shape[2],endpoint=False)[None,:]
        def window(angle, lo, hi):
            # 1 on the arc from lo to hi and 0 off it, with 10 degree edges, summed over the arc's periodic images
            # so that it is periodic in the angle
            edge = lambda a, b: 1./(1.+np.exp(-(b-a)/(10.*deg)))
            return sum(edge(lo, angle+n*2.*np.pi) * edge(angle+n*2.*np.pi, hi) for n in (-1, 0, 1))

        # phi < 0 continued past +-180 to +120, the empty gap between beta and alpha_L, so the beta region, which
        # crosses +-180, is biased whole
        phi_window = window(phi, -240.*deg, 0.*deg)
        helical_basin = phi_window * window(psi, -100.*deg, 50.*deg)
        sheet_basin   = phi_window * (1. - window(psi, -100.*deg, 50.*deg))

        f = (ln.split() for ln in open(secstr_bias))
        assert next(f) == 'residue secstr energy'.split()
        for residue,secstr,energy in f:
            residue = int(residue)
            energy = float(energy)
            if not (0 <= residue < len(seq)):
                raise ValueError('secstr bias specified for residue %i (zero is first residue) but there are only %i residues in the FASTA' % (residue, len(seq)))

            if secstr == 'helix':
                rama_pot[residue] += energy * helical_basin
            elif secstr == 'sheet':
                rama_pot[residue] += energy *   sheet_basin
            else:
                raise ValueError('secstr in secstr-bias file must be helix or sheet')

    # let's remove the average energy from each Rama map
    # so that the Rama potential emphasizes its variation

    rama_pot -= (rama_pot*np.exp(-rama_pot)).sum(axis=(-2,-1),keepdims=1)

    create_array(grp, 'residue_id',   obj=np.arange(len(seq)))
    create_array(grp, 'rama_map_id',  obj=np.arange(rama_pot.shape[0]))
    create_array(grp, 'rama_map_id_all',  obj=np.arange(rama_pot.shape[0]))
    create_array(grp, 'rama_pot',     obj=rama_pot)

def write_rama_map_pot2(parser, seq, rama_library_h5, pro_state_file, sheet_mixing_energy=None, mode='mixture' ):

    n_res = len(seq)
    seq_new = np.array(seq)
    pro_res_id = read_pro_state_file(parser, pro_state_file, seq)[0]

    state_list = ["PRO", "CPR"]
    for pr in pro_res_id:
        seq_new[pr] = state_list[0]

    # create a sheet array for all the residures
    with tb.open_file(rama_library_h5) as tr:
        sheet_restype  = tr.root.sheet._v_attrs.restype
        sheet_rid_dict = dict([(x,i) for i,x in enumerate(sheet_restype)])

    if sheet_mixing_energy:
        sheet_mixing_values = np.loadtxt(sheet_mixing_energy)
        assert sheet_mixing_values.size == len(sheet_restype)
        sheet = sheet_mixing_values[[sheet_rid_dict["PRO" if s == "CPR" else s] for s in seq_new]]
    else:
        sheet = None  # coil maps only

    rama_pot   = read_weighted_maps(seq_new, rama_library_h5, sheet, mode, chain_first_residue)
    rama_pot  -= (rama_pot*np.exp(-rama_pot)).sum(axis=(-2,-1),keepdims=1)

    seq_new2 = seq_new.copy()
    for i,r in enumerate(pro_res_id):
        seq_new2[r] = state_list[1]

    ndx1 = pro_res_id*1
    ndx0 = []
    for n in range(n_res):
        if not (n in ndx1):
            ndx0.append(n)
    ndx0 = np.array(ndx0)

    grp = t.create_group( potential, 'rama_map_pot' )
    grp._v_attrs.arguments = np.array([b'rama_coord'])
    grp._v_attrs.integrator_level = 0
    create_array(grp, 'residue_id',      obj=np.arange(n_res)[ndx0])
    create_array(grp, 'rama_map_id',     obj=np.arange(rama_pot.shape[0])[ndx0])
    create_array(grp, 'rama_map_id_all', obj=np.arange(rama_pot.shape[0]))
    create_array(grp, 'rama_pot',        obj=rama_pot)

    rama_pot_trans  = read_weighted_maps(seq_new, rama_library_h5, sheet, mode, chain_first_residue)
    rama_pot_trans -= (rama_pot_trans*np.exp(-rama_pot_trans)).sum(axis=(-2,-1),keepdims=1)
    rama_pot_cis    = read_weighted_maps(seq_new2, rama_library_h5, sheet, mode, chain_first_residue)
    rama_pot_cis   -= (rama_pot_cis*np.exp(-rama_pot_cis)).sum(axis=(-2,-1),keepdims=1)

    grp = t.create_group(potential, 'SigmoidCoord_trans1')
    grp._v_attrs.arguments = np.array([b'Dihedral_OmegaTransCis'])
    grp._v_attrs.dim1 = 0
    create_array(grp, 'id',   obj=np.arange(ndx1.size))
    create_array(grp, 'c',    obj=np.ones(ndx1.size)*-0.5*np.pi)
    create_array(grp, 's',    obj=np.ones(ndx1.size)*3.0/np.pi)
    create_array(grp, 'sign', obj=np.ones(ndx1.size))

    grp = t.create_group(potential, 'SigmoidCoord_trans2')
    grp._v_attrs.arguments = np.array([b'Dihedral_OmegaTransCis'])
    grp._v_attrs.dim1 = 0
    create_array(grp, 'id',   obj=np.arange(ndx1.size))
    create_array(grp, 'c',    obj=np.ones(ndx1.size)*0.5*np.pi)
    create_array(grp, 's',    obj=np.ones(ndx1.size)*3.0/np.pi)
    create_array(grp, 'sign', obj=np.ones(ndx1.size)*-1.)

    grp = t.create_group(potential, 'Add_lambda_trans')
    grp._v_attrs.arguments = np.array([b'SigmoidCoord_trans1', b'SigmoidCoord_trans2'])
    grp._v_attrs.n_dim = 1
    grp._v_attrs.n_size = ndx1.size
    create_array(grp, 'dim1',    obj=np.array([0]))
    create_array(grp, 'dim2',    obj=np.array([0]))
    create_array(grp, 'id_pos1', obj=np.arange(ndx1.size))
    create_array(grp, 'id_pos2', obj=np.arange(ndx1.size))
    create_array(grp, 'id1_out', obj=np.arange(ndx1.size))
    create_array(grp, 'id2_out', obj=np.arange(ndx1.size))

    grp = t.create_group(potential, 'SigmoidCoord_cis1')
    grp._v_attrs.arguments = np.array([b'Dihedral_OmegaTransCis'])
    grp._v_attrs.dim1 = 0
    create_array(grp, 'id',   obj=np.arange(ndx1.size))
    create_array(grp, 'c',    obj=np.ones(ndx1.size)*-0.5*np.pi)
    create_array(grp, 's',    obj=np.ones(ndx1.size)*3.0/np.pi)
    create_array(grp, 'sign', obj=np.ones(ndx1.size)*-1.)

    grp = t.create_group(potential, 'SigmoidCoord_cis2')
    grp._v_attrs.arguments = np.array([b'Dihedral_OmegaTransCis'])
    grp._v_attrs.dim1 = 0
    create_array(grp, 'id',   obj=np.arange(ndx1.size))
    create_array(grp, 'c',    obj=np.ones(ndx1.size)*0.5*np.pi)
    create_array(grp, 's',    obj=np.ones(ndx1.size)*3.0/np.pi)
    create_array(grp, 'sign', obj=np.ones(ndx1.size))

    grp = t.create_group(potential, 'Multiply_lambda_cis')
    grp._v_attrs.arguments = np.array([b'SigmoidCoord_cis1', b'SigmoidCoord_cis2'])
    grp._v_attrs.n_dim = 1
    grp._v_attrs.n_size = ndx1.size
    create_array(grp, 'dim1',    obj=np.array([0]))
    create_array(grp, 'dim2',    obj=np.array([0]))
    create_array(grp, 'id_pos1', obj=np.arange(ndx1.size))
    create_array(grp, 'id_pos2', obj=np.arange(ndx1.size))
    create_array(grp, 'id1_out', obj=np.arange(ndx1.size))
    create_array(grp, 'id2_out', obj=np.arange(ndx1.size))

    grp = t.create_group(potential, 'RamaMap2_trans')
    grp._v_attrs.arguments = np.array([b'rama_coord', b'Add_lambda_trans'])
    grp._v_attrs.integrator_level = 0
    create_array(grp, 'residue_id',   obj=np.arange(n_res)[ndx1])
    create_array(grp, 'rama_map_id',  obj=np.arange(n_res)[ndx1])
    create_array(grp, 'rama_pot',     obj=rama_pot_trans)

    grp = t.create_group(potential, 'RamaMap2_cis')
    grp._v_attrs.arguments = np.array([b'rama_coord', b'Multiply_lambda_cis'])
    grp._v_attrs.integrator_level = 0
    create_array(grp, 'residue_id',   obj=np.arange(n_res)[ndx1])
    create_array(grp, 'rama_map_id',  obj=np.arange(n_res)[ndx1])
    create_array(grp, 'rama_pot',     obj=rama_pot_cis)

#---------------------------------------------------------------------------
#                             pair interactions
#---------------------------------------------------------------------------

def write_backbone_pair(fasta):
    n_res = len(fasta)
    grp = t.create_group(potential, 'backbone_pairs')
    grp._v_attrs.arguments = np.array([b'affine_alignment'])
    grp._v_attrs.integrator_level = 1

    ref_pos = np.zeros((n_res,4,3))
    ref_pos[:,0] = (-1.19280531, -0.83127186,  0.)        # N
    ref_pos[:,1] = ( 0.,          0.,          0.)        # CA
    ref_pos[:,2] = ( 1.25222632, -0.87268266,  0.)        # C
    ref_pos[:,3] = ( 0.,          0.94375626,  1.2068012) # CB
    ref_pos[fasta=='GLY',3] = np.nan

    ref_pos -= ref_pos[:,:3].mean(axis=1)[:,None]

    create_array(grp, 'id', obj=np.arange(n_res))
    create_array(grp, 'sequence_id', obj=sequence_id(np.arange(n_res), chain_first_residue))
    create_array(grp, 'ref_pos', obj=ref_pos)
    create_array(grp, 'n_atom',  obj=np.isfinite(grp.ref_pos[:].sum(axis=-1)).sum(axis=-1))


def write_count_hbond(fasta, loose_hbond ):
    n_res = len(fasta)

    infer_group = t.get_node('/input/potential/'+hbond_node_name)

    n_donor    = infer_group.donors   .id.shape[0]
    n_acceptor = infer_group.acceptors.id.shape[0]

    igrp = t.create_group(potential, 'protein_hbond')
    igrp._v_attrs.arguments = np.array([bstring(hbond_node_name)])

    if use_intensive_memory:
        igrp._v_attrs.max_n_edge = n_res * 8

    # group1 is the HBond donors
    create_array(igrp, 'index1', np.arange(0,n_donor))
    create_array(igrp, 'type1',  np.zeros(n_donor, dtype='i'))
    create_array(igrp, 'id1',    infer_group.donors.residue[:])
    create_array(igrp, 'sequence_id1', sequence_id(infer_group.donors.residue[:], chain_first_residue))

    # group 2 is the HBond acceptors
    create_array(igrp, 'index2', np.arange(n_donor,n_donor+n_acceptor))
    create_array(igrp, 'type2',  np.zeros(n_acceptor, dtype='i'))
    create_array(igrp, 'id2',    infer_group.acceptors.residue[:])
    create_array(igrp, 'sequence_id2', sequence_id(infer_group.acceptors.residue[:], chain_first_residue))

    # parameters are inner_barrier, inner_scale, outer_barrier, outer_scale, wall_dp, inv_dp_width
    create_array(igrp, 'interaction_param', np.array([[
        [(0.5   if loose_hbond else 1.4  ), 1./0.10,
         (3.1   if loose_hbond else 2.5  ), 1./0.125,
         (0.182 if loose_hbond else 0.682), 1./0.05,
         0.,   0.]]]))

def write_short_hbond(fasta, hbond_energy):
    n_res = len(fasta)
    infer_group = t.get_node('/input/potential/'+hbond_node_name)
    d_residues = infer_group.donors   .residue[:]
    a_residues = infer_group.acceptors.residue[:]

    grp = t.create_group(potential, 'hbond_energy')
    grp._v_attrs.arguments = np.array([b'protein_hbond', b'rama_coord'])
    grp._v_attrs.integrator_level = 1

    # A file with 12 + 3n parameters also names, in class_restype, the n residue types whose own
    # offsets on the three basin energies follow the 12 shared values.
    with tb.open_file(hbond_energy) as data:
        params = data.root.parameter[:]
        class_restype = ([x.decode() for x in data.root.class_restype[:]]
                         if 'class_restype' in data.root else [])
    if len(params) != 12 + 3*len(class_restype):
        raise ValueError('%s: %d parameters for %d residue classes' % (hbond_energy, len(params), len(class_restype)))

    for hbe in params[:3]:
        if hbe > 0.:
            print ('\n**** WARNING ****  hydrogen bond formation energy set to repulsive value\n')
            break

    create_array(grp, 'parameters',     params)
    create_array(grp, 'donor_resid',    d_residues)
    create_array(grp, 'acceptor_resid', a_residues)
    create_array(grp, 'rama_resid',     obj=np.arange(n_res))
    if class_restype:
        create_array(grp, 'residue_class', obj=np.array([1 + class_restype.index(r) if r in class_restype else 0
                                                         for r in fasta], dtype='i4'))

def write_rotamer_placement(fasta, placement_library, dynamic_1body, fix_rotamer):
    def compute_chi1_state(angles):
        chi1_state = np.ones(angles.shape, dtype='i')
        chi1_state[(   0.*deg<=angles)&(angles<120.*deg)] = 0
        chi1_state[(-120.*deg<=angles)&(angles<  0.*deg)] = 2
        return chi1_state

    with tb.open_file(placement_library) as data:
        restype_num = dict((aa.decode('ASCII'),i) for i,aa in enumerate(data.root.restype_order[:]))
        placement_pos = data.root.rotamer_center_fixed[:]

        if dynamic_1body:
            placement_energy = -np.log(data.root.rotamer_prob[:].transpose((2,0,1)))[...,None]
        else:
            if 'rotamer_prob_fixed' not in data.root:
                raise ValueError('%s has no rotamer_prob_fixed; use --dynamic-rotamer-1body' % placement_library)
            placement_energy = data.root.rotamer_prob_fixed[:][...,None]

        start_stop = data.root.rotamer_start_stop_bead[:]
        find_restype =                       data.root.restype_and_chi_and_state[:,0].astype('i')
        find_chi1 =                          data.root.restype_and_chi_and_state[:,1]
        find_chi1_state = compute_chi1_state(data.root.restype_and_chi_and_state[:,1])
        find_chi2 =                          data.root.restype_and_chi_and_state[:,2]
        find_state =                         data.root.restype_and_chi_and_state[:,3].astype('i')

    fix = dict()
    if fix_rotamer:
        fields = [x.split() for x in list(open(fix_rotamer))]

        header = 'residue restype chain resnum chi1 chi2'
        actual_header = [x.lower() for x in fields[0]]
        if actual_header != header.split():
            raise RuntimeError('First line of fix-rotamer table must be "%s" but is "%s" for file %s'
                    %(header," ".join(actual_header),fix_rotamer))

        for f in fields[1:]:
            # the chain column is empty for a PDB without chain ids
            residue, restype, chi1, chi2 = f[0], f[1], f[-2], f[-1]
            if fasta[int(residue)] != (restype if restype != 'CPR' else 'PRO'):
                raise RuntimeError("fix-rotamer file does not match FASTA"
                    + ", residue %i should be %s but fix-rotamer file has %s"%(
                        int(residue), fasta[int(residue)], restype))
            chi1 = float(chi1)*deg  # convert to radians internally
            chi2 = float(chi2)*deg

            if restype == 'GLY' or restype == 'ALA':
                fix_state = 0
            else:
                if np.isnan(chi1): continue
                # determine states that have the right restype and compatible chi1
                chi1_state = compute_chi1_state(np.array([chi1]))[0]
                restype_admissible = find_restype == restype_num[fasta[int(residue)]]
                chi1_admissible = find_chi1_state == chi1_state
                admissible = restype_admissible&chi1_admissible
                admissible_chi2 = find_chi2[admissible]
                admissible_state = find_state[admissible]
                if len(admissible_state)==1:  # handle short residues (like VAL)
                    fix_state = admissible_state[0]
                else:
                    if np.isnan(chi2): continue
                    # now find the closest chi2 among those states and read off the state index.  A half turn of
                    # chi2 leaves the side chain of ASP, PHE and TYR unchanged, so the library holds their chi2 on
                    # a 180-degree window and the distance is taken modulo 180 degrees.
                    period = np.pi if fasta[int(residue)] in ('ASP','PHE','TYR') else 2*np.pi
                    chi2_dist = (admissible_chi2-chi2)%period
                    chi2_dist[chi2_dist>period/2] -= period  # find closest periodic image
                    fix_state = admissible_state[np.argmin(np.abs(chi2_dist))]

            fix[int(residue)] = fix_state

    rama_residue = []
    affine_residue = []
    layer_index = []
    beadtype_seq = []
    id_seq = []
    ref_chi1_state = []

    count_by_n_rot = dict()

    for rnum,aa in enumerate(fasta):
        restype = restype_num[aa]
        start,stop,n_bead = start_stop[restype]
        assert (stop-start)%n_bead == 0
        n_rot = (stop-start)//n_bead

        # if it should be fixed, then we must modify these answers to get a single rotamer
        if rnum in fix:
            if not (0 <= fix[rnum] < n_rot): raise ValueError('invalid fix rotamer state')
            start,stop = start+n_bead*fix[rnum], start+n_bead*(fix[rnum]+1)
            n_rot = 1

        if n_rot not in count_by_n_rot:
            count_by_n_rot[n_rot] = 0;

        base_id = (count_by_n_rot[n_rot]<<n_bit_rotamer) + n_rot
        count_by_n_rot[n_rot] += 1

        rama_residue  .extend([rnum]*(stop-start))
        affine_residue.extend([rnum]*(stop-start))
        layer_index   .extend(np.arange(start,stop))
        beadtype_seq  .extend(['%s_%i'%(aa,i) for i in range(n_bead)]*n_rot)
        id_seq        .extend(np.arange(stop-start)//n_bead + (base_id<<n_bit_rotamer))

    sc_node_name = 'placement_fixed_point_vector_only'
    grp = t.create_group(potential, sc_node_name)
    grp._v_attrs.arguments = np.array([b'affine_alignment'])
    create_array(grp, 'affine_residue',  affine_residue)
    create_array(grp, 'layer_index',     layer_index)
    create_array(grp, 'placement_data',  placement_pos[...,:6])
    create_array(grp, 'beadtype_seq',    beadtype_seq)
    create_array(grp, 'id_seq',          np.array(id_seq))

    pl_node_name = 'placement%s_scalar' % ('' if dynamic_1body else '_fixed')
    grp = t.create_group(potential, pl_node_name)
    grp._v_attrs.arguments = np.array([b'affine_alignment']+([b'rama_coord'] if dynamic_1body else []))
    if dynamic_1body:
        create_array(grp, 'rama_residue', rama_residue)
    create_array(grp, 'affine_residue',  affine_residue)
    create_array(grp, 'layer_index',     layer_index)
    create_array(grp, 'placement_data',  placement_energy)

    return sc_node_name, pl_node_name


def write_rotamer_backbone(fasta, coverage_library, sc_node_name):

    n_res          = len(fasta)

    backbone_group = backbone_group4
    group_id       = set(val for val in backbone_group.values())
    num_group      = len(group_id)

    # each residue's backbone class; the extra class num_group marks a residue whose chain continues into a proline
    starts   = set(int(i) for i in chain_first_residue)
    bb_class = [num_group if resid+1 < n_res and resid+1 not in starts and fasta[resid+1] in ['PRO', 'CPR']
                else backbone_group[res] for resid, res in enumerate(fasta)]

    # for donor and acceptor
    infer_group = t.get_node('/input/potential/'+hbond_node_name)
    n_donor    = infer_group.donors   .id.shape[0]
    n_acceptor = infer_group.acceptors.id.shape[0]
    n_hbond    = n_donor + n_acceptor
    d_residues = infer_group.donors   .residue[:]
    a_residues = infer_group.acceptors.residue[:]

    # for sidechains
    sc_node = t.get_node(t.root.input.potential, sc_node_name)
    rseq      = sc_node.beadtype_seq[:]
    sc_resnum = sc_node.affine_residue[:]
    sc_index  = np.arange(len(rseq))

    with tb.open_file(coverage_library) as data:
         bead_num = dict((k,i) for i,k in enumerate(data.root.bead_order[:]))
         sc_type  = np.array([bead_num[s] for s in rseq])
         coverage_interaction   = data.root.coverage_interaction[:]
         hydrophobe_placement   = data.root.hydrophobe_placement[:]
         hydrophobe_interaction = data.root.hydrophobe_interaction[:]

    # sc-hbond interaction
    hb_index = np.arange(n_hbond)
    cgrp = t.create_group(potential, 'hbond_coverage')
    cgrp._v_attrs.arguments = np.array([b'protein_hbond', bstring(sc_node_name)])
    if use_intensive_memory:
        cgrp._v_attrs.max_n_edge = n_res * 80

    create_array(cgrp, 'interaction_param', coverage_interaction)
    # create the hbond type
    hb_type = np.array([bb_class[resid]*2+0 for resid in d_residues] + [bb_class[resid]*2+1 for resid in a_residues])
    # group1 is the HBond partners
    create_array(cgrp, 'index1', hb_index)
    create_array(cgrp, 'type1',  hb_type)  # donor is 0, acceptor is 1
    create_array(cgrp, 'id1',    np.concatenate([d_residues, a_residues]))
    create_array(cgrp, 'sequence_id1', sequence_id(np.concatenate([d_residues, a_residues]), chain_first_residue))
    # group2 is the sc
    create_array(cgrp, 'index2', sc_index)
    create_array(cgrp, 'type2',  sc_type)
    create_array(cgrp, 'id2',    sc_resnum)
    create_array(cgrp, 'sequence_id2', sequence_id(sc_resnum, chain_first_residue))

    # create the oriented backbone atoms
    bb_index  = np.arange(3*n_res)
    bb_resnum = bb_index//3
    grp = t.create_group(potential, 'placement_fixed_point_vector_scalar')
    grp._v_attrs.arguments = np.array([b'affine_alignment'])
    create_array(grp, 'affine_residue',  bb_resnum)
    create_array(grp, 'layer_index',     bb_index%3)
    create_array(grp, 'placement_data',  hydrophobe_placement)

    # sc-backbone interaction
    cgrp = t.create_group(potential, 'hbond_coverage_hydrophobe')
    cgrp._v_attrs.arguments = np.array([b'placement_fixed_point_vector_scalar', bstring(sc_node_name)])
    if use_intensive_memory:
        cgrp._v_attrs.max_n_edge = n_res * 120
    create_array(cgrp, 'interaction_param', hydrophobe_interaction)
    # for backbone type
    bb_type = np.array([bb_class[resid]*3+i for resid in range(n_res) for i in [0,1,2]])
    # group1 is the backbone partners
    create_array(cgrp, 'index1', bb_index)
    create_array(cgrp, 'type1',  bb_type)
    create_array(cgrp, 'id1',    bb_resnum)
    create_array(cgrp, 'sequence_id1', sequence_id(bb_resnum, chain_first_residue))
    # group 2 is the sidechains
    create_array(cgrp, 'index2', sc_index)
    create_array(cgrp, 'type2',  sc_type)
    create_array(cgrp, 'id2',    sc_resnum)
    create_array(cgrp, 'sequence_id2', sequence_id(sc_resnum, chain_first_residue))

def write_rotamer(fasta, interaction_library, damping, sc_node_name, pl_node_name, suffix=''):

    n_res = len(fasta)

    g = t.create_group(t.root.input.potential, 'rotamer%s' % suffix)
    args = [bstring(sc_node_name), bstring(pl_node_name)]
    def arg_maybe(nm):
        if nm in t.root.input.potential: args.append(bstring(nm))
    arg_maybe('hbond_coverage')
    arg_maybe('hbond_coverage_hydrophobe')

    g._v_attrs.arguments = np.array(args)
    g._v_attrs.integrator_level = 1
    g._v_attrs.max_iter = 1000
    g._v_attrs.tol      = 1e-3
    g._v_attrs.damping  = damping
    g._v_attrs.iteration_chunk_size = 2

    pg = t.create_group(g, "pair_interaction")
    if use_intensive_memory:
        pg._v_attrs.max_n_edge = n_res * 200

    with tb.open_file(interaction_library) as data:
         create_array(pg, 'interaction_param', data.root.pair_interaction[:])
         bead_num = dict((k,i) for i,k in enumerate(data.root.bead_order[:]))

    sc_node = t.get_node(t.root.input.potential, sc_node_name)
    rseq = sc_node.beadtype_seq[:]
    create_array(pg, 'index', np.arange(len(rseq)))
    create_array(pg, 'type',  np.array([bead_num[s] for s in rseq]))
    create_array(pg, 'id',    sc_node.id_seq[:])
    create_array(pg, 'sequence_id', sequence_id(sc_node.affine_residue[:], chain_first_residue))


def write_cg_pair(fasta, pair_table, sidechain_library, damping, bb_sc_table=None):
    """The CG-DM side-chain pair tables (`parameters/cg_dm/sidechain_pair.h5`), which are two terms:

    `cg_pair_short`, one table per pair of rotamer states inside 7 A, on its own belief propagation with a
    bead per state carrying the frame the table's azimuths are measured in; and `cg_pair_long`, one table
    per pair of residue types out to 17.5 A on the bead a residue's states merge to, outside belief
    propagation. The two read different beads, which is why each places its own (`py/cg_pair_config.py`).

    Belief propagation also reads the rotamer library's backbone-dependent prior as its 1-body energy, one
    scalar per state on the same elements as the states themselves, which is the weight the long-range
    table's merged bead already assumes.  When `bb_sc_table` is given (`parameters/cg_dm/bb_sc.h5`), a
    physical dry-MARTINI backbone-to-sidechain 1-body node (`cg_bb_bead` + `cg_bb_sc`) is added as a second
    1-body input to `cg_pair_short`.
    """
    import cg_pair_config as cg

    beads, placement = cg.bead_placement(pair_table, sidechain_library)
    bead_type, bead_id, residue = cg.short_elements(fasta, beads)

    state_node = 'placement_fixed_point_vector_vector'
    grp = t.create_group(potential, state_node)
    grp._v_attrs.arguments = np.array([b'affine_alignment'])
    create_array(grp, 'affine_residue', residue)
    create_array(grp, 'layer_index',    bead_type)
    create_array(grp, 'placement_data', placement)

    # the node type is the group name's prefix, so the suffix keeps this 1-body energy apart from ff2.1's,
    # whose elements are its own beads in its own order
    onebody_node = 'placement_scalar_cg'
    grp = t.create_group(potential, onebody_node)
    grp._v_attrs.arguments = np.array([b'affine_alignment', b'rama_coord'])
    create_array(grp, 'rama_residue',   residue)
    create_array(grp, 'affine_residue', residue)
    create_array(grp, 'layer_index',    bead_type)
    create_array(grp, 'placement_data', cg.short_onebody_energy(pair_table, sidechain_library))

    short_args = [bstring(state_node), bstring(onebody_node)]
    if bb_sc_table:
        if 'protein_hbond' not in potential:
            raise ValueError('--cg-bb-sc-table requires --hbond-energy (protein_hbond)')
        n_res = len(fasta)
        infer_group = t.get_node('/input/potential/' + hbond_node_name)
        d_res = infer_group.donors.residue[:]
        a_res = infer_group.acceptors.residue[:]
        n_donor = len(d_res)
        hb_donor = np.full(n_res, -1, dtype='i4')
        hb_acceptor = np.full(n_res, -1, dtype='i4')
        for idx, r in enumerate(d_res):
            hb_donor[int(r)] = idx
        for idx, r in enumerate(a_res):
            hb_acceptor[int(r)] = n_donor + idx

        res_idx = np.arange(n_res, dtype='i4')
        if atoms_per_res == 4:
            bb_atoms = np.column_stack((atom_N(res_idx), atom_CA(res_idx), atom_C(res_idx), atom_O(res_idx))).astype('i4')
            w_row = np.array([14.0, 12.0, 12.0, 16.0], dtype='f4') / 54.0
        else:
            bb_atoms = np.column_stack((atom_N(res_idx), atom_CA(res_idx), atom_C(res_idx), atom_C(res_idx))).astype('i4')
            w_row = np.array([14.0, 12.0, 12.0, 0.0], dtype='f4') / 38.0
        bb_weights = np.tile(w_row[None, :], (n_res, 1))

        bgrp = t.create_group(potential, 'cg_bb_bead')
        bgrp._v_attrs.arguments = np.array([b'pos', b'protein_hbond'])
        create_array(bgrp, 'bb_atoms',    bb_atoms)
        create_array(bgrp, 'bb_weights',  bb_weights)
        create_array(bgrp, 'hb_donor',    hb_donor)
        create_array(bgrp, 'hb_acceptor', hb_acceptor)

        bb_param, res_to_triplet = cg.bb_sc_interaction_param(bb_sc_table, pair_table)
        bb_type1 = np.array([res_to_triplet[r] for r in fasta], dtype='i4')

        cgrp = t.create_group(potential, 'cg_bb_sc')
        cgrp._v_attrs.arguments = np.array([b'cg_bb_bead', bstring(state_node)])
        if use_intensive_memory:
            cgrp._v_attrs.max_n_edge = n_res * 240
        create_array(cgrp, 'interaction_param', bb_param)
        create_array(cgrp, 'index1',       res_idx)
        create_array(cgrp, 'type1',        bb_type1)
        create_array(cgrp, 'id1',          res_idx)
        create_array(cgrp, 'sequence_id1', sequence_id(res_idx, chain_first_residue))
        create_array(cgrp, 'index2',       np.arange(len(bead_type), dtype='i4'))
        create_array(cgrp, 'type2',        bead_type)
        create_array(cgrp, 'id2',          residue)
        create_array(cgrp, 'sequence_id2', sequence_id(residue, chain_first_residue))
        short_args.append(b'cg_bb_sc')

    g = t.create_group(potential, 'cg_pair_short')
    g._v_attrs.arguments = np.array(short_args)
    g._v_attrs.integrator_level = 1
    g._v_attrs.max_iter = 1000
    g._v_attrs.tol      = 1e-3
    g._v_attrs.damping  = damping
    g._v_attrs.iteration_chunk_size = 2

    pg = t.create_group(g, 'pair_interaction')
    create_array(pg, 'interaction_param', cg.short_interaction_param(pair_table))
    create_array(pg, 'index',       np.arange(len(bead_type)))
    create_array(pg, 'type',        bead_type)
    create_array(pg, 'id',          bead_id)
    create_array(pg, 'sequence_id', sequence_id(residue, chain_first_residue))

    residues, merged = cg.residue_placement(pair_table)
    number = cg.long_elements(fasta, residues)
    residue_type = np.array([residues.index(fasta[n]) for n in number], dtype='i4')

    # the node type is the group name's prefix, so the suffix keeps this placement apart from ff2.1's,
    # which places a side-chain bead of its own on the same 6-dimensional node
    merged_node = 'placement_fixed_point_vector_only_cg'
    grp = t.create_group(potential, merged_node)
    grp._v_attrs.arguments = np.array([b'affine_alignment'])
    create_array(grp, 'affine_residue', number)
    create_array(grp, 'layer_index',    residue_type)
    create_array(grp, 'placement_data', merged)

    g = t.create_group(potential, 'cg_pair_long')
    g._v_attrs.arguments = np.array([bstring(merged_node)])
    # the slow level of the multi-step integrator, where the short-range term already sits: the attribute
    # defaults to the fast level, which would put the 17.5 A tail on a shorter timestep than the 7 A table
    g._v_attrs.integrator_level = 1

    pg = t.create_group(g, 'pair_interaction')
    create_array(pg, 'interaction_param', cg.long_interaction_param(pair_table))
    create_array(pg, 'index',       np.arange(len(number)))
    create_array(pg, 'type',        residue_type)
    create_array(pg, 'id',          number)
    create_array(pg, 'sequence_id', sequence_id(number, chain_first_residue))


def write_cg_stage_a(fasta, stage_a_table, pair_table):
    """Write the zero-initialized Stage A many-body spline nodes (`upside4.md` 3 Pillar 2, `upside3.md` 8.3.5)
    on top of `write_cg_pair`: `nonlinear_coupling_environment` (burial + D2b untied weights),
    `bb_burial_pairing_spline` (D1), `cg_residue_density` + `cg_density_pair` (D2), and D3 per-type
    `hbond_energy` offsets."""
    import h5py
    import cg_stage_a as sa

    n_res = len(fasta)
    state_node = 'placement_fixed_point_vector_vector'
    onebody_node = 'placement_scalar_cg'
    merged_node = 'placement_fixed_point_vector_only_cg'

    with h5py.File(str(stage_a_table), 'r') as h5:
        restypes = [x.decode('ascii') for x in h5['restype_order'][:]]
        restype_order = {r: i for i, r in enumerate(restypes)}
        n_rt = len(restypes)
        cov_sc_param = h5['coverage_param_sc'][:].astype('f4')
        cov_hb_param = h5['coverage_param_hb'][:].astype('f4')

        bur_coeff = h5['burial/coeff'][:].astype('f4')
        bur_offset = float(h5['burial/coeff'].attrs['offset'])
        bur_inv_dx = float(h5['burial/coeff'].attrs['inv_dx'])
        bur_weights = h5['burial/weights'][:].astype('f4').ravel()

        d1_coeff = h5['d1_bb/coeff'][:].astype('f4')
        d1_cov_offset = float(h5['d1_bb/coeff'].attrs['cov_offset'])
        d1_cov_inv_dx = float(h5['d1_bb/coeff'].attrs['cov_inv_dx'])
        d1_pair_offset = float(h5['d1_bb/coeff'].attrs['pair_offset'])
        d1_pair_inv_dx = float(h5['d1_bb/coeff'].attrs['pair_inv_dx'])
        d1_weights = h5['d1_bb/weights'][:].astype('f4')

        d2_weights = h5['d2_density/weights'][:].astype('f4').ravel()
        d3_restypes = [x.decode('ascii') for x in h5['d3_hbond/class_restype'][:]]
        d3_offsets = h5['d3_hbond/offsets'][:].astype('f4')

    d2_residues, d2_param = sa.d2_interaction_param(stage_a_table)

    # 1. Prior-weighted side-chain positions (outside BP, no cycle)
    write_weighted_pos(state_node, onebody_node)
    sc_node = t.get_node(t.root.input.potential, state_node)
    sc_res = sc_node.affine_residue[:]
    n_sc = len(sc_res)

    # 2. Canonical CB placement & side-chain coverage of each CB
    pgrp = t.create_group(potential, 'placement_fixed_point_vector_only_CB')
    pgrp._v_attrs.arguments = np.array([b'affine_alignment'])
    ref_pos = np.array([
        (-1.19280531, -0.83127186, 0.),
        ( 0.,          0.,         0.),
        ( 1.25222632, -0.87268266, 0.),
        ( 0.,          0.94375626, 1.2068012),
    ])
    ref_pos -= ref_pos[:3].mean(axis=0, keepdims=1)
    placement_data = np.zeros((1, 6), dtype='f4')
    placement_data[0, 0:3] = ref_pos[3]
    placement_data[0, 3:6] = (ref_pos[3] - ref_pos[1]) / vmag(ref_pos[3] - ref_pos[1])
    res_seq = np.arange(n_res, dtype='i4')
    create_array(pgrp, 'affine_residue', res_seq)
    create_array(pgrp, 'layer_index', np.zeros(n_res, dtype='i4'))
    create_array(pgrp, 'placement_data', placement_data)

    aa_seq = np.array([restype_order[r] for r in fasta], dtype='i4')
    cgrp = t.create_group(potential, 'environment_coverage_sc')
    cgrp._v_attrs.arguments = np.array([b'placement_fixed_point_vector_only_CB', b'weighted_pos'])
    cgrp._v_attrs.num_aa_types = n_rt
    if use_intensive_memory:
        cgrp._v_attrs.max_n_edge = n_res * 160
    create_array(cgrp, 'index1', res_seq)
    create_array(cgrp, 'type1', aa_seq)
    create_array(cgrp, 'id1', res_seq)
    create_array(cgrp, 'sequence_id1', sequence_id(res_seq, chain_first_residue))
    create_array(cgrp, 'index2', np.arange(n_sc, dtype='i4'))
    create_array(cgrp, 'type2', np.zeros(n_sc, dtype='i4'))
    create_array(cgrp, 'id2', sc_res)
    create_array(cgrp, 'sequence_id2', sequence_id(sc_res, chain_first_residue))
    create_array(cgrp, 'interaction_param', cov_sc_param)
    create_array(cgrp, 'aa_types', aa_seq)

    # 3. Burial 1D spline with D2b untied weights (n_rt^2)
    egrp = t.create_group(potential, 'nonlinear_coupling_environment')
    egrp._v_attrs.arguments = np.array([b'environment_coverage_sc'])
    egrp._v_attrs.integrator_level = 1
    egrp._v_attrs.number_independent_weights = n_rt * n_rt
    create_array(egrp, 'coupling_types', aa_seq)
    create_array(egrp, 'weights', bur_weights)
    create_array(egrp, 'coeff', bur_coeff)
    egrp.coeff._v_attrs.spline_offset = bur_offset
    egrp.coeff._v_attrs.spline_inv_dx = bur_inv_dx

    # 4. D1: 2D spline E(sc_coverage, hbond_pairing) per donor NH / acceptor CO
    if 'protein_hbond' not in potential:
        raise ValueError('--cg-stage-a-table requires --hbond-energy (protein_hbond)')
    infer_group = t.get_node('/input/potential/' + hbond_node_name)
    d_res_id = infer_group.donors.residue[:]
    a_res_id = infer_group.acceptors.residue[:]
    hb_res_id = np.concatenate([d_res_id, a_res_id])
    n_donor, n_acceptor = len(d_res_id), len(a_res_id)
    n_bb = n_donor + n_acceptor

    chb = t.create_group(potential, 'environment_coverage_hb')
    chb._v_attrs.arguments = np.array([bstring(hbond_node_name), b'weighted_pos'])
    chb._v_attrs.num_aa_types = n_rt
    if use_intensive_memory:
        chb._v_attrs.max_n_edge = n_res * 160
    create_array(chb, 'interaction_param', cov_hb_param)
    create_array(chb, 'aa_types', aa_seq)
    create_array(chb, 'index1', np.arange(n_bb, dtype='i4'))
    create_array(chb, 'type1', np.zeros(n_bb, dtype='i4'))
    create_array(chb, 'id1', hb_res_id)
    create_array(chb, 'sequence_id1', sequence_id(hb_res_id, chain_first_residue))
    create_array(chb, 'index2', np.arange(n_sc, dtype='i4'))
    create_array(chb, 'type2', np.zeros(n_sc, dtype='i4'))
    create_array(chb, 'id2', sc_res)
    create_array(chb, 'sequence_id2', sequence_id(sc_res, chain_first_residue))

    d1grp = t.create_group(potential, 'bb_burial_pairing_spline')
    d1grp._v_attrs.arguments = np.array([b'environment_coverage_hb', b'protein_hbond'])
    d1grp._v_attrs.integrator_level = 1
    d1grp._v_attrs.num_aa_types = n_rt
    create_array(d1grp, 'coeff', d1_coeff)
    d1grp.coeff._v_attrs.cov_offset = d1_cov_offset
    d1grp.coeff._v_attrs.cov_inv_dx = d1_cov_inv_dx
    d1grp.coeff._v_attrs.pair_offset = d1_pair_offset
    d1grp.coeff._v_attrs.pair_inv_dx = d1_pair_inv_dx
    create_array(d1grp, 'weights', d1_weights)
    site_type = np.concatenate([np.zeros(n_donor, dtype='i4'), np.ones(n_acceptor, dtype='i4')])
    create_array(d1grp, 'site_type', site_type)

    # 5. D2: cg_residue_density + cg_density_pair (10.5 A, prior-merged beads, outside BP)
    m_node = t.get_node(t.root.input.potential, merged_node)
    m_res = m_node.affine_residue[:]
    n_m = len(m_res)
    d2_type = np.array([d2_residues.index(fasta[int(r)]) for r in m_res], dtype='i4')

    rdgrp = t.create_group(potential, 'cg_residue_density')
    rdgrp._v_attrs.arguments = np.array([bstring(merged_node), b'environment_coverage_sc'])
    rdgrp._v_attrs.num_aa_types = n_rt
    create_array(rdgrp, 'bead_index', np.arange(n_m, dtype='i4'))
    create_array(rdgrp, 'residue_index', m_res.astype('i4'))
    create_array(rdgrp, 'coupling_types', np.array([restype_order[fasta[int(r)]] for r in m_res], dtype='i4'))
    create_array(rdgrp, 'weights', d2_weights)

    d2grp = t.create_group(potential, 'cg_density_pair')
    d2grp._v_attrs.arguments = np.array([b'cg_residue_density'])
    d2grp._v_attrs.integrator_level = 1
    d2pg = t.create_group(d2grp, 'pair_interaction')
    create_array(d2pg, 'interaction_param', d2_param)
    create_array(d2pg, 'index', np.arange(n_m, dtype='i4'))
    create_array(d2pg, 'type', d2_type)
    create_array(d2pg, 'id', m_res.astype('i4'))
    create_array(d2pg, 'sequence_id', sequence_id(m_res, chain_first_residue))

    # 6. D3: per-type H-bond offsets appended to hbond_energy/parameters[12:]
    if 'hbond_energy' in potential and len(d3_restypes) > 0:
        hbgrp = t.get_node(potential, 'hbond_energy')
        base_p = hbgrp.parameters[:12].astype('f4')
        full_p = np.concatenate([base_p, d3_offsets.ravel()]).astype('f4')
        t.remove_node(hbgrp, 'parameters')
        create_array(hbgrp, 'parameters', full_p)
        if 'residue_class' in hbgrp:
            t.remove_node(hbgrp, 'residue_class')
        rclass = np.array([1 + d3_restypes.index(r) if r in d3_restypes else 0 for r in fasta], dtype='i4')
        create_array(hbgrp, 'residue_class', rclass)


#---------------------------------------------------------------------------
#                           multibody interactions
#---------------------------------------------------------------------------

def write_environment(fasta, environment_library, sc_node_name, potential_type=0, weights_number = 20, vector_CA_CO = False):

    n_res = len(fasta)

    with tb.open_file(environment_library) as lib:
        coverage_param = lib.root.coverage_param[:]
        # params are r0,r_sharpness, dot0, dot_sharpness
        weights           = lib.root.weights[:]
        restype_order = dict([(x.decode('ASCII'),i) for i,x in enumerate(lib.root.restype_order[:])])

    # Place CB
    pgrp = t.create_group(potential, 'placement_fixed_point_vector_only_CB')
    pgrp._v_attrs.arguments = np.array([b'affine_alignment'])
    ref_pos = np.zeros((4,3))
    ref_pos[0] = (-1.19280531, -0.83127186,  0.)        # N
    ref_pos[1] = ( 0.,          0.,          0.)        # CA
    ref_pos[2] = ( 1.25222632, -0.87268266,  0.)        # C
    ref_pos[3] = ( 0.,          0.94375626,  1.2068012) # CB
    ref_pos   -= ref_pos[:3].mean(axis=0,keepdims=1)

    placement_data = np.zeros((1,6))
    placement_data[0,0:3] = ref_pos[3]

    if vector_CA_CO:
        placement_data[0,3:6] = (ref_pos[3]-ref_pos[2])/vmag(ref_pos[3]-ref_pos[2])
    else:
        placement_data[0,3:6] = (ref_pos[3]-ref_pos[1])/vmag(ref_pos[3]-ref_pos[1])   

    create_array(pgrp, 'affine_residue',  np.arange(len(fasta)))
    create_array(pgrp, 'layer_index',     np.zeros(len(fasta),dtype='i'))
    create_array(pgrp, 'placement_data',  placement_data)

    # Bring position and probability together for the side chains
    sc_node = t.get_node(t.root.input.potential, sc_node_name)
    n_sc = sc_node.affine_residue.shape[0]

    # Compute SC coverage of the CB
    cgrp = t.create_group(potential, 'environment_coverage_sc')
    cgrp._v_attrs.arguments = np.array([b'placement_fixed_point_vector_only_CB',b'weighted_pos'])
    cgrp._v_attrs.num_aa_types = 20
    if use_intensive_memory:
        cgrp._v_attrs.max_n_edge = n_res * 160

    res_seq = np.arange(len(fasta))

    # group1 is the source CB
    create_array(cgrp, 'index1', res_seq)
    create_array(cgrp, 'type1',  np.array([restype_order[s] for s in fasta]))  # one type per CB type
    create_array(cgrp, 'id1',    res_seq)
    create_array(cgrp, 'sequence_id1', sequence_id(res_seq, chain_first_residue))
    # group 2 is the weighted points to interact with
    create_array(cgrp, 'index2', np.arange(n_sc))
    create_array(cgrp, 'type2',  0*np.arange(n_sc))   # for now coverage is very simple, so no types on SC
    create_array(cgrp, 'id2',    sc_node.affine_residue[:])
    create_array(cgrp, 'sequence_id2', sequence_id(sc_node.affine_residue[:], chain_first_residue))
    create_array(cgrp, 'interaction_param', coverage_param)
    create_array(cgrp, 'aa_types', np.array([restype_order[s] for s in fasta]))   # type of each residue, indexed by id2

    # Couple an energy to the coverage coordinates
    assert (potential_type == 0 or potential_type == 1)

    coupling_method = "nonlinear" if potential_type == 0 else "sigmoid"
    egrp = t.create_group(potential, '{}_coupling_environment'.format(coupling_method))
    egrp._v_attrs.arguments = np.array([b'environment_coverage_sc'])
    egrp._v_attrs.integrator_level = 1
    egrp._v_attrs.number_independent_weights = weights_number # 20 or 400

    create_array(egrp, 'coupling_types', np.array([restype_order[s] for s in fasta]))
    create_array(egrp, 'weights', np.array(weights))

    # spline-like coupling function
    if potential_type == 0:
        with tb.open_file(environment_library) as lib:
            energies          = lib.root.energies[:]
            energies_x_offset = lib.root.energies._v_attrs.offset
            energies_x_inv_dx = lib.root.energies._v_attrs.inv_dx
        create_array(egrp, 'coeff', energies)
        egrp.coeff._v_attrs.spline_offset = energies_x_offset
        egrp.coeff._v_attrs.spline_inv_dx = energies_x_inv_dx
    # sigmoid-like coupling function
    else:
        with tb.open_file(environment_library) as lib:
            scales    = lib.root.scale[:]
            centers   = lib.root.center[:]
            sharpness = lib.root.sharpness[:]
        create_array(egrp, 'scale', np.array(scales))
        create_array(egrp, 'center', np.array(centers))
        create_array(egrp, 'sharpness', np.array(sharpness))

def write_bb_environment(fasta, environment_library, sc_node_name, bb_env_fn, use_hbb=False):

    n_res = len(fasta)

    with tb.open_file(environment_library) as lib:
        coverage_param = lib.root.coverage_param[:]
        # params are r0,r_sharpness, dot0, dot_sharpness
        weights           = lib.root.weights[:]
        restype_order = dict([(x.decode('ASCII'),i) for i,x in enumerate(lib.root.restype_order[:])])

    # Bring position and probability together for the side chains
    sc_node = t.get_node(t.root.input.potential, sc_node_name)
    n_sc = sc_node.affine_residue.shape[0]

    #
    infer_group = t.get_node('/input/potential/'+hbond_node_name)
    d_res_id    = infer_group.donors.residue[:]
    a_res_id    = infer_group.acceptors.residue[:]
    res_id      = np.concatenate([d_res_id, a_res_id])
    n_donor     = infer_group.donors   .id.shape[0]
    n_acceptor  = infer_group.acceptors.id.shape[0]

    # Compute SC coverage of the HN or OC
    cgrp = t.create_group(potential, 'environment_coverage_hb')
    cgrp._v_attrs.arguments = np.array([bstring(hbond_node_name),b'weighted_pos'])
    cgrp._v_attrs.num_aa_types = 20
    if use_intensive_memory:
        cgrp._v_attrs.max_n_edge = n_res * 160

    coverage_param = np.array([[[6.0, 1.0, -0.1, 1.0]]])
    create_array(cgrp, 'interaction_param', coverage_param)
    create_array(cgrp, 'aa_types', np.array([restype_order[s] for s in fasta]))   # type of each residue, indexed by id2
    # group1 is the H or O
    create_array(cgrp, 'index1', np.arange(n_donor+n_acceptor))
    create_array(cgrp, 'type1',  np.arange(n_donor+n_acceptor)*0)
    create_array(cgrp, 'id1',    res_id)
    create_array(cgrp, 'sequence_id1', sequence_id(res_id, chain_first_residue))
    # group 2 is the weighted points to interact with
    create_array(cgrp, 'index2', np.arange(n_sc))
    create_array(cgrp, 'type2',  0*np.arange(n_sc))   # for now coverage is very simple, so no types on SC
    create_array(cgrp, 'id2',    sc_node.affine_residue[:])
    create_array(cgrp, 'sequence_id2', sequence_id(sc_node.affine_residue[:], chain_first_residue))

    # Compute acceptor coverage of the HN
    cgrp = t.create_group(potential, 'hb_environment_coverage_hn')
    cgrp._v_attrs.arguments = np.array([bstring(hbond_node_name),bstring(hbond_node_name)])
    if use_intensive_memory:
        cgrp._v_attrs.max_n_edge = n_res * 6

    coverage_param = np.array([[[3.5, 2.0, 0.0, 2.0]]])
    create_array(cgrp, 'interaction_param', coverage_param)
    # group1 is the H
    create_array(cgrp, 'index1', np.arange(n_donor))
    create_array(cgrp, 'type1',  np.arange(n_donor)*0)
    create_array(cgrp, 'id1',    np.array(d_res_id))
    create_array(cgrp, 'sequence_id1', sequence_id(d_res_id, chain_first_residue))
    # group 2 is the O
    create_array(cgrp, 'index2', np.arange(n_donor, n_donor+n_acceptor))
    create_array(cgrp, 'type2',  np.arange(n_acceptor)*0)
    create_array(cgrp, 'id2',    np.array(a_res_id))
    create_array(cgrp, 'sequence_id2', sequence_id(a_res_id, chain_first_residue))

    # Compute donor coverage of the OC
    cgrp = t.create_group(potential, 'hb_environment_coverage_oc')
    cgrp._v_attrs.arguments = np.array([bstring(hbond_node_name),bstring(hbond_node_name)])
    if use_intensive_memory:
        cgrp._v_attrs.max_n_edge = n_res * 6

    coverage_param = np.array([[[3.5, 2.0, 0.0, 2.0]]])
    create_array(cgrp, 'interaction_param', coverage_param)
    # group1 is the O
    create_array(cgrp, 'index1', np.arange(n_donor, n_donor+n_acceptor))
    create_array(cgrp, 'type1',  np.arange(n_acceptor)*0)
    create_array(cgrp, 'id1',    np.array(a_res_id))
    create_array(cgrp, 'sequence_id1', sequence_id(a_res_id, chain_first_residue))
    # group 2 is the H
    create_array(cgrp, 'index2', np.arange(n_donor))
    create_array(cgrp, 'type2',  np.arange(n_donor)*0)
    create_array(cgrp, 'id2',    np.array(d_res_id))
    create_array(cgrp, 'sequence_id2', sequence_id(d_res_id, chain_first_residue))

    # Compute donor coverage of the BB
    if use_hbb:
        cgrp = t.create_group(potential, 'hbbb_coverage')
        cgrp._v_attrs.arguments = np.array([bstring(hbond_node_name),b'pos'])
        coverage_param = np.array([[[6.0, 1.0, -0.1, 1.0]]])
        if use_intensive_memory:
            cgrp._v_attrs.max_n_edge = n_res * 200

        create_array(cgrp, 'interaction_param', coverage_param)
        # group1 is the H
        create_array(cgrp, 'index1', np.arange(n_donor))
        create_array(cgrp, 'type1',  np.arange(n_donor)*0)
        create_array(cgrp, 'id1',    np.array(d_res_id))
        create_array(cgrp, 'sequence_id1', sequence_id(d_res_id, chain_first_residue))
        # group 2 is the backbone N, CA and C, as rows of pos
        bb_res = np.repeat(np.arange(n_res), 3)
        bb_index = np.column_stack((atom_N(np.arange(n_res)), atom_CA(np.arange(n_res)),
                                    atom_C(np.arange(n_res)))).ravel()
        create_array(cgrp, 'index2', bb_index)
        create_array(cgrp, 'type2',  bb_res*0)
        create_array(cgrp, 'id2',    bb_res)
        create_array(cgrp, 'sequence_id2', sequence_id(bb_res, chain_first_residue))

    # cat them 
    pgrp = t.create_group(potential, 'cat_pos_bb_coverage')
    pgrp._v_attrs.arguments = np.array([b'hb_environment_coverage_hn', b'hb_environment_coverage_oc'])
    pgrp._v_attrs.n_dim = 1
    create_array(pgrp, 'index_pos1', np.arange(n_donor))
    create_array(pgrp, 'index_pos2', np.arange(n_acceptor))

    #
    egrp = t.create_group(potential, 'bb_sigmoid_coupling_environment')
    egrp._v_attrs.arguments = np.array([b'environment_coverage_hb', b'cat_pos_bb_coverage'])
    egrp._v_attrs.integrator_level = 1
    egrp._v_attrs.num_aa_types = 20
    bb_env_param = np.loadtxt(bb_env_fn)
    egrp._v_attrs.scale = bb_env_param[0]
    egrp._v_attrs.center = bb_env_param[1]
    egrp._v_attrs.sharpness = bb_env_param[2]
    egrp._v_attrs.hbond_weight = bb_env_param[3]
    # one weight per residue type: the side-chain burial's weights, shared by every coupling type
    weights = np.array(weights).reshape(20, 20)
    if not np.allclose(weights, weights[0], atol=1e-4):
        raise ValueError('backbone burial needs one weight per residue type, but %s has different weight rows'
                         % environment_library)
    create_array(egrp, 'weights', weights[0])

#---------------------------------------------------------------------------
#                               membrane
#---------------------------------------------------------------------------

def write_surface_coord(fasta_seq, included_list=[]):
    # The lipid-facing score of each residue for the channel potential (surface.cpp): the fraction of 20
    # orientations about the membrane normal in which its CB is outermost along one of the four in-plane axes, each
    # "outermost" a smooth line-of-sight exposure among the CBs of its layer.  The layer's half height is the layer of
    # Peng's voxel algorithm; the tube radius and the occlusion strength fit his voxel score over the 45 channels of
    # the membrane training set, rms 0.185 over their in-slab residues (repo plan.md Phase 56).  The residues of
    # included_list, or every residue, take part as candidates and as occluders.
    n_res = len(fasta_seq)
    if len(included_list) > 0 and max(included_list) >= n_res:
        raise ValueError('--surface-included-residues names residue %i but there are only %i residues'
                         % (max(included_list), n_res))

    grp = t.create_group(t.root.input.potential, 'surface')
    grp._v_attrs.arguments          = np.array([b'placement_fixed_point_only_CB'])
    grp._v_attrs.n_rotation         = 20
    grp._v_attrs.tube_radius        = 6.0
    grp._v_attrs.tube_sharpness     = 0.5
    grp._v_attrs.layer_half_height  = 4.5
    grp._v_attrs.layer_sharpness    = 1.0
    grp._v_attrs.ahead_sharpness    = 1.0
    grp._v_attrs.occlusion_strength = 0.6
    create_array(grp, 'index', np.array(included_list) if len(included_list) > 0 else np.arange(n_res))

def write_membrane_potential3(fasta_seq, membrane_potential_fpath, membrane_thickness, membrane_exclude_residues, use_curvature=False, curvature_radius=200, curvature_sign=1):

    half_thickness = membrane_thickness * 0.5

    with tb.open_file(membrane_potential_fpath) as lib:
        resnames       = lib.root.names[:]
        resname_to_num = dict([(aa.decode('ASCII'),i) for i,aa in enumerate(resnames)])
        cb_energy      = lib.root.cb_energy[:]
        hb_energy      = lib.root.hb_energy[:]
        cb_z_min       = lib.root._v_attrs.cb_z_min
        cb_z_max       = lib.root._v_attrs.cb_z_max
        hb_z_min       = lib.root._v_attrs.hb_z_min
        hb_z_max       = lib.root._v_attrs.hb_z_max

        cb_n_node      = cb_energy.shape[2]
        hb_n_node      = hb_energy.shape[2]

        n_bl           = cb_energy.shape[1]
        burial_nodes   = lib.root.burial_nodes[:]
        assert (burial_nodes.size+1 == n_bl)

        cb_dz = (cb_z_max-cb_z_min)/(cb_n_node-2)
        hb_dz = (hb_z_max-hb_z_min)/(hb_n_node-2)

        cb_start = cb_z_min - half_thickness
        hb_start = hb_z_min - half_thickness

    curvature_center = Const3DCoord1(t, 'curvature_center', 'pos', [[0., 0., curvature_radius*-1*curvature_sign ]])

    # memb potential for CB atoms
    grp = t.create_group(t.root.input.potential, 'cb_membrane_potential')
    grp._v_attrs.arguments            = np.array([b'placement_fixed_point_only_CB', b'environment_coverage_sc', bstring(curvature_center)])
    grp._v_attrs.integrator_level     = 0
    grp._v_attrs.z_start              = cb_start
    grp._v_attrs.z_scale              = 1./cb_dz
    grp._v_attrs.bl_range_sharpness   = 1.0
    grp._v_attrs.left_right_node      = 0.0
    grp._v_attrs.left_right_sharpness = 1./cb_dz

    grp._v_attrs.use_curvature        = int(use_curvature)
    grp._v_attrs.curvature_sign       = curvature_sign

    n_res = len(fasta_seq)
    used_res = []

    if len(membrane_exclude_residues) > 0 and max(membrane_exclude_residues) >= n_res:
        raise ValueError('--membrane-exclude-residues names residue %i but there are only %i residues'
                         % (max(membrane_exclude_residues), n_res))
    if len(membrane_exclude_residues) > 0:
        for r in range(n_res):
            if not (r in membrane_exclude_residues):
                used_res.append(r)
        used_res = np.array(used_res)
    else:
        used_res = np.arange(n_res)

    res_type = []
    for r in used_res:
        res_type.append(resname_to_num[fasta_seq[r]])
    res_type = np.array(res_type)

    env_group  = t.get_node('/input/potential/sigmoid_coupling_environment')
    weights    = env_group.weights[:20]

    create_array(grp,  'cb_index', used_res)
    create_array(grp,  'res_type', res_type)
    create_array(grp,   'weights', weights)
    create_array(grp,  'bl_nodes', burial_nodes)
    create_array(grp,     'coeff', cb_energy)

    # memb potential for HB atoms
    grp = t.create_group(t.root.input.potential, 'hb_membrane_potential')
    grp._v_attrs.arguments            = np.array([b'protein_hbond', bstring(curvature_center)])
    grp._v_attrs.integrator_level     = 0
    grp._v_attrs.z_start              = hb_start
    grp._v_attrs.z_scale              = 1./hb_dz
    grp._v_attrs.left_right_node      = 0.0
    grp._v_attrs.left_right_sharpness = 1./hb_dz
    grp._v_attrs.half_thickness       = half_thickness

    grp._v_attrs.use_curvature        = int(use_curvature)
    grp._v_attrs.curvature_sign       = curvature_sign


    # the backbone H and O of the excluded residues leave the membrane potential with their CB
    infer_group = t.get_node('/input/potential/'+hbond_node_name)
    res_id      = np.concatenate([infer_group.donors.residue[:], infer_group.acceptors.residue[:]])
    n_donor     = infer_group.donors.id.shape[0]
    hb_used     = np.array([i for i,r in enumerate(res_id) if r not in membrane_exclude_residues], dtype=int)

    create_array(grp, 'hb_index', hb_used)
    create_array(grp,  'hb_type', (hb_used >= n_donor).astype('i'))
    create_array(grp,    'coeff', hb_energy)

def write_membrane_potential4(fasta_seq, membrane_potential_fpath, membrane_thickness, membrane_exclude_residues):
    # the channel potential: a flat membrane only, since the surface node turns the protein about the z axis.  Inside
    # the slab a residue's tables mix by its lipid-facing score; the switch to the outside rule spreads over
    # +-1/switch_sharpness = +-2 A about +-half_thickness, the knot spacing of cb_energy, so the energy stays smooth.

    half_thickness   = membrane_thickness * 0.5
    switch_sharpness = 0.5

    with tb.open_file(membrane_potential_fpath) as lib:
        resnames       = lib.root.names[:]
        resname_to_num = dict([(aa.decode('ASCII'),i) for i,aa in enumerate(resnames)])
        cb_energy      = lib.root.cb_energy[:]
        hb_energy      = lib.root.hb_energy[:]
        icb_energy     = lib.root.icb_energy[:]
        ihb_energy     = lib.root.ihb_energy[:]
        cb_z_min       = lib.root._v_attrs.cb_z_min
        cb_z_max       = lib.root._v_attrs.cb_z_max
        hb_z_min       = lib.root._v_attrs.hb_z_min
        hb_z_max       = lib.root._v_attrs.hb_z_max

        cb_n_node      = cb_energy.shape[2]
        hb_n_node      = hb_energy.shape[2]

        n_bl           = cb_energy.shape[1]
        burial_nodes   = lib.root.burial_nodes[:]
        assert (burial_nodes.size+1 == n_bl)

        cb_dz = (cb_z_max-cb_z_min)/(cb_n_node-2)
        hb_dz = (hb_z_max-hb_z_min)/(hb_n_node-2)

        cb_start = cb_z_min - half_thickness
        hb_start = hb_z_min - half_thickness



    # memb potential for CB atoms
    grp = t.create_group(t.root.input.potential, 'cb_surf_membrane_potential')
    grp._v_attrs.arguments            = np.array([b'placement_fixed_point_only_CB', b'environment_coverage_sc', b'surface'])
    grp._v_attrs.integrator_level     = 0
    grp._v_attrs.z_start              = cb_start
    grp._v_attrs.z_scale              = 1./cb_dz
    grp._v_attrs.bl_range_sharpness   = 1.0
    grp._v_attrs.left_right_node      = 0.0
    grp._v_attrs.left_right_sharpness = 1./cb_dz
    grp._v_attrs.half_thickness       = half_thickness
    grp._v_attrs.switch_sharpness     = switch_sharpness

    n_res = len(fasta_seq)
    used_res = []

    if len(membrane_exclude_residues) > 0 and max(membrane_exclude_residues) >= n_res:
        raise ValueError('--membrane-exclude-residues names residue %i but there are only %i residues'
                         % (max(membrane_exclude_residues), n_res))
    if len(membrane_exclude_residues) > 0:
        for r in range(n_res):
            if not (r in membrane_exclude_residues):
                used_res.append(r)
        used_res = np.array(used_res)
    else:
        used_res = np.arange(n_res)

    res_type = []
    for r in used_res:
        res_type.append(resname_to_num[fasta_seq[r]])
    res_type = np.array(res_type)

    env_group  = t.get_node('/input/potential/sigmoid_coupling_environment')
    weights    = env_group.weights[:20]

    create_array(grp,    'cb_index', used_res)
    create_array(grp,    'res_type', res_type)
    create_array(grp,     'weights', weights)
    create_array(grp,    'bl_nodes', burial_nodes)
    create_array(grp,       'coeff', cb_energy)
    create_array(grp, 'coeff_inner', icb_energy)

    # memb potential for HB atoms
    grp = t.create_group(t.root.input.potential, 'hb_surf_membrane_potential')
    grp._v_attrs.arguments            = np.array([b'protein_hbond', b'environment_coverage_sc', b'surface'])
    grp._v_attrs.integrator_level     = 0
    grp._v_attrs.z_start              = hb_start
    grp._v_attrs.z_scale              = 1./hb_dz
    grp._v_attrs.left_right_node      = 0.0
    grp._v_attrs.left_right_sharpness = 1./hb_dz
    grp._v_attrs.half_thickness       = half_thickness
    grp._v_attrs.switch_sharpness     = switch_sharpness

    # the backbone H and O of the excluded residues leave the membrane potential with their CB
    infer_group = t.get_node('/input/potential/'+hbond_node_name)
    res_id      = np.concatenate([infer_group.donors.residue[:], infer_group.acceptors.residue[:]])
    n_donor     = infer_group.donors.id.shape[0]
    hb_used     = np.array([i for i,r in enumerate(res_id) if r not in membrane_exclude_residues], dtype=int)

    create_array(grp,    'hb_index', hb_used)
    create_array(grp,     'hb_type', (hb_used >= n_donor).astype('i'))
    create_array(grp,      'hb_res', res_id[hb_used])
    create_array(grp,       'coeff', hb_energy)
    create_array(grp,     'weights', weights)
    create_array(grp, 'coeff_inner', ihb_energy)

#---------------------------------------------------------------------------
#                      Utility functions for potentials
#---------------------------------------------------------------------------
def apply_param_scale(hb_scale=1., env_scale=1., rot_scale=1., memb_scale=1.):
    pot_group = t.root.input.potential
    if hb_scale != 1.:
        print ("scaling hb {}x".format(hb_scale))
        # entries 0-3 are the alpha, beta and other basin energies and the bias; 4-11 are rama boundaries
        pot_group.hbond_energy.parameters[:4] *= hb_scale
        pot_group.hbond_energy.parameters[12:] *= hb_scale   # per-class offsets, if any
        # ToDo: what about the hbond_coverage groups -> how are they coupled
        # to the energy? For env it's clear, but not so for hb (not sure if this still applies to Upside2)

    if env_scale != 1.:
        print ("scaling env {}x".format(env_scale))
        if "sigmoid_coupling_environment" in pot_group:
            pot_group.sigmoid_coupling_environment.scale[:] *= env_scale
        elif "nonlinear_coupling_environment" in pot_group:
            pot_group.nonlinear_coupling_environment.coeff[:] *= env_scale

        # Backbone environment
        if "bb_sigmoid_coupling_environment" in pot_group:
            pot_group.bb_sigmoid_coupling_environment._v_attrs.scale *= env_scale

    if rot_scale != 1.:
        print ("scaling rot {}x".format(rot_scale))
        # ToDo: scale placement energy? They are rama dep 1-body
        # Scaling only the radial knots, which follow the two beads' angular knots on the last axis
        n_knot_ang = 15
        for param in [pot_group.hbond_coverage.interaction_param,
                      pot_group.hbond_coverage_hydrophobe.interaction_param,
                      pot_group.rotamer.pair_interaction.interaction_param]:
            p = param[:]
            p[..., 2*n_knot_ang:] *= rot_scale
            param[:] = p

    if memb_scale != 1.:
        print ("scaling memb {}x".format(memb_scale))
        # Regular membrane potential is written by write_membrane_potential3()
        if "cb_membrane_potential" in pot_group:
            pot_group.cb_membrane_potential.coeff[:]  *= memb_scale
            pot_group.hb_membrane_potential.coeff[:] *= memb_scale
        elif "cb_surf_membrane_potential" in pot_group:
            # the channel potential's inner tables (TM residues that do not face lipid) are membrane energy too
            for node in (pot_group.cb_surf_membrane_potential, pot_group.hb_surf_membrane_potential):
                node.coeff[:]       *= memb_scale
                node.coeff_inner[:] *= memb_scale
    print()

#---------------------------------------------------------------------------
#                              main function 
#---------------------------------------------------------------------------


def main():
    import argparse

    parser = argparse.ArgumentParser(description='Prepare input file',
            usage='use "%(prog)s --help" for more information')
    parser.add_argument('--fasta', required=True,
            help='[required] FASTA sequence file')
    parser.add_argument('--output', default='system.h5', required=True,
            help='path to output the created .h5 file (default system.h5)')
    parser.add_argument('--target-structure', default='',
            help='Add target .initial.npy structure for later analysis.  This information is written under '+
            '/target and is never read by Upside.  The /target group may be useful for later analysis.')
    parser.add_argument('--initial-structure', default='',
            help='Numpy pickled file for initial structure for the simulation.  ' +
            'If there are not enough structures for the number of replicas ' +
            'requested, structures will be recycled.  If not provided, a ' +
            'freely-jointed chain with good bond lengths and angles but bad dihedrals will be used ' +
            'instead.')
    parser.add_argument('--spatial-transform-from-table', default='',
                        help='Name of the table for the spatial transformation. The table has to be formatted like this: ' +
                 'the first line: resid1 resid2 axis_x axis_y axis_z offset_x offset_y offset_z ' + 
                 'and the second line is the desired values. '
                 'This argument can be used to rotate ' +
                 'and translate the protein: given two residue id (0-based), the transformation will ' +
                 'make sure  that the vector formed by Calpha of these two residues (assume the vector is from the first residue to the second residue) ' +
                 'will be aligned with vector (axis_x, axis_y, axis_z), and the center of these two residues (not necessarily com) will be placed on (offset_x, offset_y, offset_z). ' +
                 'We also note that, if you want to control the offset exactly, you probably want to use the disable-recentering/disable-z-recentering arguement for upside'
                       )
    parser.add_argument('--chain-break-from-file', default='',
            help='File with indices of chain first residues recorded during initial structure generation to automate creation and analysis of separate chains.')
    parser.add_argument('--jump-length-scale', type=float, default=5., help='Translational gaussian width in angstroms for Monte Carlo JumpSampler. Default: 5 angstroms')
    parser.add_argument('--jump-rotation-scale', type=float, default=30., help='Rotational gaussian width in degrees for Monte Carlo JumpSampler. Default: 30 degrees')

    parser.add_argument('--bond-stiffness', default=48., type=float,
            help='Bond spring constant in units of energy/A^2 (default 48)')
    parser.add_argument('--angle-stiffness', default=175., type=float,
            help='Angle spring constant in units of 1/dot_product (default 175)')
    parser.add_argument('--integrated-o', default=False, action='store_true',
            help='Carry the carbonyl O as a fourth atom of every residue with its own bonded springs, instead of '+
            'placing it from N, CA and C at every force evaluation (upside3.md 7.5)')
    parser.add_argument('--o-angle-stiffness', default=175., type=float,
            help='Spring constant of the CA-C-O and O-C-N angles of an integrated O, in units of 1/dot_product '+
            '(default 175, the backbone angles\' own)')
    parser.add_argument('--o-planarity-stiffness', default=30., type=float,
            help='Spring constant holding an integrated O in the CA, C, next-N plane, in units of energy/rad^2 '+
            '(default 30, the omega spring\'s own)')
    parser.add_argument('--omega-stiffness', default=30., type=float,
            help='Omega angle spring constant in units of 1/dot_product (default 30)')

    parser.add_argument('--intensive-memory', default=False, action='store_true',
            help='Avoid sparse matrices to significantly save memory consumption. This option is suitable for large ' +
            'simulation systems, such as > 1000 amino acids.')
    parser.add_argument('--no-intensive-memory', default=False, action='store_true',
            help='Turn off the intensive memory mode.')

    parser.add_argument('--rama-library', default='',
            help='smooth Rama probability library')
    parser.add_argument('--rama-library-combining-rule', default='mixture',
            help='How to combine left and right coil distributions in Rama library '+
            '(mixture or product).  Default is mixture.')
    parser.add_argument('--trans-cis', default='', 
            help='Table of the trans-cis state for PRO.  Each line must contain 4 fields and the header line must be '+
            '"residue energy k width". '+
            '"residue" is used to specify the residue id of PRO involved in trans-cis transformation (starting from 0). ' +
            '"energy" is the energy barrier from trans state to the transition state. ' +
            '"k" is used to set the  energy barrier from cis state to the transition state: k*energy. ' +
            '"width" controls the 1/4 width (degree) of the energy barrier, at most 45 degree. ' +
            'The initial state is the omega of the initial structure.')
    parser.add_argument('--secstr-bias', default='',
            help='Bias file for secondary structure.  First line of the file must be "residue secstr energy".  '+
            'secstr must be one of "helix" or "sheet".  Bias is implemented by a simple Rama bias, hence coil bias '+
            'is not implemented.')
    parser.add_argument('--rama-sheet-mixing-energy', default='', 
            help='reference energy for sheets when mixing with coil library.  More negative numbers mean more '+
            'sheet content in the final structure.  Default is no sheet mixing.')
    parser.add_argument('--rama-param-deriv', default=False, action='store_true',
            help='generate the param deriv for rama potential')
    parser.add_argument('--reference-state-rama', default='',
            help='Do not use this unless you know what you are doing.')

    parser.add_argument('--no-backbone', dest='backbone', default=True, action='store_false',
            help='do not use rigid nonbonded for backbone N, CA, C, and CB')

    parser.add_argument('--hbond-energy', default=0.,
            help='energy for forming a protein-protein hydrogen bond.  Default is no HBond energy.')
    parser.add_argument('--hbond-exclude-residues', default=[], type=parse_segments,
            help='Residues to have neither hydrogen bond donors or acceptors')
    parser.add_argument('--loose-hbond-criteria', default=False, action='store_true',
            help='Use far more permissive angles and distances to judge HBonding.  Do not use for simulation. '+
            'This is only useful for static backbone training when crystal or NMR structures have poor '+
            'hbond geometry.')

    parser.add_argument('--rotamer-placement', default=None,
            help='rotameric sidechain library')
    parser.add_argument('--dynamic-rotamer-1body', default=False, action='store_true',
            help='Use dynamic rotamer 1body')
    parser.add_argument('--fix-rotamer', default='',
            help='Table of fixed rotamers for specific sidechains, as the .chi file PDB_to_initial_structure writes.  '+
            'The header line must be "residue restype chain resnum chi1 chi2"; the chain column is empty for a PDB '+
            'without chain ids, and chain and resnum are not read.  The restype must '+
            'match the corresponding restype in the FASTA file (intended to prevent errors).  It is permissible '+
            'to fix only a subset of rotamers.  chi1 and chi2 are in degrees.  GLY and ALA take their single state; '+
            'another residue takes the state of the --rotamer-placement library with its chi1 state and, where '+
            'chi2 tells the states apart, the nearest chi2 (modulo 180 degrees for ASP, PHE and TYR, which a half '+
            'turn of chi2 leaves unchanged), and stays free when an angle it needs is nan.')
    parser.add_argument('--rotamer-interaction', default=None,
            help='rotamer sidechain pair interaction parameters')
    parser.add_argument('--rotamer-solve-damping', default=0.4, type=float,
            help='damping factor in [0,1) for solving the sidechain placement problem')
    parser.add_argument('--cg-pair-table', default=None,
            help='CG-DM side-chain pair tables (parameters/cg_dm/sidechain_pair.h5).  Writes the short-range '+
            'pair node on its own belief propagation over rotamer states, with one bead per state')
    parser.add_argument('--cg-pair-library', default=None,
            help='the rotamer library the CG-DM beads are built on, which must be the one the tables were '+
            'derived from (parameters/<force field>/sidechain.h5).  Required by --cg-pair-table')
    parser.add_argument('--cg-bb-sc-table', default=None,
            help='CG-DM side-chain to backbone spline tables (parameters/cg_dm/bb_sc.h5).  Adds cg_bb_bead '+
            'and cg_bb_sc as a 1-body input to cg_pair_short')
    parser.add_argument('--cg-stage-a-table', default=None,
            help='Zero-initialized Stage A many-body spline correction file (stage_a.h5): burial+D2b, D1 '+
            'bb_burial_pairing_spline, D2 cg_density_pair, and D3 per-type H-bond offsets')
    parser.add_argument('--environment-potential', default='',
            help='Path to many-body environment potential')
    parser.add_argument('--environment-potential-type', default=1, type=int,
            help='The type 0 is spline-like nonlinear coupling function, 1 is the sigmoid-like coupling function')
    parser.add_argument('--environment-weights-number', default=20, type=int, choices=[20, 400],
            help='Number of independent weights of the side chain coverage in the environment coupling.  The config ' +
            'stores the library\'s 400 weights, one per pair of the CB\'s and the covering side chain\'s residue ' +
            'types.  20 (default): the parameter derivative is with respect to one weight per covering residue ' +
            'type, shared by every CB residue type (the trained form); 400: every weight is independent.')
    parser.add_argument('--vector-CA-CO', default=False, action='store_true', help='use vector CA-CO for the hemisphere orientation to be compatible with FF2.0 ')
    parser.add_argument('--bb-environment-potential', default='',
            help='Path to many-body environment potential for backbone')
    parser.add_argument('--use-heavy-atom-coverage', default=False, action='store_true',
            help='include heavy atoms on backbone when count the coverage for H/O')

    parser.add_argument('--surface', default=False, action='store_true',
            help='the lipid-facing score of each residue, which --channel-membrane-potential reads')
    parser.add_argument('--surface-included-residues', default=[], type=parse_segments,
            help='residues that take part in the lipid-facing score, as candidates and as occluders, in a form like '
            '10-13,17,19-21; the default is every residue')

    parser.add_argument('--membrane-thickness', default=None, type=float,
            help='Thickness of the membrane in angstroms for use with --membrane-potential.')
    parser.add_argument('--channel-membrane-potential', default='',
            help='Parameter file (.h5 format) for membrane potential with channel information. User must also supply --membrane-thickness.')
    parser.add_argument('--membrane-potential', default='',
            help='Parameter file (.h5 format) for membrane potential. User must also supply --membrane-thickness.')

    parser.add_argument('--use-curvature', default=False, action='store_true', help='model the curvature layers of lipid.')
    parser.add_argument('--curvature-radius', default=1000., type=float,
            help='Curvature radius of the membrane in angstroms for use with --membrane-potential and --use-curvature.')
    parser.add_argument('--curvature-sign', default=1., type=int,
            help='Curvature sign of the membrane (1 for positive curvature,  -1 for negative curvature)')

    parser.add_argument('--membrane-exclude-residues', default=[], type=parse_segments,
            help='Residues that do not participate in the --membrane-potential (same format as --restraint-group).' +
                 'User must also supply --membrane-potential.')

    parser.add_argument('--hb-scale', default=1., type=float, help='Scaling for hbond potential')
    parser.add_argument('--env-scale', default=1., type=float, help='Scaling for environment potentials')
    parser.add_argument('--rot-scale', default=1., type=float, help='Scaling for rotamer pair potential')
    parser.add_argument('--memb-scale', default=1., type=float, help='Scaling for membrane potential')

    args = parser.parse_args()

    require_affine = False
    require_rama = False
    require_backbone_point = False
    require_weighted_pos = False

    fasta_seq_with_cpr, cis = read_fasta(open(args.fasta))
    fasta_seq = np.array([(x if x != 'CPR' else 'PRO') for x in fasta_seq_with_cpr])  # most potentials don't care about CPR

    global n_atom, t, potential, n_chains, chain_first_residue, chain_starts, rl_chains, use_intensive_memory
    global atoms_per_res, hbond_node_name

    n_res = len(fasta_seq)
    atoms_per_res = 4 if args.integrated_o else 3
    if args.integrated_o: hbond_node_name = 'infer_H_read_O'
    n_atom = atoms_per_res*n_res

    use_intensive_memory = False
    if n_res > 1000:
        use_intensive_memory = True

    t = tb.open_file(args.output,'w')

    input = t.create_group(t.root, 'input')
    create_array(input, 'sequence', obj=fasta_seq_with_cpr)


    # the chains, read before the initial structure, whose carbonyl O needs each chain's last residue:
    #---------------------------------------------

    n_chains = 1
    chain_first_residue = np.array([], dtype='int32')
    if args.chain_break_from_file:
        # PDB_to_initial_structure --record-chain-breaks writes the file for a single chain too
        with open(args.chain_break_from_file) as infile:
            chain_dat = list(infile)
        has_rl_info = len(chain_dat) > 2
        chain_first_residue = np.array(chain_dat[0].split(), dtype='int32')
        chain_counts = np.array(chain_dat[1].split(), dtype='int32')
        print ("chain_first_residue:", chain_first_residue)
        print ("chain_counts:", chain_counts)
        n_chains = chain_first_residue.size+1
        if has_rl_info:
            rl_chains_actual = np.array(chain_dat[2].split(), dtype='int32')
            rl_chains = np.array(chain_dat[3].split(), dtype='int32')
            print ("rl_chains_actual:", rl_chains_actual)
            print ("rl_chains:", rl_chains)
        else:
            rl_chains = None

        print ()
        print ("n_chains:", n_chains)


    # the initial structure:
    #---------------------------------------------

    if args.initial_structure:
        init_pos = np.load(args.initial_structure)
        assert init_pos.shape == (3*n_res, 3)

    if args.target_structure:
        def f():
            # little function closure to protect the namespace from ever seeing the target structure
            target_pos = np.load(args.target_structure)
            assert target_pos.shape == (3*n_res, 3)
            g_target = t.create_group(t.root, 'target')
            if args.integrated_o: target_pos = insert_carbonyl_O(target_pos)
            target_pos = target_pos[:,:,None]
            t.create_array(t.root.target, 'pos', obj=target_pos[:,:,0])
        f()

    # The backbone is built and transformed with three atoms per residue, then the carbonyl O rows are inserted;
    # the placement turns with a rigid transformation, so the order of the two does not matter
    bb_pos = np.zeros((3*n_res, 3), dtype='f4')
    if args.initial_structure:
        bb_pos[:] = init_pos
    else:
        bb_pos[:] = random_initial_config(len(fasta_seq))

    if args.spatial_transform_from_table:
        bb_pos[:] = apply_spatial_transformation(bb_pos, args.spatial_transform_from_table)

    pos = np.zeros((n_atom, 3, 1), dtype='f4')
    pos[:,:,0] = insert_carbonyl_O(bb_pos) if args.integrated_o else bb_pos

    create_array(input, 'pos', obj=pos)
    if args.integrated_o:  # the layout a reader has to know about; its absence is the three-atom layout
        t.root.input.pos._v_attrs.atoms_per_residue = atoms_per_res

    if args.intensive_memory:
        use_intensive_memory = True
    if args.no_intensive_memory:
        use_intensive_memory = False


    # the chains:
    #---------------------------------------------

    if args.chain_break_from_file:
        if chain_first_residue.size:
            break_grp = t.create_group("/input","chain_break","Indicates that multi-chain simulation and removal of bonded potential terms accross chains requested")
            t.create_array(break_grp, "chain_first_residue", chain_first_residue, "Contains array of chain first residues, apart from residue 0")
            t.create_array(break_grp, "chain_counts", chain_counts, "Counts of (broken) chains for each actual chain")
            if has_rl_info:
                t.create_array(break_grp, "rl_chains_actual", rl_chains_actual, "Numbers of actual receptor and ligand chains")
                t.create_array(break_grp, "rl_chains", rl_chains, "Numbers of receptor and ligand chains")    

        chain_starts = np.array(chain_first_residue)*atoms_per_res
        chain_starts = np.append([0], chain_starts)

    # record the commands and options
    #---------------------------------------------

    args_group = t.create_group(input, 'args')
    for k,v in sorted(vars(args).items()):
        args_group._v_attrs[k] = v
    args_group._v_attrs['invocation'] = ' '.join(sys.argv[:])


    # potential 
    #---------------------------------------------

    potential = t.create_group(input,  'potential')

    # bonded terms

    write_dist_spring(args)
    write_angle_spring(args)
    if args.trans_cis:
        write_omega_spring2(parser, args, fasta_seq_with_cpr, cis, args.trans_cis)
    else:
        write_omega_spring1(args, cis)
    if args.integrated_o:
        write_o_planarity_spring(args)

    if args.rama_library:
        require_rama = True
        if args.trans_cis:
            if args.secstr_bias or args.rama_param_deriv:
                parser.error('--trans-cis writes its own Ramachandran maps, which take neither --secstr-bias '
                             'nor --rama-param-deriv')
            write_rama_map_pot2(parser, fasta_seq_with_cpr, args.rama_library, args.trans_cis, 
                                args.rama_sheet_mixing_energy, args.rama_library_combining_rule)
        else:
            write_rama_map_pot(fasta_seq_with_cpr, args.rama_library, args.rama_sheet_mixing_energy,
                args.secstr_bias, args.rama_library_combining_rule, args.rama_param_deriv)
    else:
        eprint('WARNING: running without any Rama potential !!!')


    # hack to fix reference state issues for Rama potential
    if args.reference_state_rama:
        # define correction
        ref_state_cor =  np.log(cPickle.load(open(args.reference_state_rama, 'rb'), encoding='latin1'))
        ref_state_cor -= ref_state_cor.mean()

        grp = t.create_group(potential, 'rama_map_pot_ref')
        grp._v_attrs.arguments = np.array([b'rama_coord'])
        grp._v_attrs.log_pot = 0

        create_array(grp, 'residue_id',   obj=np.arange(len(fasta_seq)))
        create_array(grp, 'rama_map_id',  obj=np.zeros(len(fasta_seq), dtype='i4'))
        create_array(grp, 'rama_pot',     obj=ref_state_cor[None])

    # nonbonded terms

    if args.backbone:
        require_affine = True
        write_backbone_pair(fasta_seq)

    if args.hbond_energy:
        if args.integrated_o:
            write_infer_H_read_O(fasta_seq, args.hbond_exclude_residues)
        else:
            write_infer_H_O (fasta_seq, args.hbond_exclude_residues)
        write_count_hbond(fasta_seq, args.loose_hbond_criteria )
        write_short_hbond(fasta_seq, args.hbond_energy)#, args.hbond_energy_patterns)

    sc_node_name = ''
    if args.rotamer_placement:
        require_rama = True
        require_affine = True
        sc_node_name, pl_node_name = write_rotamer_placement(
                fasta_seq, args.rotamer_placement, args.dynamic_rotamer_1body, args.fix_rotamer)

    if args.hbond_energy and sc_node_name:
        write_rotamer_backbone(fasta_seq, args.rotamer_interaction, sc_node_name)

    if args.rotamer_interaction:
        # must be after write_count_hbond if hbond_coverage is used
        write_rotamer(fasta_seq, args.rotamer_interaction, args.rotamer_solve_damping, sc_node_name, pl_node_name)

    if args.cg_pair_table:
        if not args.cg_pair_library:
            parser.error('--cg-pair-table needs --cg-pair-library, the rotamer library its beads are built on.')
        require_affine = True
        require_rama = True     # the 1-body rotamer prior is a map over (phi, psi)
        write_cg_pair(fasta_seq, args.cg_pair_table, args.cg_pair_library, args.rotamer_solve_damping,
                      bb_sc_table=args.cg_bb_sc_table)
        if args.cg_stage_a_table:
            write_cg_stage_a(fasta_seq, args.cg_stage_a_table, args.cg_pair_table)


    # multibody terms

    if args.environment_potential:
        if args.rotamer_placement is None:
            parser.error('--rotamer-placement is required, based on other options.')
        require_weighted_pos = True     
        write_environment(fasta_seq, args.environment_potential, sc_node_name, args.environment_potential_type, args.environment_weights_number, args.vector_CA_CO)

    if args.bb_environment_potential:
        if not args.environment_potential:
            parser.error('--bb-environment-potential requires --environment-potential')
        if not args.hbond_energy:
            parser.error('--bb-environment-potential requires --hbond-energy, whose infer_H_O it reads')
        require_weighted_pos = True     
        write_bb_environment(fasta_seq, args.environment_potential, sc_node_name, args.bb_environment_potential, args.use_heavy_atom_coverage)


    # membrance potential

    if args.use_curvature:
        if args.curvature_sign not in (1, -1):
            parser.error('--curvature-sign must be 1 or -1')
        if args.membrane_thickness is None or not (args.curvature_radius > 0.5*args.membrane_thickness):
            parser.error('--use-curvature needs --membrane-thickness and a --curvature-radius above half of it, '
                         'where the membrane has both leaflets')
        if args.surface:
            parser.error('--surface turns the protein about the z axis, a flat membrane\'s normal, so it cannot serve '
                         '--use-curvature')

    if args.surface:
        require_backbone_point = True
        write_surface_coord(fasta_seq, args.surface_included_residues)

    if args.channel_membrane_potential:
        if args.membrane_thickness is None:
            parser.error('--channel-membrane-potential requires --membrane-thickness')
        if not args.surface:
            parser.error('--channel-membrane-potential requires --surface')
        if not args.environment_potential or args.environment_potential_type != 1:
            parser.error('--channel-membrane-potential requires --environment-potential with '
                         '--environment-potential-type 1, whose sigmoid coupling weights it reads')
        if not args.hbond_energy:
            parser.error('--channel-membrane-potential requires --hbond-energy, whose protein_hbond it reads')
        require_backbone_point = True
        write_membrane_potential4(fasta_seq,
                                 args.channel_membrane_potential,
                                 args.membrane_thickness,
                                 args.membrane_exclude_residues)

    if args.membrane_potential:
        if args.membrane_thickness is None:
            parser.error('--membrane-potential requires --membrane-thickness')
        if not args.environment_potential or args.environment_potential_type != 1:
            parser.error('--membrane-potential requires --environment-potential with '
                         '--environment-potential-type 1, whose sigmoid coupling weights it reads')
        if not args.hbond_energy:
            parser.error('--membrane-potential requires --hbond-energy, whose protein_hbond it reads')
        require_backbone_point = True
        write_membrane_potential3(fasta_seq,
                                 args.membrane_potential,
                                 args.membrane_thickness,
                                 args.membrane_exclude_residues,
                                 args.use_curvature,
                                 args.curvature_radius,
                                 args.curvature_sign)

    if require_backbone_point:
        require_affine = True
        write_CB(fasta_seq)

    if require_weighted_pos:
        write_weighted_pos(sc_node_name, pl_node_name)

    if require_rama:
        write_rama_coord2()

    if require_affine:
        write_affine_alignment(len(fasta_seq))


    # if we have the necessary information, write pivot_sampler
    if require_rama and 'rama_map_pot' in potential:

        if n_chains > 1:
            # Need to add one atom past the last atom so that the last chain is processed
            chain_starts_plus = np.append(chain_starts, n_atom)

            if rl_chains is None:
                # range covers each individual chain
                jump_atom_range = np.array([[chain_starts_plus[i], chain_starts_plus[i+1]] for i in range(n_chains)], dtype='int32')
            else:
                # Add ranges of all chains in receptor and ligand for collective jumps
                jump_atom_range = np.array([[chain_starts_plus[0], chain_starts_plus[rl_chains[0]]]])
                jump_atom_range = np.append(jump_atom_range, [[chain_starts_plus[rl_chains[0]], chain_starts_plus[-1]]], axis=0)

            jump_sigma_trans = np.array([args.jump_length_scale]*len(jump_atom_range), dtype='float32')
            jump_sigma_rot   = np.array([args.jump_rotation_scale*np.pi/180.]*len(jump_atom_range), dtype='float32') # Converts to radians

            print ()
            print ("jump atom_range:\n{}\nsigma_trans:\n{}\nsigma_rot:\n{}\n".format(jump_atom_range, jump_sigma_trans, jump_sigma_rot))

            jump_grp = t.create_group("/input","jump_moves","JumpSampler Params")
            t.create_array(jump_grp, "atom_range",  jump_atom_range,  "First, last atom num demarking each chain")
            t.create_array(jump_grp, "sigma_trans", jump_sigma_trans, "Translational gaussian width")
            t.create_array(jump_grp, "sigma_rot",   jump_sigma_rot,   "Rotational gaussian width")
        else:
            grp = t.create_group(input, 'pivot_moves')
            pivot_atom = potential.rama_coord.id[:]
            non_terminal_residue = np.array([not(np.int64(-1).astype(pivot_atom.dtype) in tuple(x))
                for x in pivot_atom])

            create_array(grp, 'proposal_pot',  potential.rama_map_pot.rama_pot[:])
            create_array(grp, 'pivot_atom',    pivot_atom[non_terminal_residue])
            create_array(grp, 'pivot_restype', potential.rama_map_pot.rama_map_id_all[:][non_terminal_residue])
            # The range starts at the pivoted residue's C, the first atom a psi rotation moves, so every later atom
            # moves with it whatever the layout puts between C and the next N
            create_array(grp, 'pivot_range',   np.column_stack((grp.pivot_atom[:,3],np.zeros(sum(non_terminal_residue),'i')+n_atom)))

    # Scale potential if requested
    apply_param_scale(args.hb_scale, args.env_scale, args.rot_scale, args.memb_scale)

    t.close()

if __name__ == '__main__':
    main()
