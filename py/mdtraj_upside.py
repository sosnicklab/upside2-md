'''Upside trajectories and structures as MDTraj objects.

Very important: all distances are in nanometers, as MDTraj requires; Upside files store Angstrom.
'''
import sys
import pickle as cp
import numpy as np
import mdtraj.core.element as el
import mdtraj as md
angstrom=0.1  # conversion to nanometer from angstrom

aa_conv_dict = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "E": "GLU",
                "Q": "GLN", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
                "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
                "Y": "TYR", "V": "VAL",}

def vmag(x):
    assert x.shape[-1] == 3
    return np.sqrt(x[...,0]**2 + x[...,1]**2 + x[...,2]**2)

def vhat(x):
    return x / vmag(x)[...,None]

def _output_groups(t):
    i=0
    while 'output_previous_%i'%i in t.root:
        yield t.get_node('/output_previous_%i'%i)
        i += 1
    if 'output' in t.root: 
        yield t.get_node('/output')
        i += 1

def traj_from_upside(seq, time, pos, chain_first_residue, chain_counts, add_extra_atoms=True):
    H_bond_length = 0.88
    O_bond_length = 1.24

    n_frame = len(pos)
    n_res = len(seq)

    try:
        seq = [str(seq[nr], 'utf-8') for nr in range(n_res)]
    except TypeError:
        pass

    seq = np.array([('PRO' if x == 'CPR' else x) for x in seq])

    ch_first = chain_first_residue[:]
    chain_first_residue = set(chain_first_residue).union(set([0,n_res]))
    assert all(x<=n_res for x in chain_first_residue)
    assert 0 in chain_first_residue

    # three atoms per residue, N, CA and C, or four with the carbonyl O integrated (up.md 5)
    stride = pos.shape[1]//n_res
    assert stride in (3,4), 'pos has %d atoms for %d residues' % (pos.shape[1], n_res)
    assert pos.shape == (n_frame, stride*n_res, 3)
    assert seq.shape == (n_res,)

    topo = md.Topology()

    # Main atoms
    expanded_pos_columns = []
    atoms = []
    last_C_atom = None  # needed for adding bonds
    atom_num = 0
    
    for ch_real, memb_count in enumerate(chain_counts):
        current_chain = topo.add_chain()

        culm_idx = sum(chain_counts[:ch_real+1])
        culm_idx_prev = sum(chain_counts[:ch_real])

        res_min = ch_first[culm_idx_prev]

        if culm_idx < len(ch_first): 
            res_upper = ch_first[culm_idx]
        else:
            res_upper = n_res

        for nr in range(res_min, res_upper):
            try:
                seq_r = str(seq[nr], 'utf-8')
            except TypeError:
                seq_r = str(seq[nr])
                
            res = topo.add_residue(seq_r, current_chain, resSeq=nr)
            atoms.append(topo.add_atom('N', el.nitrogen, res, atom_num)); atom_num+=1; N =atoms[-1]
            atoms.append(topo.add_atom('CA',el.carbon,   res, atom_num)); atom_num+=1; CA=atoms[-1]
            atoms.append(topo.add_atom('C', el.carbon,   res, atom_num)); atom_num+=1; C =atoms[-1]

            expanded_pos_columns.append(pos[:,stride*nr:stride*nr+3])
            N_pos  = expanded_pos_columns[-1][:,0]
            CA_pos = expanded_pos_columns[-1][:,1]
            C_pos  = expanded_pos_columns[-1][:,2]

            if nr not in chain_first_residue:
                topo.add_bond(last_C,N)
            topo.add_bond(N ,CA)
            topo.add_bond(CA,C)

            if add_extra_atoms:
                # Add NH
                if nr not in chain_first_residue and seq[nr] != 'PRO':
                    atoms.append(topo.add_atom('NH', el.hydrogen, res, atom_num)); atom_num+=1; H =atoms[-1]
                    topo.add_bond(N,H)

                    last_C_pos = pos[:,stride*(nr-1)+2]
                    H_pos = N_pos - H_bond_length*vhat(vhat(last_C_pos-N_pos) + vhat(CA_pos-N_pos))
                    expanded_pos_columns.append(H_pos[:,None].astype('f4'))

                # Add CB
                if seq[nr] != 'GLY':
                    atoms.append(topo.add_atom('CB', el.carbon, res, atom_num)); atom_num+=1; CB=atoms[-1]
                    topo.add_bond(CA,CB)

                    extend_dir = vhat(vhat(CA_pos-N_pos)+vhat(CA_pos-C_pos))
                    cross_dir  = np.cross(N_pos-CA_pos, C_pos-CA_pos)
                    CB_pos = CA_pos + 0.94375626*extend_dir + 0.5796686718421049*cross_dir
                    expanded_pos_columns.append(CB_pos[:,None].astype('f4'))

                # Add O
                atoms.append(topo.add_atom('O', el.oxygen, res, atom_num)); atom_num+=1; O =atoms[-1]
                topo.add_bond(C,O)

                if stride == 4:
                    O_pos = pos[:,4*nr+3]   # the O is an atom of the trajectory
                elif nr+1 not in chain_first_residue:
                    next_N_pos = pos[:,3*nr+3]
                    O_pos = C_pos - O_bond_length*vhat(vhat(CA_pos-C_pos) + vhat(next_N_pos-C_pos))
                else:
                    # Hacky placement not seriously considering sterics and angle
                    O_pos = C_pos - O_bond_length*vhat(vhat(CA_pos-C_pos) + vhat(CA_pos-N_pos))

                expanded_pos_columns.append(O_pos[:,None].astype('f4'))

            last_C = C
    xyz = np.concatenate(expanded_pos_columns,axis=1)

    # There is some weird bug related to the indices of the topology object.  Basically, the 
    # indices seem to be messed up by the fact when I didn't add them in residue order.  I will
    # continue to try to avoid issues by making a copy, which fixes numbering issues.
    topo = topo.copy()

    # VERY IMPORTANT all distances must be in nanometers for MDTraj
    return md.Trajectory(xyz=xyz*angstrom, topology=topo, time=time)

def load_upside_traj(fname, top='', stride=1, external_pos=[], from_init=False, fasta_fn='', chain_breaks_fn='', target_pos_only=False, initial_pos_only=False, add_atoms=True):
    import tables as tb

    if from_init and target_pos_only:
        raise ValueError("Cannot have both from_init and target_pos_only.")
    if (from_init and (target_pos_only or initial_pos_only)) or (target_pos_only and initial_pos_only):
        raise ValueError("Cannot have any combination of from_init, target_pos_only, and initial_pos_only.")
    if from_init and not fasta_fn:
        raise ValueError("from_init requires fasta_fn.")

    last_time = 0.
    start_frame = 0
    total_frames_produced = 0
    xyz = []
    time = []
    # Check for chain breaks in config file
    chain_first_residue = np.array([0], dtype='int32')
    chain_counts = np.array([1], dtype='int32')

    if from_init:
        xyz.append(np.load(fname))

        with open(fasta_fn) as f:
            fasta_str = ''.join(f.read().splitlines()[1:])
        seq = fasta_str.replace("*", "") # Remove CIS PRO indicators
        seq = [aa_conv_dict[aa] for aa in seq]

        if chain_breaks_fn:
            with open(chain_breaks_fn) as f:
                chain_first_residue = np.append(chain_first_residue,
                                                np.array([int(i) for i in f.readline().split()]))
                chain_counts = np.array([int(i) for i in f.readline().split()])
    else:
        with tb.open_file(fname) as t:
            if target_pos_only:
                xyz.append(t.root.target.pos[:,:,0])
            elif initial_pos_only:
                xyz.append(t.root.input.pos[:,:,0])
            else:
                for g_no, g in enumerate(_output_groups(t)):
                    # take into account that the first frame of each pos is the same as the last frame before restart
                    # attempt to land on the stride
                    sl = slice(start_frame,None,stride)
                    xyz.append(g.pos[sl,0])
                    # a continuation either restarts its clock or resumes it (momentum restarts); its first
                    # frame is the last frame before it, so align its time on that frame
                    offset = last_time - g.time[0] if g_no else 0.
                    time.append(g.time[sl]+offset)
                    last_time = g.time[-1]+offset
                    total_frames_produced += g.pos.shape[0]-(1 if g_no else 0)  # correct for first frame
                    start_frame = 1 + stride*(total_frames_produced%stride>0) - total_frames_produced%stride
        
        if top:
            tfile = top
        else:
            tfile = fname
        with tb.open_file(tfile) as ref:
            seq = ref.root.input.sequence[:]
            if 'chain_break' in ref.root.input:
                chain_first_residue = np.append(chain_first_residue, ref.root.input.chain_break.chain_first_residue[:])
                if 'chain_counts' in ref.root.input.chain_break:
                    chain_counts = ref.root.input.chain_break.chain_counts[:]
                else:
                    chain_counts = np.array([1 for i in chain_first_residue])
     
    if len(external_pos) > 0:
        if from_init or target_pos_only or initial_pos_only:
            assert external_pos.shape[1:] == xyz[0].shape[:]
        else:
            assert external_pos.shape[1:] == xyz[0].shape[1:]
        xyz = external_pos[::stride]
        time = [np.arange(len(xyz))]
    elif from_init or target_pos_only or initial_pos_only:
        xyz = np.array(xyz)
        time.append(np.zeros(1,dtype='f4'))
    else:
        xyz = np.concatenate(xyz,axis=0)
    time = np.concatenate(time,axis=0)

    return traj_from_upside(seq, time, xyz, chain_first_residue, chain_counts, add_extra_atoms=add_atoms)

def load_upside_ref(fname, add_atoms=True):
    import tables as tb

    with tb.open_file(fname) as t:
        xyz = np.array([t.root.input.pos[:,:,0]])
        time = [np.zeros(1,dtype='f4')]
        time = np.concatenate(time,axis=0)
        seq = t.root.input.sequence[:]

        chain_first_residue = np.array([0], dtype='int32')
        chain_counts = np.array([1], dtype='int32')
        if 'chain_break' in t.root.input:
            chain_first_residue = np.append(chain_first_residue, t.root.input.chain_break.chain_first_residue[:])
            if 'chain_counts' in t.root.input.chain_break:
                chain_counts = t.root.input.chain_break.chain_counts[:]
            else:
                chain_counts = np.array([1 for i in chain_first_residue])

    return traj_from_upside(seq, time, xyz, chain_first_residue, chain_counts, add_extra_atoms=add_atoms)

def extract_bb_pos_angstroms(traj):
    # extract N,CA,C positions for measurements
    bb_sele = traj.top.select("backbone")
    bb_3 =  np.array([a.index for a in traj.atom_slice(bb_sele).top.atoms if a.name in ('N','CA','C')])
    # Must convert distances to angstroms
    pos = 10.*traj.atom_slice(bb_sele).xyz[:,np.array(bb_3)]
    assert pos.shape[1] == traj.n_residues*3
    return pos
