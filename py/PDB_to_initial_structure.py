#!/usr/bin/env python

import prody
import numpy as np
import sys
import argparse
import tables
import collections
import re

np.set_printoptions(precision=2,suppress=True)
deg = np.pi/180.

three_letter_aa = dict(
        A='ALA', C='CYS', D='ASP', E='GLU',
        F='PHE', G='GLY', H='HIS', I='ILE',
        K='LYS', L='LEU', M='MET', N='ASN',
        P='PRO', Q='GLN', R='ARG', S='SER',
        T='THR', V='VAL', W='TRP', Y='TYR')

nonstandard_restype_conversion = dict(
        MSE='MET',  # selenomethionine
        HSD='HIS', HSE='HIS', HSP='HIS',  # CHARMM histidine protonation states
        HID='HIS', HIE='HIS', HIP='HIS',  # AMBER histidine protonation states
        CYX='CYS', CYM='CYS',             # AMBER disulfide-bonded and deprotonated cysteine
        ASH='ASP', GLH='GLU', LYN='LYS',  # AMBER neutral aspartate, glutamate and lysine
        LYR='LYS',                        # lysine bound to retinal (rhodopsins)
        )

one_letter_aa = dict([(v,k) for k,v in three_letter_aa.items()])
one_letter_aa['CPR'] = 'P'  # cis proline

def fasta_code(restype, cis):
    '''a residue's FASTA letter, after a * when the peptide bond before it is cis'''
    return ('*' if cis else '') + one_letter_aa[restype]

def vmag(x):
    assert x.shape[-1] == 3
    return np.sqrt(np.sum(x**2,axis=-1))

def dihedral(x1,x2,x3,x4):
    '''four atom dihedral angle in radians'''
    b1 = x2-x1
    b2 = x3-x2
    b3 = x4-x3
    b2b3 = np.cross(b2,b3)
    b2mag = np.sqrt(np.sum(b2**2, axis=-1))
    return np.arctan2(
            b2mag * (b1*b2b3).sum(axis=-1),
            (np.cross(b1,b2) * b2b3).sum(axis=-1))

Residue = collections.namedtuple('Residue', 'resnum chain restype cis phi psi omega N CA C CB CG CD chi1 chi2')

def read_residues(chain):
    ignored_restypes = dict()

    residues = []
    for res in chain.iterResidues():
        restype = res.getResname()

        if restype in nonstandard_restype_conversion:
            restype = nonstandard_restype_conversion[restype]

        if restype not in one_letter_aa:
            if set(('N','CA','C')) <= set(res.getNames()):
                raise RuntimeError('Unknown amino acid %s (residue %i, chain %s); add it to nonstandard_restype_conversion'
                        % (restype, res.getResnum(), chain.getChid()))
            ignored_restypes[restype] = ignored_restypes.get(restype,0) + 1
            continue  # not an amino acid: water, ion or ligand

        if res.getIcode():
            raise RuntimeError('Residue %i%s (chain %s) has an insertion code, which the integer residue numbers of '
                    'the .chi file cannot hold; renumber the PDB sequentially' % (res.getResnum(), res.getIcode(), chain.getChid()))

        try:
            phi = prody.calcPhi(res)*deg
        except ValueError:
            phi = np.nan

        try:
            psi = prody.calcPsi(res)*deg
        except ValueError:
            psi = np.nan

        try:
            omega = prody.calcOmega(res)*deg
        except ValueError:
            omega = np.nan

        # selenomethionine's SE stands where methionine has SD
        adict   = dict(('SD' if (res.getResname(), a.getName()) == ('MSE', 'SE') else a.getName(), a.getCoords())
                       for a in res.iterAtoms())
        cg_list = [v for k,v in adict.items() if re.match("[^H]G1?$",k)]
        cd_list = [v for k,v in adict.items() if re.match("[^H]D1?$",k)]
        if len(cg_list) not in (0,1):
            print (restype, "Chain id:", chain.getChindex(), "Atom id:", [a.getIndex() for a in res.iterAtoms()] )
            raise RuntimeError('Residue %i CG-list %s has too many items'%(res.getResindex(), [k for k,v in adict.items() if re.match("[^H]G1?$",k)],))
        if len(cd_list) not in (0,1):
            raise RuntimeError('Resdiue %i CD-list %s has too many items'%(res.getResindex(), [k for k,v in adict.items() if re.match("[^H]D1?$",k)],))

        # the peptide bond before a residue is cis when the omega of the residue *before* is under 90 degrees
        cis = bool(residues) and np.abs(residues[-1].omega)<90.*deg
        r = Residue(
            res.getResnum(),
            res.getChain(),
            'CPR' if restype=='PRO' and cis else restype,
            cis,phi,psi,omega,
            adict.get('N',  np.nan*np.ones(3)),
            adict.get('CA', np.nan*np.ones(3)),
            adict.get('C',  np.nan*np.ones(3)),
            adict.get('CB', np.nan*np.ones(3)),
            cg_list[0] if cg_list else np.nan*np.ones(3),
            cd_list[0] if cd_list else np.nan*np.ones(3),
            np.nan, np.nan)
        r = r._replace(chi1=dihedral(r.N,r.CA,r.CB,r.CG), chi2=dihedral(r.CA,r.CB,r.CG,r.CD))
        residues.append(r)

    return residues, ignored_restypes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('pdb', help='input .pdb file')
    parser.add_argument('basename', help='output basename')
    parser.add_argument('--model', default=None, type=int, help='Choose only a specific model in the .pdb')
    parser.add_argument('--chains', default='', 
            help='Comma-separated list of chains to parse (e.g. --chains=A,C,E). Default is all chains.')
    parser.add_argument('--allow-unexpected-chain-breaks', default=False, action='store_true', 
            help='Do not fail on unexpected chain breaks (dangerous)')
    parser.add_argument('--record-chain-breaks', action='store_true', help='Record index of chain first residues to help automate generation of system files for multiple chains.')
    parser.add_argument('--rl-chains', default='', help='Comma-separated list of number of receptor and ligand chains. Default is no info.')
    parser.add_argument('--disable-recentering', action='store_true',
            help='If turned on, disable recentering of the structure.')
    args = parser.parse_args()
    
    if args.rl_chains:
        rl_chains = [int(num) for num in args.rl_chains.split(',')]
        if len(rl_chains) != 2:
            parser.error('--rl-chains requires exactly two comma-separated numbers')
        rl_chains_actual = rl_chains[:] # keep record of actual number of chains in case of intra-chain chain breaks

    structure = prody.parsePDB(args.pdb, model=args.model, report=False)
    print ()

    chain_ids = set(x for x in args.chains.split(',') if x)
    chains = [(ch.getChid(),read_residues(ch)) for ch in structure.iterChains() 
        if not chain_ids or ch.getChid() in chain_ids]

    missing_chains = chain_ids.difference(x[0] for x in chains)
    if missing_chains:
        print ( "ERROR: missing chain %s" % ",".join(sorted(missing_chains)), file=sys.stderr )
        sys.exit(1)

    coords = []
    sequence = []
    cis = []
    chi = []
    unexpected_chain_breaks = False
    chain_resnum = []
    chain_first_residue = []
    chain_counts = [] # Keep track of unexpected broken chain membership to actual chains

    for chain_id, (res,ignored_restype) in chains:
        print ("chain %s:" % chain_id)

        # only look at residues with complete backbones
        res = [r for r in res if np.all(np.isfinite(np.array((r.N,r.CA,r.C))))]

        print ('    found %i usable residues' % len(res))
        print ()

        for k,v in sorted(ignored_restype.items()):
            print ('    ignored restype %-3s (%i residues)'%(k,v))
        print ()

        # a chain without a usable residue (an OPM file's DUM membrane atoms) is not a chain of the protein
        if not res:
            continue
        chain_counts.append(1)

        for i,r in enumerate(res):
            if coords: # residues left by a previous chain
                dist = vmag(r.N-coords[-1])
                if dist > 2. or not i: # catch new chain anyway
                    print ('    %s chain break at residue %i (%4.1f A)' % (('UNEXPECTED' if i else 'expected  '),
                         len(coords)//3, dist))
                    if i:
                        unexpected_chain_breaks = True
                        chain_counts[-1] += 1

                    chain_first_residue.append(len(coords)//3)
                    if i and args.rl_chains:
                        if len(chain_counts)-1 < rl_chains_actual[0]:
                            rl_chains[0] += 1
                        else:
                            rl_chains[1] += 1

            coords.extend([r.N,r.CA,r.C])
            sequence.append(r.restype)
            cis.append(r.cis)
            chi.append((r.chi1,r.chi2))
            chain_resnum.append((str(chain_id),r.resnum))
        print ()
    coords = np.array(coords)
    if not args.disable_recentering:
        coords -= coords.mean(axis=0) # move com to origin
    chi = np.array(chi)

    if unexpected_chain_breaks and not args.allow_unexpected_chain_breaks:
        print( 'ERROR: see above for unexpected chain breaks, probably missing residues in crystal '+
                'structure or using a multi-chain PDB w/o proper chain labels '+
                '(--allow-unexpected-chain-breaks to suppress this error at your own risk)', file=sys.stderr)
        sys.exit(1)

    if chain_first_residue and not args.record_chain_breaks:
        print('ERROR: chain breaks at residues %s; without --record-chain-breaks and upside_config '
              '--chain-break-from-file the chains would be bonded across them'
              % ' '.join(str(i) for i in chain_first_residue), file=sys.stderr)
        sys.exit(1)

    fasta_seq = ''.join(fasta_code(s, c) for s, c in zip(sequence, cis))

    np.save('{}.initial.npy'.format(args.basename), coords) 

    with open(args.basename+'.fasta','w') as f:
        print( '> Created from %s' % args.pdb, file=f)
        nlines = int(np.ceil(len(fasta_seq)/80.))
        for nl in range(nlines):
            print(fasta_seq[80*nl:80*(nl+1)], file=f)
    
    with open(args.basename+'.chi','w') as f:
        print ('residue restype  chain  resnum      chi1     chi2', file=f)
        for nr,restype in enumerate(sequence):
            print ('% 7i %7s %5s   %6s  % 8.3f % 8.3f' % (
                    nr, restype, chain_resnum[nr][0], chain_resnum[nr][1], chi[nr,0]/deg, chi[nr,1]/deg), file=f)

    if args.record_chain_breaks:
        # written for a single chain too: upside_config refuses a --chain-break-from-file that does not exist
        with open(args.basename+'.chain_breaks','w') as f:
            print (' '.join([str(int(i)) for i in chain_first_residue]), file=f)
            print (' '.join([str(int(i)) for i in chain_counts]), file=f)
            
            if args.rl_chains:
                print ('%d %d' % (rl_chains_actual[0], rl_chains_actual[1]), file=f)
                print ('%d %d' % (rl_chains[0], rl_chains[1]), file=f)


if __name__ == '__main__':
    main()
