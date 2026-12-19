#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compute reviewer-response data for proposed formal Tables S7–S9.
Full source workbooks use table-specific, numbered filenames. With no action flags, calculate S7–S9
and export the formal Table_S files automatically. --export-submission remains available
for extracting previously calculated data without recalculation.
No figure output. Figure 2 contact data and Tables S5–S6 are not re-exported.
"""
from pathlib import Path
from itertools import combinations
from io import StringIO
import argparse
import ast
import hashlib
import importlib.util
import sys
import re
import subprocess
import shutil
import tempfile

import numpy as np
import pandas as pd
from Bio import SeqIO, AlignIO
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser, NeighborSearch
from Bio.PDB.vectors import calc_dihedral
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
from urllib.request import urlopen, Request

# Load the companion script from this exact directory, not from sys.path.
# Do not silently accept an older module with incompatible output paths or schemas.
EXPECTED_SHARED_API_VERSION = "S5-S9-deduplicated-v1.5"
COMPANION_MODULE = "Figure_2_Tables_S5_S6_contact_recurrence_and_occupancy_weighted_contact_frequency_generate"


def load_companion():
    path = Path(__file__).resolve().with_name(COMPANION_MODULE + ".py")
    remedy = (
        "Replace BOTH Python scripts with the matching files from the "
        "same scripts directory. "
        "Keep config.py and the input data unchanged."
    )
    if not path.is_file():
        raise SystemExit(f"[ERROR] Companion Figure 2 script not found: {path}\n{remedy}")
    # Reject obsolete companions before executing their top-level code.
    # Legacy versions may create output directories during import.
    try:
        tree = ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path))
        versions = [node.value.value for node in tree.body
                    if isinstance(node, ast.Assign)
                    and any(isinstance(t, ast.Name) and t.id == "SHARED_API_VERSION" for t in node.targets)
                    and isinstance(node.value, ast.Constant)]
    except (OSError, SyntaxError, UnicodeError) as exc:
        raise SystemExit(f"[ERROR] Cannot inspect companion script: {path}: {exc}\n{remedy}") from exc
    if versions != [EXPECTED_SHARED_API_VERSION]:
        raise SystemExit(f"[ERROR] Incompatible companion script: {path}\n"
                         f"Expected version {EXPECTED_SHARED_API_VERSION}; found {versions or 'legacy/undefined'}.\n{remedy}")
    spec = importlib.util.spec_from_file_location(COMPANION_MODULE, path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"[ERROR] Cannot load companion script: {path}\n{remedy}")
    module = importlib.util.module_from_spec(spec)
    # Register before execution so normal Python module semantics are preserved.
    sys.modules[COMPANION_MODULE] = module
    spec.loader.exec_module(module)
    required = (
        "REVISION_DIR", "OUTPUT_DIR", "SOURCE_DATA_DIR", "SUPPLEMENTARY_DIR",
        "require", "write_excel", "publication_frame", "academic_frames",
        "read_publication_sheet", "FORMAL_TABLE_TITLES", "EXPECTED_PDBS",
        "PDB_DIR", "PDB_INFO", "REFERENCE_FASTA", "_as_list", "read_single_fasta",
        "is_protein_residue", "get_residue_atoms", "AA3_TO_1", "BACKBONE_ATOMS",
    )
    missing = [name for name in required if not hasattr(module, name)]
    version = getattr(module, "SHARED_API_VERSION", "legacy/undefined")
    if missing or version != EXPECTED_SHARED_API_VERSION:
        details = ", ".join(missing) if missing else "none"
        raise SystemExit(
            f"[ERROR] Incompatible Figure 2 companion: {path}\n"
            f"Expected version: {EXPECTED_SHARED_API_VERSION}; found: {version}\n"
            f"Missing interface attributes: {details}\n{remedy}"
        )
    return module


F = load_companion()

require = F.require
_write_excel = F.write_excel
publication_frame = F.publication_frame
EXPECTED_PDBS = F.EXPECTED_PDBS

def consolidate_ligand_rmsd_views(frames):
    """Retain the unique unordered-pair RMSD table; remove a redundant matrix only if exact."""
    matrix_name, pair_name = 'Cmu4_CA_RMSD_matrix', 'Pairwise_RMSD'
    if not {matrix_name, pair_name} <= set(frames):
        return frames, None
    matrix, pairs = frames[matrix_name], frames[pair_name]
    if 'Chain' not in matrix.columns or not {'Chain_1','Chain_2','RMSD_A'} <= set(pairs.columns):
        return frames, None
    keys = list(matrix['Chain'])
    if (len(keys) < 2 or len(set(keys)) != len(keys) or list(matrix.columns[1:]) != keys
            or len(pairs) != len(keys)*(len(keys)-1)//2):
        return frames, None
    expected = set(combinations(keys, 2))
    actual = set(zip(pairs['Chain_1'], pairs['Chain_2']))
    if actual != expected:
        return frames, None
    rebuilt = pd.DataFrame(0., index=keys, columns=keys)
    for row in pairs.itertuples(index=False):
        rebuilt.loc[row.Chain_1,row.Chain_2] = rebuilt.loc[row.Chain_2,row.Chain_1] = row.RMSD_A
    try:
        pd.testing.assert_frame_equal(matrix.set_index('Chain'), rebuilt,
                                      check_names=False, check_dtype=False, check_exact=True)
    except AssertionError:
        return frames, None
    result = dict(frames)
    del result[matrix_name]
    record = {"Worksheet": matrix_name,
              "Role": "Consolidated into Pairwise_RMSD; reconstruct the symmetric matrix from unique unordered pairs, diagonal = 0 Å, axes in sorted PDB:chain order. All distances verified exactly before consolidation.",
              "Rows": len(matrix), "Columns": len(matrix.columns)}
    print('[OK] Redundant ligand RMSD matrix consolidated into Pairwise_RMSD.')
    return result, record


def write_excel(path, frames):
    # In the ligand analysis, Chain is a composite PDB:chain key, not a bare author chain ID.
    # Correct its displayed header without changing or dropping any records.
    frames, consolidated = consolidate_ligand_rmsd_views(frames)
    public = {}
    for name, df in frames.items():
        if name in {'Cmu4_CA_RMSD_matrix', 'Interface_Local_Geometry', 'Residue_Pair_Distances', 'IgM_Chain_Summary'}:
            df = df.rename(columns={'Chain': 'PDB ID and IgM chain'})
        public[name] = publication_frame(df)
        public[name] = public[name].rename(columns={
            'Other chain contact status':'Other IgM heavy-chain contact status',
            'Minimum receptor distance (Å)':'Minimum resolved IgM–FcµR-D1 heavy-atom distance (Å)',
            'Other chain min distance (Å)':'Minimum distance to other IgM heavy chains (Å)',
            'Other contact chain ids':'Contacting other IgM heavy-chain IDs',
            'Other chain min distance (Å) n':'Other-chain distance: evaluable IgM chains (n)',
            'Other chain min distance (Å) median':'Median minimum other-chain distance (Å)',
            'Other chain min distance (Å) min':'Minimum of minimum other-chain distances (Å)',
            'Other chain min distance (Å) max':'Maximum of minimum other-chain distances (Å)',
            'J chain min distance (Å)':'Minimum IgM–J-chain distance (Å)',
            'J chain min distance (Å) n':'J-chain distance: evaluable IgM chains (n)',
            'J chain min distance (Å) median':'Median minimum J-chain distance (Å)',
            'J chain min distance (Å) min':'Minimum of minimum J-chain distances (Å)',
            'J chain min distance (Å) max':'Maximum of minimum J-chain distances (Å)',
        })
        if name in {'Hub_Local_Summary','Interface_Local_Geometry'}:
            status_col='Other IgM heavy-chain contact status'
            if status_col in public[name]:
                public[name][status_col]=public[name][status_col].replace({'Detected':'1','Not detected':'0'})
        if name == "Hub_Local_Summary":
            context_col='J context'
            public[name][context_col]=public[name][context_col].replace({'Detected IgM-chain/J contact':'1','No IgM-chain/J contact detected':'0','J chain not modeled':'—'})
            # These counts are ligand (IgM) chains, not receptor chains.
            public[name] = public[name].rename(columns={"Total modeled receptor chains": "Total modeled IgM chains"})
    formal = {'Cysteine_Contact_Summary': 'S7', 'Disulfide_Summary': 'S7',
              'Hub_Local_Summary': 'S8', 'Residue_Correspondence': 'S9'}
    index = pd.DataFrame([{"Worksheet": name, "Role": f"Source for Supplementary Table {formal[name]}" if name in formal else "Supporting data (retain in repository)", "Rows": len(df), "Columns": len(df.columns)} for name, df in public.items()])
    if consolidated is not None:
        index = pd.concat([index, pd.DataFrame([consolidated])], ignore_index=True)
    _write_excel(path, F.academic_frames({"Contents": index, **public}))


LO, HI = 449, 558
HUB = {465,466,467,468}

def ligand_check(ok,msg):
    if not ok: raise ValueError(msg)

def amap(res): return {a.name:a for a in F.get_residue_atoms(res)}

def fit(moving, fixed):
    x,y=np.asarray(moving,float),np.asarray(fixed,float)
    a,b=x.mean(0),y.mean(0)
    u,_,vt=np.linalg.svd((x-a).T@(y-b))
    d=np.eye(3); d[-1,-1]=np.linalg.det(u@vt)
    rot=u@d@vt
    return rot,b-a@rot

def chi1(res):
    a=amap(res)
    # First side-chain torsion, with standard atom nomenclature. Gly/Ala NA.
    fourth={'VAL':'CG1','ILE':'CG1','THR':'OG1','SER':'OG','CYS':'SG'}.get(res.resname,'CG')
    names=['N','CA','CB',fourth]
    if not all(n in a for n in names): return np.nan
    return float(np.degrees(calc_dihedral(*(a[n].get_vector() for n in names))))

def interchain_context(residue_atoms, other_atoms, tree):
    """Resolved heavy-atom geometry to other IgM chains, excluding self.

    Missing coordinates are not a negative contact. Distances are not truncated
    at 4.5 Å; the threshold is used only for the binary contact classification.
    """
    if not residue_atoms:
        return {'Other_chain_contact_status':'Source residue coordinates absent',
                'Other_chain_min_distance_A':np.nan, 'Other_contact_chain_ids':None}
    if tree is None:
        return {'Other_chain_contact_status':'Other IgM chain coordinates absent',
                'Other_chain_min_distance_A':np.nan, 'Other_contact_chain_ids':None}
    xyz=np.asarray([a.coord for a in residue_atoms],float)
    dist,_=tree.query(xyz,k=1)
    near=tree.query_ball_point(xyz,4.5)
    ids=sorted({other_atoms[i].get_parent().get_parent().id for hit in near for i in hit})
    minimum=float(np.min(dist))
    ligand_check(bool(ids)==(minimum<=4.5), 'Other-chain distance/contact inconsistency')
    return {'Other_chain_contact_status':'Detected' if ids else 'Not detected',
            'Other_chain_min_distance_A':minimum,'Other_contact_chain_ids':','.join(ids) if ids else None}


def ligand_analysis(out,ref_id):
    out.mkdir(parents=True,exist_ok=True)
    ligand_check(set(F.PDB_INFO)==EXPECTED_PDBS,'PDB_INFO must contain exactly the seven original structures')
    parser=PDBParser(QUIET=True); domains={}; meta={}; all_contacts=[]; sequences={}; interchain={}; receptor_minima={}
    manifest=[]
    for pdb in sorted(EXPECTED_PDBS):
        path=Path(F.PDB_DIR)/f'{pdb}.pdb'
        if not path.is_file(): raise FileNotFoundError(path)
        models=list(parser.get_structure(pdb,str(path)))
        ligand_check(len(models)==1,f'{pdb}: expected one model')
        model=models[0]; cfg=F.PDB_INFO[pdb]
        igids=F._as_list(cfg['Ig']); fcids=F._as_list(cfg['Fc']); jids=F._as_list(cfg['J']) if cfg.get('J') else []
        ligand_check(igids and fcids and all(len(set(ids))==len(ids) for ids in (igids,fcids,jids))
                     and not set(igids)&set(fcids) and not set(jids)&(set(igids)|set(fcids)),
                     f'{pdb}: invalid or overlapping chain lists')
        ligand_check(all(c in model for c in igids+fcids+jids),f'{pdb}: missing configured chain')
        manifest.append({'PDB_ID':pdb,'SHA256':hashlib.sha256(path.read_bytes()).hexdigest(),'IgM_chains':','.join(igids),'FcµR_chains':','.join(fcids),'J_chains':','.join(jids)})
        # Same author-number range as Panel A; verify receptor reference identity explicitly.
        refseq,_,_=F.read_single_fasta(F.REFERENCE_FASTA)
        fc_atoms=[]
        for c in fcids:
            for r in model[c]:
                if F.is_protein_residue(r) and 18<=r.id[1]<=124:
                    ligand_check(not r.id[2].strip() and F.AA3_TO_1.get(r.resname)==refseq[r.id[1]-1],f'{pdb}:{c}:{r.id} FcµR numbering/sequence mismatch')
                    fc_atoms.extend(F.get_residue_atoms(r))
        ligand_check(fc_atoms,f'{pdb}: no FcµR atoms'); ns=NeighborSearch(fc_atoms)
        receptor_tree=cKDTree(np.asarray([a.coord for a in fc_atoms],float))
        jatoms=[a for c in jids for r in model[c] if F.is_protein_residue(r) for a in F.get_residue_atoms(r)]
        jtree=cKDTree(np.asarray([a.coord for a in jatoms],float)) if jatoms else None
        # All configured IgM protein heavy atoms (not glycans or other proteins).
        ig_atoms={c:[a for r in model[c] if F.is_protein_residue(r) for a in F.get_residue_atoms(r)] for c in igids}
        for c in igids:
            key=f'{pdb}:{c}'; rs={}
            other_atoms=[a for oc in igids if oc!=c for a in ig_atoms[oc]]
            other_tree=cKDTree(np.asarray([a.coord for a in other_atoms],float)) if other_atoms else None
            for r in model[c]:
                if not F.is_protein_residue(r) or not LO<=r.id[1]<=HI: continue
                n=r.id[1]; ligand_check(not r.id[2].strip() and n not in rs,f'{key}: ambiguous numbering {r.id}')
                rs[n]=r; sequences.setdefault(n,set()).add(r.resname)
            ligand_check(len(rs)>=70,f'{key}: insufficient Cmu4 coordinates; verify numbering')
            domains[key]=rs
            chain_atoms=ig_atoms[c]
            ca={n:amap(r)['CA'].coord for n,r in rs.items() if 'CA' in amap(r)}
            jmin=float(jtree.query(np.asarray([a.coord for a in chain_atoms],float),k=1)[0].min()) if jtree is not None and chain_atoms else np.nan
            meta[key]={'PDB_ID':pdb,'IgM_chain':c,'Cmu4_resolved_residues':len(rs),'Cmu4_CA_count':len(ca), 'J_chain_modelled':bool(jatoms),'IgM_chain_has_J_contact_4p5A':bool(jmin<=4.5) if np.isfinite(jmin) else None,'J_chain_min_distance_A':jmin}
            for n,r in rs.items():
                selected_atoms=F.get_residue_atoms(r)
                interchain[(key,n)]=interchain_context(selected_atoms,other_atoms,other_tree)
                receptor_minima[(key,n)]=float(receptor_tree.query(np.asarray([a.coord for a in selected_atoms],float),k=1)[0].min()) if selected_atoms else np.nan
                for a in selected_atoms:
                    for b in ns.search(a.coord,4.5):
                        fr=b.get_parent(); all_contacts.append((key,n,r.resname,b.get_parent().get_parent().id,fr.id[1],fr.resname,float(np.linalg.norm(a.coord-b.coord))))
    ligand_check(all(len(v)==1 for v in sequences.values()),'IgM author-position amino acid mismatch: verify cross-PDB sequence mapping before analysis')
    ligand_check(ref_id in domains,f'Reference not found: {ref_id}')
    contacts=pd.DataFrame(all_contacts,columns=['Chain','IgM_position','IgM_aa','FcµR_chain','FcµR_position','FcµR_aa','Distance_A'])
    ligand_check(not contacts.empty,'No contacts detected')
    contacts=contacts.groupby(['Chain','IgM_position','IgM_aa','FcµR_chain','FcµR_position','FcµR_aa'],as_index=False).Distance_A.min()
    positions=sorted(set(contacts.IgM_position)|HUB)
    keys=sorted(domains); coords={k:{n:np.asarray(amap(r)['CA'].coord,float) for n,r in domains[k].items() if 'CA' in amap(r)} for k in keys}
    common=sorted(set.intersection(*(set(coords[k]) for k in keys)))
    ligand_check(len(common)>=70,'Too few shared Cmu4 CA positions; verify mapping')
    # Identical fitting positions for every comparison, including all resolved shared Cmu4 CA atoms.
    xyz={k:np.array([coords[k][n] for n in common]) for k in keys}
    matrix=pd.DataFrame(0.,index=keys,columns=keys); pair_rows=[]
    for a,b in combinations(keys,2):
        R,t=fit(xyz[b],xyz[a]); rmsd=float(np.sqrt(np.mean(np.sum((xyz[b]@R+t-xyz[a])**2,axis=1))))
        matrix.loc[a,b]=matrix.loc[b,a]=rmsd
        pair_rows.append({'Chain_1':a,'Chain_2':b,'Shared_fit_CA':len(common),'RMSD_A':rmsd})
    rows=[]
    for k in keys:
        R,t=fit(xyz[k],xyz[ref_id]); rmsd=float(np.sqrt(np.mean(np.sum((xyz[k]@R+t-xyz[ref_id])**2,axis=1))))
        meta[k]['RMSD_to_reference_A']=rmsd
        for n in positions:
            r=domains[k].get(n); rr=domains[ref_id].get(n); available=r is not None and rr is not None
            ca_dist=bb_rmsd=np.nan
            if available:
                a,b=amap(r),amap(rr)
                if 'CA' in a and 'CA' in b: ca_dist=float(np.linalg.norm(a['CA'].coord@R+t-b['CA'].coord))
                names=[x for x in ['N','CA','C','O'] if x in a and x in b]
                if len(names)==4: bb_rmsd=float(np.sqrt(np.mean([np.linalg.norm(a[x].coord@R+t-b[x].coord)**2 for x in names])))
            angle=chi1(r) if r is not None else np.nan; refangle=chi1(rr) if rr is not None else np.nan
            angle_delta=abs((angle-refangle+180)%360-180) if np.isfinite(angle) and np.isfinite(refangle) else np.nan
            q=contacts[(contacts.Chain==k)&(contacts.IgM_position==n)]
            rows.append({'Chain':k,'Reference':ref_id,'IgM_author_position':n,'AA':next(iter(sequences[n])) if n in sequences else None,'Resolved_in_chain':r is not None,'CA_displacement_A':ca_dist,'Backbone_RMSD_A':bb_rmsd,'Chi1_deg':angle,'Absolute_circular_Chi1_difference_deg':angle_delta,'Receptor_contact_evaluable':bool(F.get_residue_atoms(r)) if r is not None else False,'Detected_receptor_contact':bool(len(q)) if r is not None and F.get_residue_atoms(r) else None,'Minimum_detected_contact_distance_A':q.Distance_A.min() if len(q) else np.nan,'Minimum_receptor_distance_A':receptor_minima.get((k,n),np.nan), **interchain.get((k,n),{'Other_chain_contact_status':'Source residue coordinates absent','Other_chain_min_distance_A':np.nan,'Other_contact_chain_ids':None})})
    # Formal S8: descriptive summaries of the predeclared interface hub (465–468).
    # J context is based on any detected IgM-chain/J-chain contact, not Cµ4 proximity.
    local = pd.DataFrame(rows)
    hub = local[local.IgM_author_position.isin(HUB)].copy()
    hub["J_context"] = hub.Chain.map(lambda k: (
        "J chain not modeled" if not meta[k]["J_chain_modelled"] else
        "Detected IgM-chain/J contact" if meta[k]["IgM_chain_has_J_contact_4p5A"] else
        "No IgM-chain/J contact detected"))
    hub["PDB_ID"] = hub.Chain.map(lambda k: meta[k]["PDB_ID"])
    hub["J_chain_min_distance_A"] = hub.Chain.map(lambda k: meta[k]["J_chain_min_distance_A"])
    summary_rows = []
    for (pdb, pos, context, other_context), g in hub.groupby(["PDB_ID", "IgM_author_position", "J_context", "Other_chain_contact_status"], sort=True):
        rec = {"PDB_ID": pdb, "IgM_author_position": int(pos), "AA": next(iter(sequences.get(pos, {None}))),
               "Reference": ref_id, "J_context": context, "Other_chain_contact_status":other_context, "Chains_total": len(g),
               "Resolved_chains": int(g.Resolved_in_chain.sum()),
               "Contact_evaluable_chains": int(g.Receptor_contact_evaluable.sum()), "Contact_positive_chains": int(g.Detected_receptor_contact.eq(True).sum())}
        for col in ("CA_displacement_A", "Backbone_RMSD_A", "Absolute_circular_Chi1_difference_deg", "Other_chain_min_distance_A", "J_chain_min_distance_A"):
            v = g[col].dropna()
            rec.update({col+"_n": len(v), col+"_median": v.median() if len(v) else np.nan,
                        col+"_min": v.min() if len(v) else np.nan, col+"_max": v.max() if len(v) else np.nan})
        summary_rows.append(rec)
    ligand_check(sum(x['Chains_total'] for x in summary_rows)==len(hub)==len(keys)*len(HUB), 'S8 grouping lost observations')
    # One workbook; full local data and all global RMSD records are retained.
    write_excel(out/'Table_S8_IgM_Cµ4_structural_heterogeneity_source_data.xlsx', {
        'Hub_Local_Summary':pd.DataFrame(summary_rows),
        'Cmu4_CA_RMSD_matrix':matrix.rename_axis('Chain').reset_index(),
        'Pairwise_RMSD':pd.DataFrame(pair_rows),
        'Interface_Local_Geometry':pd.DataFrame(rows),
        'Residue_Pair_Distances':contacts,
        'IgM_Chain_Summary':pd.DataFrame.from_dict(meta,orient='index').rename_axis('Chain').reset_index(),
        'Shared_CA_Positions':pd.DataFrame({'Shared_CA_author_position':common}),
        'Input_manifest':pd.DataFrame(manifest),
        'Analysis_Definitions':pd.DataFrame([
            {'Item':'Formal summary scope','Definition':'Predeclared Fcµ-Cµ4 author positions 465–468; all other detected interface positions are retained in Interface_Local_Geometry.'},
            {'Item':'J context','Definition':'Fcµ chain with at least one resolved heavy-atom contact to a configured J chain (≤4.5 Å), or no detected contact, or no configured J-chain atoms; not a Cµ4-specific J contact measure. Codes: 1 = contact; 0 = no contact within the cutoff among resolved atoms; — = J-chain coordinates unavailable. Minimum distance is calculated without a cutoff when both partners have resolved atoms.'},
            {'Item':'Other IgM chain context','Definition':'Residue-specific heavy-atom distance to any other configured Fcµ chain (excludes self, FcµR, J chain and nonprotein atoms). Contact ≤4.5 Å. Nearest distance is not cutoff-truncated. Codes: 1 = contact; 0 = no contact within the cutoff among resolved atoms. Absent source/target coordinates retain their specific status. Chain IDs identify detected partners.'},
            {'Item':'Receptor distance','Definition':'Minimum resolved heavy-atom distance from the Fcµ residue to any configured FcµR-D1 chain, without a cutoff. The existing minimum detected contact distance is retained separately; missing source coordinates are unavailable.'},
            {'Item':'Local geometry reference','Definition':f'Each Cµ4 chain fitted to {ref_id} using common resolved Cα positions; median and range are descriptive across modeled chains, not independent biological replicates.'},
            {'Item':'Missing observations','Definition':'Each geometry metric has its own evaluable count; unresolved positions or undefined χ1 are NA, not zero. Negative contacts are limited to resolved atoms.'},
            {'Item':'Interpretation','Definition':'Assembly types: isolated Cµ4 dimer (7YTE), Fcµ–J (7YTC, 7YTD, 8BPE, 8BPF), and Fcµ–J–SC (7YSG). Modeled FcµR-D1:Fcµ–J stoichiometries: 1:1 (7YTC), 4:1 (7YTD), and 8:1 (8BPE). Grouping is descriptive and confounded by PDB, assembly and model coverage; no causal J-chain effect, ligand energetics or affinity is inferred.'},
        ]),
    })
    print(f'PASS: {len(keys)} chains, {len(common)} shared fitting positions. Static descriptive comparisons only.')


DOM={'FCMR':(18,124,'O60667'),'FCAMR':(112,215,'NP_114418.2'),'PIGR':(19,120,'P01833')}
POSITIONS=[37,45,49,58,60,63,65,66,67,69,104,107,109,110,111,112]
EXPECTED={37:'C',45:'R',49:'C',58:'C',60:'T',63:'S',65:'T',66:'N',67:'F',69:'K',104:'C',107:'G',109:'N',110:'T',111:'D',112:'R'}

def check(ok,msg):
    if not ok: raise ValueError(msg)

def run(cmd):
    p=subprocess.run([str(x) for x in cmd],capture_output=True,text=True)
    if p.returncode:
        raise RuntimeError(f"Alignment command failed ({p.returncode}): {cmd[0]}: {p.stderr[-4000:]}")
    return p.stdout

def read_seq(path,acc):
    r=list(SeqIO.parse(path,'fasta'));check(len(r)==1,f'{path}: one FASTA required')
    check(re.search(r'(?<![A-Za-z0-9_.])'+re.escape(acc)+r'(?![A-Za-z0-9_.])',r[0].description) is not None,f'{path}: expected exact accession {acc}')
    s=str(r[0].seq).upper();check(bool(s) and set(s)<=set('ACDEFGHIKLMNPQRSTVWY'),f'{path}: empty or nonstandard sequence')
    return s

def msa_map(text,domains):
    ali=AlignIO.read(StringIO(text),'fasta'); ss={r.id:str(r.seq) for r in ali};check(set(ss)==set(DOM),'Unexpected alignment IDs')
    pos={k:DOM[k][0]-1 for k in DOM}; maps={k:{} for k in ['FCAMR','PIGR']}
    for k in DOM: check(ss[k].replace('-','')==domains[k],f'{k}: MAFFT sequence changed')
    for col in range(len(ss['FCMR'])):
        for k in DOM:
            if ss[k][col]!='-':pos[k]+=1
        if ss['FCMR'][col]=='-':continue
        for k in maps:maps[k][pos['FCMR']]=pos[k] if ss[k][col]!='-' else None
    return maps

def extract(path,chain,seq,kind,domain_key,out):
    models=list(PDBParser(QUIET=True).get_structure(domain_key,str(path)));check(len(models)==1,f'{path}: one model required');check(chain in models[0],f'{path}: missing author chain {chain}')
    residues=[r for r in models[0][chain] if r.id[0]==' ' and 'CA' in r and seq1(r.resname)!='X'];observed=''.join(seq1(r.resname) for r in residues)
    check(bool(observed),f'{path}:{chain}: no standard residues with CA coordinates')
    # Map observed coordinates to full reference sequence; unobserved residues are gaps.
    # End gaps are unpenalized for the shorter observed construct only; exact identity required for aligned pairs.
    a=PairwiseAligner();a.mode='global';a.match_score=3;a.mismatch_score=-8;a.open_gap_score=-10;a.extend_gap_score=-.5;a.query_left_open_gap_score=0;a.query_left_extend_gap_score=0;a.query_right_open_gap_score=0;a.query_right_extend_gap_score=0
    alignments=iter(a.align(seq,observed));first=next(alignments);second=next(alignments,None)
    def mapping(al):
        m={}
        for (i,j),(x,y) in zip(*al.aligned):
            check(j-i==y-x,'Unexpected aligned block');m.update({z+1:w for z,w in zip(range(i,j),range(x,y))})
        return m
    m=mapping(first);lo,hi,_=DOM[domain_key]
    domain=seq[lo-1:hi]
    exact_start=observed.find(domain)
    if kind=='predicted' and domain_key=='FCAMR' and exact_start>=0 and observed.count(domain)==1 and seq.count(domain)==1:
        m={k:exact_start+k-lo for k in range(lo,hi+1)}
    else:
        if second is not None and np.isclose(first.score,second.score):
            raise ValueError(f'{path}: multiple optimal coordinate-to-reference alignments; provide a curated domain mapping instead')
        check(len(m)>=.9*len(observed) and all(seq[k-1]==observed[v] for k,v in m.items()),f'{path}: coordinate sequence inconsistent with supplied reference')
    selected=[]; rows=[]; pdbout=out/f'{domain_key}_CA_domain.pdb'
    for k,v in sorted(m.items()):
        if not lo<=k<=hi:continue
        r=residues[v];atom=r['CA'];check(not atom.is_disordered(),f'{path}: alternative CA conformer requires curation')
        selected.append((k,r,atom));rows.append({'Receptor':domain_key,'Reference_position':k,'AA':seq[k-1],'Author_chain':chain,'Author_position':r.id[1],'Insertion_code':r.id[2].strip(),'Model_kind':kind,'CA_pLDDT_if_predicted':atom.bfactor if kind=='predicted' else None})
    check(len(selected)>=.65*(hi-lo+1),f'{path}: insufficient resolved domain coverage')
    if kind=='predicted':check(all(0<=x[2].bfactor<=100 for x in selected),'Invalid pLDDT field')
    # Renumber artificial CA-only copies in reference coordinates; original mapping is retained in the Coordinate_Mapping worksheet.
    with pdbout.open('w') as f:
        for serial,(k,r,at) in enumerate(selected,1):
            x,y,z=at.coord;f.write(f'ATOM  {serial:5d}  CA  {r.resname:>3s} A{k:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{at.bfactor:6.2f}          C \n')
        f.write('TER\nEND\n')
    return pdbout,selected,rows

def structural_map(text,ref,target):
    lines=text.splitlines();i=next((i for i,x in enumerate(lines) if 'denotes' in x and 'residue pairs' in x),None);check(i is not None,'Unrecognized TM-align output format')
    s1,mark,s2=lines[i+1:i+4];check(len(s1)==len(s2)==len(mark),'Unexpected TM-align alignment lengths')
    check(s1.replace('-','')==''.join(seq1(x[1].resname) for x in ref),'TM-align reference sequence mismatch');check(s2.replace('-','')==''.join(seq1(x[1].resname) for x in target),'TM-align target sequence mismatch')
    a=b=0;m={}
    for x,y,z in zip(s1,s2,mark):
        r=ref[a] if x!='-' else None;t=target[b] if y!='-' else None
        if r and t:m[r[0]]=(t[0],z)
        a+=x!='-';b+=y!='-'
    return m

def receptor_analysis(args):
    out=args.out_dir;out.mkdir(parents=True,exist_ok=True)
    provenance=out/'Table_S9_alignment_provenance';provenance.mkdir(parents=True,exist_ok=True)
    paths={'FCMR':args.fcmr_fasta,'FCAMR':args.fcamr_fasta,'PIGR':args.pigr_fasta};seq={k:read_seq(v,DOM[k][2]) for k,v in paths.items()}
    check(all(len(seq[k])>=DOM[k][1] for k in DOM),'Domain range outside supplied sequence');check(all(seq['FCMR'][i-1]==aa for i,aa in EXPECTED.items()),'FCMR reference residue identity mismatch')
    domains={k:seq[k][DOM[k][0]-1:DOM[k][1]] for k in DOM};inp=provenance/'Receptor_domains.fasta';inp.write_text(''.join(f'>{k}\n{v}\n' for k,v in domains.items()))
    msa={}
    for method,flag in [('LINSI','--localpair'),('GINSI','--globalpair')]:
        t=run([args.mafft,flag,'--maxiterate','1000','--quiet',inp]);(provenance/f'Receptor_domains_{method}.fasta').write_text(t);msa[method]=msa_map(t,domains)
    structures={'FCMR':(args.fcmr_pdb,args.fcmr_chain,'experimental'),'PIGR':(args.pigr_pdb,args.pigr_chain,'experimental')}
    if args.fcamr_pdb: structures['FCAMR']=(args.fcamr_pdb,args.fcamr_chain,args.fcamr_model_kind)
    coord={};rows=[];manifest=[]
    annotations={'FCMR':'D1 range used throughout this study (O60667)','FCAMR':'NCBI SMART IG_like annotation for NP_114418.2 (112–215)','PIGR':'UniProt P01833 D1 Ig-like V-type domain (19–120)'}
    for k,path in paths.items():manifest.append({'Input':k+'_FASTA','Path':str(path),'SHA256':hashlib.sha256(path.read_bytes()).hexdigest(),'Accession':DOM[k][2],'Domain_start':DOM[k][0],'Domain_end':DOM[k][1],'Domain boundary evidence':annotations[k]})
    for k,(path,ch,kind) in structures.items():
        p,sel,r=extract(path,ch,seq[k],kind,k,provenance);coord[k]=(p,sel);rows+=r;manifest.append({'Input':k+'_structure','Path':str(path),'SHA256':hashlib.sha256(path.read_bytes()).hexdigest(),'Author_chain':ch,'Model_kind':kind})
    sm={};summary=[]
    for k in ['FCAMR','PIGR']:
        if k not in coord:continue
        t=run([args.tmalign,coord['FCMR'][0],coord[k][0]]);(provenance/f'TMalign_FCMR_{k}.txt').write_text(t);sm[k]=structural_map(t,coord['FCMR'][1],coord[k][1]); scores=re.findall(r'TM-score\s*=\s*([\d.]+)',t); rms=re.search(r'Aligned length\s*=\s*(\d+),\s*RMSD\s*=\s*([\d.]+)',t);summary.append({'Target':k,'Aligned_length':int(rms[1]) if rms else None,'RMSD_A':float(rms[2]) if rms else None,'TM_score_FCMR_normalized':float(scores[0]) if scores else None,'TM_score_target_normalized':float(scores[1]) if len(scores)>1 else None})
    results=[]
    for i in POSITIONS:
        for k in ['FCAMR','PIGR']:
            p=msa['LINSI'][k].get(i);q=msa['GINSI'][k].get(i);struct,mark=sm.get(k,{}).get(i,(None,None)); pl=np.nan
            if k=='FCAMR' and k in coord and args.fcamr_model_kind=='predicted' and struct is not None:pl=next(x[2].bfactor for x in coord[k][1] if x[0]==struct)
            if p is None and q is None and struct is None: status='Unaligned'
            elif p is None and q is None:status='Ambiguous_structure_only'
            elif p!=q or (k in sm and struct is not None and struct!=p):status='Ambiguous_alignment_disagreement'
            elif k not in sm:status='Sequence_only_candidate'
            elif struct is None:status='Sequence_candidate_no_coordinate_match'
            elif mark!=':':status='Ambiguous_geometry_ge_5A'
            elif np.isfinite(pl) and pl<70:status='Ambiguous_low_prediction_confidence'
            else:status='Concordant_sequence_and_structure_candidate'
            accepted=p if status=='Concordant_sequence_and_structure_candidate' else None
            results.append({'FCMR_position':i,'FCMR_AA':seq['FCMR'][i-1],'Target':k,'LINSI_candidate_position':p,'GINSI_candidate_position':q,'Structure_candidate_position':struct,'LINSI_candidate_AA':seq[k][p-1] if p is not None else None,'GINSI_candidate_AA':seq[k][q-1] if q is not None else None,'Structure_candidate_AA':seq[k][struct-1] if struct is not None else None,'TM_align_marker':mark,'Target_model_kind':structures[k][2] if k in structures else 'none','Target_CA_pLDDT_if_predicted':pl,'Sequence_candidate_AA':seq[k][p-1] if p is not None and p==q else None,'Concordant_candidate_position':accepted,'Concordant_candidate_AA':seq[k][accepted-1] if accepted is not None else None,'Status':status,'Interpretation':'Sequence/geometry correspondence only; no functional equivalence inferred'})
    write_excel(out/'Table_S9_receptor_domain_comparison_source_data.xlsx', {
        'Residue_Correspondence':pd.DataFrame(results),
        'Structural_Alignment':pd.DataFrame(summary),
        'Coordinate_Mapping':pd.DataFrame(rows),
        'Input_manifest':pd.DataFrame(manifest),
        'Analysis_Definitions':pd.DataFrame([
            {'Item':'Interpretation','Definition':'Candidate sequence/structure correspondence; no functional equivalence or binding energetics inferred.'},
            {'Item':'Sequence-only candidates','Definition':'Without a target structural model, sequence agreement is not evidence of structural correspondence.'},
            {'Item':'Alignment','Definition':'MAFFT L-INS-i and G-INS-i; TM-align on extracted Cα domains. Domain intervals, structure identifiers and hashes are recorded in Input_manifest.'},
            {'Item':'Confidence','Definition':'Disagreement, unavailable coordinates, TM-align distance marker and low predicted confidence are retained rather than forced into accepted matches.'},
        ]),
    })
    print('PASS: mapping candidates exported; unresolved/ambiguous positions are retained, not forced.')



# Seven-entry cysteine audit. Missing coordinates are NA, never zero contacts.
def cysteine_audit(out):
    require(set(F.PDB_INFO)==EXPECTED_PDBS,'PDB_INFO must contain exactly the seven original structures')
    out.mkdir(parents=True,exist_ok=True)
    partners={37:104,104:37,49:58,58:49}
    ref,_,_=F.read_single_fasta(F.REFERENCE_FASTA)
    require(all(ref[p-1]=='C' for p in partners),'Reference cysteine identity mismatch')
    rows=[]; bonds=[]
    for pdb in sorted(EXPECTED_PDBS):
        path=Path(F.PDB_DIR)/f'{pdb}.pdb'
        models=list(PDBParser(QUIET=True).get_structure(pdb,str(path)))
        require(len(models)==1,f'{pdb}: expected one model')
        model=models[0]; cfg=F.PDB_INFO[pdb]
        fc=F._as_list(cfg['Fc']); ig=F._as_list(cfg['Ig'])
        require(fc and ig and not set(fc)&set(ig) and len(set(fc))==len(fc) and len(set(ig))==len(ig),f'{pdb}: invalid chains')
        require(all(c in model for c in fc+ig),f'{pdb}: missing configured receptor or IgM chain')
        targets={scope:[a for c in ig for res in model[c] if F.is_protein_residue(res) and (scope=='IgM_Fc' or 449<=res.id[1]<=558) for a in F.get_residue_atoms(res)] for scope in ['IgM_Fc','Cmu4']}
        for c in fc:
            # Validate the same author-number convention used in Figure 2A.
            rs={}
            for res in model[c]:
                p=res.id[1]
                if F.is_protein_residue(res) and 18<=p<=124:
                    require(not res.id[2].strip() and F.AA3_TO_1.get(res.resname)==ref[p-1],f'{pdb}:{c}:{p}: reference mismatch')
                    rs[p]=res
            for p,q in partners.items():
                atoms=F.get_residue_atoms(rs[p]) if p in rs else []
                aa={a.name:a for a in atoms}; side=[a for a in atoms if a.name not in F.BACKBONE_ATOMS]
                row={'PDB_ID':pdb,'FcR_chain':c,'UniProt_position':p,'Partner_position':q,'Residue_resolved':p in rs,'SG_resolved':'SG' in aa,'Sidechain_atom_count':len(side),'Missing_expected_heavy_atoms':','.join(sorted({'N','CA','C','O','CB','SG'}-set(aa)))}
                for scope,ta in targets.items():
                    for mode,ra in [('all_heavy',atoms),('Fc_sidechain',side)]:
                        dist=float(cdist([a.coord for a in ra],[a.coord for a in ta]).min()) if ra and ta else np.nan
                        row[f'{scope}_{mode}_min_A']=dist
                        row[f'{scope}_{mode}_contact_le4p5A']=int(dist<=4.5) if np.isfinite(dist) else None
                rows.append(row)
                if p<q:
                    bb={a.name:a for a in F.get_residue_atoms(rs[q])} if q in rs else {}
                    dist=float(np.linalg.norm(aa['SG'].coord-bb['SG'].coord)) if 'SG' in aa and 'SG' in bb else np.nan
                    bonds.append({'PDB_ID':pdb,'FcR_chain':c,'Cys1':p,'Cys2':q,'SG_SG_distance_A':dist,'Both_SG_resolved':np.isfinite(dist)})
    df=pd.DataFrame(rows); bd=pd.DataFrame(bonds)
    require(len(df)==88 and len(bd)==44,'Expected 22 receptor chains; verify project configuration')
    summary=[]
    for p,g in df.groupby('UniProt_position'):
        for scope in ['IgM_Fc','Cmu4']:
            for mode in ['all_heavy','Fc_sidechain']:
                col=f'{scope}_{mode}_contact_le4p5A'; v=g[col]
                summary.append({'UniProt_position':p,'Scope':scope,'Atom_definition':mode,'Evaluable_chains':int(v.notna().sum()),'Contact_positive_chains':int(v.sum()),'Chains_with_complete_receptor_atoms':int(((g['Missing_expected_heavy_atoms'].eq('') if mode=='all_heavy' else (g['SG_resolved'] & g['Sidechain_atom_count'].ge(2))) & v.notna()).sum()),'Structures_with_detected_contact':g.loc[v.eq(1),'PDB_ID'].nunique(),'Structures_with_evaluable_chains':g.loc[v.notna(),'PDB_ID'].nunique()})
    # Distinguish detected contact from a negative observation with incomplete atoms.
    for scope in ['IgM_Fc','Cmu4']:
        for mode in ['all_heavy','Fc_sidechain']:
            col=f'{scope}_{mode}_contact_le4p5A'
            incomplete=df['Missing_expected_heavy_atoms'].ne('') if mode=='all_heavy' else (~df['SG_resolved'] | df['Sidechain_atom_count'].lt(2))
            df[f'{scope}_{mode}_observation_status']=np.select(
                [df[col].isna(),df[col].eq(1),incomplete],
                ['Not_evaluable','Contact_detected','No_contact_in_resolved_atoms_incomplete_receptor'],
                default='No_contact_detected_in_resolved_atoms')
    bond_summary=[]
    for (a,b),g in bd.groupby(['Cys1','Cys2']):
        v=g['SG_SG_distance_A'].dropna()
        bond_summary.append({'Cys1':a,'Cys2':b,'Chains_total':len(g),
            'Both_SG_resolved_chains':len(v),'Structures_with_evaluable_pair':g.loc[g.Both_SG_resolved,'PDB_ID'].nunique(),
            'Min_SG_SG_A':v.min() if len(v) else np.nan,'Median_SG_SG_A':v.median() if len(v) else np.nan,
            'Max_SG_SG_A':v.max() if len(v) else np.nan})
    write_excel(out/'Table_S7_FcµR_D1_cysteine_geometry_source_data.xlsx',{
        'Cysteine_Contact_Summary':pd.DataFrame(summary),'Disulfide_Summary':pd.DataFrame(bond_summary),
         'Chain_Residue_Contacts':df,'Disulfide_Geometry':bd,
        'Analysis_Definitions':pd.DataFrame([
            {'Item':'Data source','Definition':'Independent geometric analysis of the seven deposited PDB coordinate models and FcµR reference sequence; no previously reported stability estimates enter these calculations.'},
            {'Item':'Dataset','Definition':'Seven deposited PDB models, 22 configured FcµR chains; four cysteines; no occupancy weighting.'},
            {'Item':'Known disulfide pairs','Definition':'Cys37–Cys104 and Cys49–Cys58; sulfur distances are descriptive, not independent evidence of bond chemistry or mutation energy.'},
            {'Item':'Contact definitions','Definition':'Resolved heavy atoms within 4.5 Å; receptor side-chain-restricted mode excludes backbone atoms, Fcµ retains all heavy atoms. Cµ4 uses author positions 449–558; Fcµ uses configured IgM protein chains.'},
            {'Item':'Missing coordinates','Definition':'A missing atom or residue is not evidence of absent interaction; negative contact observations are limited to the resolved atoms. Counts with incomplete receptor atom sets are retained.'},
            {'Item':'Interpretation','Definition':'No affinity, binding free energy or experimental internal control is inferred from geometric distances.'}
        ])})

def export_formal_tables(root, only=None):
    """Export separate journal tables, each with sections and a visible note."""
    targets = {
        'S7': ('Table_S7_FcµR_D1_cysteine_geometry_source_data.xlsx', lambda p: F.s7(F,p)),
        'S8': ('Table_S8_IgM_Cµ4_structural_heterogeneity_source_data.xlsx', F.s8),
        'S9': ('Table_S9_receptor_domain_comparison_source_data.xlsx', F.s9),
    }
    legacy={'S7':'FcµR_D1_cysteine_geometry_data.xlsx','S8':'IgM_Cµ4_structural_heterogeneity_data.xlsx','S9':'Receptor_domain_comparison_data.xlsx'}
    completed = []
    for number, (name, build) in targets.items():
        if only is not None and number not in only: continue
        path = root / name
        if only is None and not path.is_file() and (root/legacy[number]).is_file():
            path=root/legacy[number]
            print(f'[WARN] {number}: reading legacy source data; recalculate for the numbered source workbook.')
        if not path.is_file():
            if only is not None: raise FileNotFoundError(path)
            print(f'[SKIP] {number}: {path} absent')
            continue
        sections, note = build(path)
        dest = root / 'Submission_Tables' / {'S7':'Table_S7_FcµR_D1_cysteine_disulfide_geometry.xlsx','S8':'Table_S8_FcµR_Cµ4_local_geometry.xlsx','S9':'Table_S9_receptor_correspondence.xlsx'}[number]
        dest.parent.mkdir(parents=True, exist_ok=True)
        F.write_table(dest, number, sections, note)
        completed.append(number)
        print(f'[OK] {dest.resolve()}')
    require(bool(completed), 'No completed S7–S9 workbooks available.')
    return completed


# Default inputs for one-command execution. Edit only these settings if your
# local filenames differ; command-line overrides remain available.
DEFAULT_FCMR_FASTA = Path(F.REFERENCE_FASTA)
DEFAULT_FCAMR_FASTA = Path(F.PDB_DIR) / 'NP_114418.2.fasta'
DEFAULT_PIGR_FASTA = Path(F.PDB_DIR) / 'P01833.fasta'
DEFAULT_FCMR_PDB = Path(F.PDB_DIR) / '8BPF.pdb'
DEFAULT_PIGR_PDB = Path(F.PDB_DIR) / '6KXS.pdb'
DEFAULT_FCAMR_PDB = None  # Optional: Path('/actual/path/to/FCAMR.pdb')
DEFAULT_MAFFT = 'mafft'
DEFAULT_TMALIGN = 'TMalign'


OFFICIAL_INPUT_URLS = {
    'fcamr_fasta': 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=NP_114418.2&rettype=fasta&retmode=text',
    'pigr_fasta': 'https://rest.uniprot.org/uniprotkb/P01833.fasta',
    'pigr_pdb': 'https://files.rcsb.org/download/6KXS.pdb',
}
DEFAULT_INPUT_PATHS = {'fcamr_fasta':DEFAULT_FCAMR_FASTA, 'pigr_fasta':DEFAULT_PIGR_FASTA, 'pigr_pdb':DEFAULT_PIGR_PDB}


def resolve_executable(value):
    found=shutil.which(value)
    if found: return found
    if Path(value).name!=value: return value
    # Also support a manually compiled TM-align in ~/bin, even when the
    # shell or IDE has not loaded ~/.zshrc. No installation is performed.
    roots=[Path.home()/'bin', Path('/opt/homebrew/bin'),
           Path('/usr/local/bin'), Path.home()/'.local/bin']
    for prefix in ('miniforge3','miniconda3','anaconda3','mambaforge'):
        roots.append(Path.home()/prefix/'envs/fcmr-align/bin')
    for root in roots:
        found=shutil.which(str(root/value))
        if found: return found
    return value


def prepare_receptor_inputs(args):
    """Download only missing default public inputs; validate before moving into data/.

    No existing input is overwritten. Explicit paths must be supplied by the user.
    Missing executables are never silently replaced or installed.
    """
    args.mafft=resolve_executable(args.mafft)
    args.tmalign=resolve_executable(args.tmalign)
    print(f'[INFO] MAFFT: {args.mafft}' if shutil.which(args.mafft) else
          f'[WARN] MAFFT executable not found: {args.mafft}')
    print(f'[INFO] TM-align: {args.tmalign}' if shutil.which(args.tmalign) else
          f'[WARN] TM-align executable not found: {args.tmalign}')
    for key,url in OFFICIAL_INPUT_URLS.items():
        dest=Path(getattr(args,key))
        if dest.is_file() or args.no_download or dest.resolve()!=DEFAULT_INPUT_PATHS[key].resolve(): continue
        try:
            dest.parent.mkdir(parents=True,exist_ok=True)
            with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
                candidate=Path(tmp)/dest.name
                print(f'[INFO] Retrieving missing public reference: {url}',flush=True)
                with urlopen(Request(url,headers={'User-Agent':'FcMR-IgM-research/1.0'}),timeout=25) as response:
                    raw=response.read(30_000_001)
                check(0<len(raw)<=30_000_000, f'Invalid download size for {key}')
                candidate.write_bytes(raw)
                if key.endswith('_fasta'):
                    domain='FCAMR' if key=='fcamr_fasta' else 'PIGR'
                    seq=read_seq(candidate,DOM[domain][2]); check(len(seq)>=DOM[domain][1],f'{key}: reference domain incomplete')
                else:
                    check(raw[:6]==b'HEADER' and raw.splitlines()[0][62:66].upper()==b'6KXS','Unexpected PDB accession or format')
                    models=list(PDBParser(QUIET=True).get_structure('6KXS',str(candidate)))
                    check(len(models)==1 and args.pigr_chain in models[0],'Missing expected pIgR author chain')
                # No replacement if another process has already supplied the input.
                if not dest.exists(): candidate.rename(dest)
                print(f'[OK] Public input: {dest}; SHA256={hashlib.sha256(dest.read_bytes()).hexdigest()}')
        except Exception as exc:
            print(f'[WARN] Could not prepare {key}: {exc}; supply the verified input locally.')


def download_fcamr_prediction(args):
    import json
    from urllib.parse import urlparse
    api='https://alphafold.ebi.ac.uk/api/prediction/Q8WWV6'
    ref=read_seq(args.fcamr_fasta,DOM['FCAMR'][2])
    domain=ref[DOM['FCAMR'][0]-1:DOM['FCAMR'][1]]
    with urlopen(Request(api,headers={'User-Agent':'FcMR-IgM-research/1.0'}),timeout=30) as response:
        metadata=json.loads(response.read(2_000_001))
    entries=[m for m in metadata if m.get('uniprotAccession')=='Q8WWV6' and m.get('entryId')=='AF-Q8WWV6-F1' and m.get('pdbUrl')]
    check(len(entries)==1,'Expected exactly one canonical Q8WWV6 AlphaFold model')
    entry=entries[0]; url=entry['pdbUrl']
    check(urlparse(url).scheme=='https' and urlparse(url).hostname=='alphafold.ebi.ac.uk','Unexpected AlphaFold file URL')
    dest=Path(F.PDB_DIR)/Path(urlparse(url).path).name
    check(dest.suffix=='.pdb','Expected a PDB model')
    dest.parent.mkdir(parents=True,exist_ok=True)
    def validate(path):
        models=list(PDBParser(QUIET=True).get_structure('FCAMR_AF',str(path)))
        check(len(models)==1 and args.fcamr_chain in models[0],'Missing expected AlphaFold chain')
        residues=[r for r in models[0][args.fcamr_chain] if r.id[0]==' ' and 'CA' in r]
        observed=''.join(seq1(r.resname) for r in residues)
        check(observed.count(domain)==1 and ref.count(domain)==1,'AlphaFold coordinates must contain the exact, unique NP_114418.2 domain; supply a verified isoform-specific model otherwise')
        check(all(0<=r['CA'].bfactor<=100 for r in residues),'Invalid predicted confidence')
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        candidate=Path(tmp)/dest.name
        with urlopen(Request(url,headers={'User-Agent':'FcMR-IgM-research/1.0'}),timeout=60) as response:
            raw=response.read(30_000_001)
        check(0<len(raw)<=30_000_000,'Invalid AlphaFold download size')
        candidate.write_bytes(raw);validate(candidate)
        if dest.exists():
            check(dest.read_bytes()==raw,'Existing model differs from downloaded version; supply explicit --fcamr-pdb')
        else:
            candidate.rename(dest)
    args.fcamr_pdb=dest
    args.fcamr_model_kind='predicted'
    provenance=args.out_dir/'Table_S9_alignment_provenance';provenance.mkdir(parents=True,exist_ok=True)
    (provenance/'FCAMR_AlphaFold_metadata.json').write_text(json.dumps({'api':api,'entry':entry,'pdb_sha256':hashlib.sha256(dest.read_bytes()).hexdigest()},indent=2),encoding='utf-8')
    print(f'[OK] Sequence-validated predicted FcαµR model: {dest}')


def receptor_preflight(args):
    prepare_receptor_inputs(args)
    if args.fcamr_pdb is None and not args.sequence_only_fcamr:
        if args.no_download or args.fcamr_model_kind!='predicted':
            return ['FcαµR model required: supply --fcamr-pdb or explicitly select --sequence-only-fcamr.']
        try:
            download_fcamr_prediction(args)
        except Exception as exc:
            return [f'FcαµR prediction could not be prepared: {exc}. Supply --fcamr-pdb with a verified model.']
    required = {k: getattr(args,k) for k in ('fcmr_fasta','fcamr_fasta','pigr_fasta','fcmr_pdb','pigr_pdb')}
    if args.fcamr_pdb is not None: required['fcamr_pdb'] = args.fcamr_pdb
    missing = [f"--{k.replace('_','-')}: {v.resolve()}" for k,v in required.items() if not v.is_file()]
    tools = [x for x in (args.mafft,args.tmalign) if shutil.which(x) is None]
    return missing + tools


def run_all(args):
    """Calculate and export each new result; never export stale tables on failure."""
    import traceback
    root = args.out_dir
    root.mkdir(parents=True, exist_ok=True)
    print(f'[INFO] Shared Figure 2 module: {F.__file__}')
    print(f'[INFO] Output directory: {root.resolve()}')
    print('[INFO] Automatic mode: calculate and export S7, S8 and S9. No numbered RMSD figure.')
    completed, failed = [], []

    def run_table(number, calculate):
        print(f'[INFO] Running Table {number} ...', flush=True)
        try:
            calculate()
            export_formal_tables(root, only={number})
            completed.append(number)
        except Exception as exc:
            failed.append(number)
            print(f'[ERROR] {number}: {exc}', flush=True)
            traceback.print_exc()
            print(f'[INFO] {number}: no automatic export of older results; any previous files are unchanged or may be incomplete. Check timestamps.')

    run_table('S7', lambda: cysteine_audit(root))
    run_table('S8', lambda: ligand_analysis(root, args.reference))
    problems = receptor_preflight(args)
    if problems:
        failed.append('S9')
        print('[ERROR] S9 not run: missing receptor-comparison inputs or executables:\n' + '\n'.join(problems))
        print('[INFO] On macOS, MAFFT may be installed in /opt/homebrew/bin and a manually compiled TMalign in ~/bin. These locations are searched automatically. Install missing tools or supply their actual paths if necessary. Older S9 files are not used or deleted.')
    else:
        run_table('S9', lambda: receptor_analysis(args))
    print('[SUMMARY] Newly calculated and exported: ' + (', '.join(completed) or 'none'))
    if failed:
        print('[SUMMARY] Not completed: ' + ', '.join(failed))
        print('[SUMMARY] Partial run; do not treat old outputs as current results.')
        raise SystemExit(1)
    print(f'[OK] All three tables and full data completed: {root.resolve()}')


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        '--out-dir',
        type=Path,
        default=F.SOURCE_DATA_DIR,
        help='Structural source/supporting data folder; formal tables are written to its Submission_Tables subfolder'
    )
    p.add_argument('--cysteines',action='store_true',help='Run cysteine analysis only');p.add_argument('--structures',action='store_true',help='Run seven-PDB cysteine and ligand audits');p.add_argument('--reference',default='8BPE:B');p.add_argument('--receptors',action='store_true')
    p.add_argument('--fcmr-fasta',type=Path,default=DEFAULT_FCMR_FASTA)
    p.add_argument('--fcamr-fasta',type=Path,default=DEFAULT_FCAMR_FASTA)
    p.add_argument('--pigr-fasta',type=Path,default=DEFAULT_PIGR_FASTA)
    p.add_argument('--fcmr-pdb',type=Path,default=DEFAULT_FCMR_PDB);p.add_argument('--pigr-pdb',type=Path,default=DEFAULT_PIGR_PDB);p.add_argument('--fcamr-pdb',type=Path,default=DEFAULT_FCAMR_PDB);p.add_argument('--fcmr-chain',default='I');p.add_argument('--pigr-chain',default='P');p.add_argument('--fcamr-chain',default='A');p.add_argument('--fcamr-model-kind',choices=['experimental','predicted'],default='predicted');p.add_argument('--mafft',default=DEFAULT_MAFFT);p.add_argument('--tmalign',default=DEFAULT_TMALIGN)
    p.add_argument('--download-fcamr-model',action='store_true',help='Explicitly request the default sequence-validated AlphaFold retrieval for FcαµR')
    p.add_argument('--sequence-only-fcamr',action='store_true',help='Explicitly omit FcαµR structural comparison; retain sequence candidates only')
    p.add_argument('--no-download',action='store_true',help='Use local reference files only; do not retrieve missing public S9 inputs')
    p.add_argument('--export-submission',action='store_true',help='Extract existing formal S7–S9 sheets only, without recalculation')
    args=p.parse_args(argv); root=args.out_dir
    if args.sequence_only_fcamr and (args.fcamr_pdb or args.download_fcamr_model or args.export_submission):
        p.error('--sequence-only-fcamr conflicts with a supplied/requested FcαµR model or export-only mode')
    if args.download_fcamr_model and (args.no_download or args.fcamr_pdb or args.export_submission or args.fcamr_model_kind!='predicted' or ((args.structures or args.cysteines) and not args.receptors)):
        p.error('--download-fcamr-model requires a new receptor analysis with downloads enabled and no explicit FcαµR PDB')
    if args.export_submission:
        if args.structures or args.cysteines or args.receptors: p.error('--export-submission must be used separately from calculations')
        export_formal_tables(root); raise SystemExit(0)
    if not (args.structures or args.cysteines or args.receptors):
        run_all(args)
        return
    if args.receptors:
        problems = receptor_preflight(args)
        if problems:
            p.error("Missing receptor-comparison inputs or executables:\n"+"\n".join(problems)+"\nSupply the actual file paths; domain ranges and chain IDs also require verification.")
    root.mkdir(parents=True,exist_ok=True)
    print(f'[INFO] Shared Figure 2 module: {F.__file__}')
    print(f'[INFO] Output directory: {root.resolve()}')
    if args.structures or args.cysteines:
        cysteine_audit(root)
        export_formal_tables(root, only={'S7'})
        print(f'[OK] S7 source/supporting data: {root.resolve() / "Table_S7_FcµR_D1_cysteine_geometry_source_data.xlsx"}')
        if args.structures:
            ligand_analysis(root,args.reference)
            export_formal_tables(root, only={'S8'})
            print(f'[OK] S8 source/supporting data: {root.resolve() / "Table_S8_IgM_Cµ4_structural_heterogeneity_source_data.xlsx"}')
            print('[INFO] No figure generated; complete RMSD data retained in Table_S8_IgM_Cµ4_structural_heterogeneity_source_data.xlsx.')
    if args.receptors:
        args.out_dir=root;receptor_analysis(args)
        export_formal_tables(root, only={'S9'})
        print(f'[OK] S9 source/supporting data: {root.resolve() / "Table_S9_receptor_domain_comparison_source_data.xlsx"}')
    else:
        print('[INFO] Table S9 not requested; use --receptors with the required FASTA/PDB inputs.')
    print(f'[OK] Requested supplementary analyses completed: {root.resolve()}')



if __name__ == '__main__':
    main()
