#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate Supplementary Tables S7–S9. Use --export-submission to export existing results."""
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
    # Chain identifiers combine PDB entry and author chain ID.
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
            public[name][context_col]=public[name][context_col].replace({'Detected IgM-chain/J contact':'1','No IgM-chain/J contact detected':'0','J chain not modeled':'J chain not modeled'})
            # Counts refer to IgM heavy chains.
            public[name] = public[name].rename(columns={"Total modeled receptor chains": "Total modeled IgM chains"})
    if 'Pairwise_RMSD' in frames:
        pairs = frames['Pairwise_RMSD'][['Chain_1', 'Chain_2', 'RMSD_A']]
        tables = s8_pair_breakdown(pairs.itertuples(index=False, name=None))
        public.update(zip(('S8A1_Within_PDB', 'S8A2_Between_PDB', 'S8A3_Median_Matrix_Angstrom'), tables))
    formal = {'Cysteine_Contact_Summary': 'S7', 'Disulfide_Summary': 'S7',
              'Hub_Local_Summary': 'S8', 'Residue_Correspondence': 'S9'}
    index = pd.DataFrame([{"Worksheet": name, "Role": f"Source for Supplementary Table {formal[name]}" if name in formal else "Supporting data (retain in repository)", "Rows": len(df), "Columns": len(df.columns)} for name, df in public.items()])
    index.loc[index["Worksheet"].eq("S8A3_Median_Matrix_Angstrom"), "Role"] = "(A3) Median pairwise Cα RMSD within and between PDB entries (Å)"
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
    fourth={'VAL':'CG1','ILE':'CG1','THR':'OG1','SER':'OG','CYS':'SG'}.get(res.resname,'CG')
    names=['N','CA','CB',fourth]
    if not all(n in a for n in names): return np.nan
    return float(np.degrees(calc_dihedral(*(a[n].get_vector() for n in names))))

def interchain_context(residue_atoms, other_atoms, tree):
    """Exclude the queried chain. Missing coordinates give no call. The cutoff applies only to contact classification."""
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



def arg467_tables(hub, domains, xyz, ref):
    models = ['7YTC','7YTD','8BPE','8BPF']
    refs = [k for k in sorted(domains) if k.split(':')[0] in ('7YTE','7YSG','8BPG') and k!=ref]
    q = hub[hub.IgM_author_position.eq(467) & hub.PDB_ID.isin(models)].copy()
    q['J'] = q.J_context.eq('Detected IgM-chain/J contact')
    ligand_check(len(q)==40 and not q.Chain.duplicated().any() and
                 q.J_context.ne('J chain not modeled').all(), 'Incomplete Arg467 groups')
    bb, chi = {}, {}
    for k in set(q.Chain) | set(refs) | {ref}:
        r = domains[k][467]
        atoms = amap(r)
        bb[k] = np.array([atoms[n].coord for n in ('N','CA','C','O')],float)
        chi[k] = chi1(r)
        ligand_check(r.resname=='ARG' and np.isfinite(chi[k]), 'Invalid Arg467: '+k)
    rows, checks = [], []
    for refkey in [ref]+refs:
        for model in models:
            a = q[q.PDB_ID.eq(model)].copy()
            if refkey == ref:
                a['BB'] = a.Backbone_RMSD_A
                a['Chi'] = a.Absolute_circular_Chi1_difference_deg
                a.loc[a.Chain.eq(ref),['BB','Chi']] = 0.
            else:
                for i,k in a.Chain.items():
                    R,t = fit(xyz[k],xyz[refkey])
                    a.loc[i,'BB'] = np.sqrt(np.mean(np.sum((bb[k]@R+t-bb[refkey])**2,axis=1)))
                    a.loc[i,'Chi'] = abs((chi[k]-chi[refkey]+180)%360-180)
            ligand_check(np.isfinite(a[['BB','Chi']]).all().all(), 'Missing Arg467 geometry')
            modes = ['Alternative'] if refkey!=ref else ['Primary']
            if refkey==ref and ref in set(a.Chain):
                modes.append('Self included')
            for mode in modes:
                groups = [a[a.J.eq(j)] for j in (True,False)]
                geom = [g[g.Chain.ne(ref)] if mode=='Primary' else g for g in groups]
                ligand_check(all(len(g)>0 for g in geom), 'Empty Arg467 comparison group')
                row = [mode,refkey,model,*map(len,geom)]
                directions = []
                for metric in ['BB','Chi']:
                    x,y = [g[metric].median() for g in geom]
                    row.extend([x,y,x-y])
                    directions.append('higher' if x>y else 'lower' if x<y else 'equal')
                rows.append(row+[' / '.join(directions)])
                if len(modes)>1:
                    for g,v in zip(groups,geom):
                        checks.append([mode,model,int(g.J.iloc[0]),len(v),v.BB.median(),v.Chi.median(),
                                       f'{int(g.Detected_receptor_contact.sum())}/{int(g.Receptor_contact_evaluable.sum())}'])
    detail = pd.DataFrame(rows, columns=['Analysis','Reference','Target','n with','n without',
        'RMSD with (Å)','RMSD without (Å)','Δ RMSD (Å)','|Δχ₁| with (°)','|Δχ₁| without (°)','Δ |Δχ₁| (°)','Direction (RMSD / |Δχ₁|)'])
    summary = []
    for model in models:
        a = detail[detail.Target.eq(model)]
        for col in ('Δ RMSD (Å)','Δ |Δχ₁| (°)'):
            x = a.loc[a.Analysis.eq('Primary'),col].item()
            v = a.loc[a.Analysis.eq('Alternative'),col]
            ligand_check(len(v)==len(refs)>0,'Incomplete reference set')
            summary.append([model,col[2:],x,int((v>0).sum()),int((v<0).sum()),int((v==0).sum()),
                            v.min(),v.max(),f'{int((np.sign(v)==np.sign(x)).sum())}/{len(v)}'])
    tables = {'S8C_summary':pd.DataFrame(summary,columns=['Model','Measure','Primary Δ','Δ > 0 (n)','Δ < 0 (n)','Δ = 0 (n)','Min Δ','Max Δ','Same sign (n/N)']),
              'S8C_details':detail}
    if checks:
        tables['S8C_self'] = pd.DataFrame(checks,columns=['Analysis','Model','J contact','Geometry n','RMSD (Å)','|Δχ₁| (°)','FcµR contacts (n/N)'])
    return tables


def format_s8(book):
    from openpyxl.styles import Alignment
    from openpyxl.worksheet.properties import PageSetupProperties
    from openpyxl.utils import get_column_letter
    detail=book['S8C_details']
    headers=['Analysis','Reference (PDB ID:chain)','Target PDB ID','Fcµ chains with J contact (n)','Fcµ chains without J contact (n)',
             'Median backbone RMSD with J contact (Å)','Median backbone RMSD without J contact (Å)','Backbone RMSD difference (Å)',
             'Median |Δχ₁| with J contact (°)','Median |Δχ₁| without J contact (°)','|Δχ₁| difference (°)','Higher median group (backbone / |Δχ₁|)']
    if 'Table S8' in book: headers[2]='PDB entry analyzed'
    headers[0]='Reference analysis'
    headers[1]='Reference Cµ4 domain (PDB ID:chain)'
    headers[3:7]=['Fcµ chains with J-chain contact (n)','Fcµ chains without J-chain contact (n)',
                  'Median backbone RMSD with J-chain contact (Å)','Median backbone RMSD without J-chain contact (Å)']
    headers[8:10]=['Median |Δχ₁| with J-chain contact (°)','Median |Δχ₁| without J-chain contact (°)']
    headers[11]='Group with higher median (backbone RMSD / |Δχ₁|)'
    headers[7]='Difference in median backbone RMSD (Å)'
    headers[10]='Difference in median |Δχ₁| (°)'
    for j,h in enumerate(headers,1): detail.cell(1,j).value=h
    detail.row_dimensions[1].height=82
    detail.print_title_rows='1:1'
    detail.column_dimensions['L'].width=27
    for r in range(2,detail.max_row+1):
        c=detail.cell(r,12)
        c.value=' / '.join({'higher':'With J','lower':'Without J','equal':'Equal'}.get(x,x) for x in c.value.split(' / '))
        for j in range(6,12):detail.cell(r,j).number_format='0.000' if j<9 else '0.00'
    n=detail.max_row+2
    detail.merge_cells(start_row=n,end_row=n,start_column=1,end_column=12)
    c=detail.cell(n,1,'Note. Arg467 differences are medians for Fcµ chains contacting the J chain minus those for chains without J-chain contact. With J and Without J identify the group with the higher unrounded median for each metric. Primary excludes the reference chain from its group median. Self included retains it.')
    c.alignment=Alignment(wrap_text=True,vertical='center')
    detail.row_dimensions[n].height=65
    if 'Table S8' not in book: return
    ws=book['Table S8']
    ws['A1']='Table S8. Cµ4 structural variation, FcµR-D1 contacts at Asn465–Glu468 and sensitivity of Arg467 conformational metrics to reference selection'
    book.properties.title=ws['A1'].value
    labels={
      '(A)':'Pairwise Cα RMSDs between Cµ4 domains',
      '(A1)':'Pairwise Cα RMSDs within individual PDB entries',
      '(A2)':'Pairwise Cα RMSDs between PDB entries',
      '(B)':'Local geometry and interchain contacts of Cµ4 residues Asn465–Glu468',
      '(C)':'Arg467 differences between J-chain contact groups across reference conformations',
      '(C, continued)':'Arg467 group medians with and without the primary reference chain'}
    headings={
     '(A)':['Comparison group','Cµ4 domain pairs (n)','Cα RMSD (Å), median [min–max]'],
     '(A1)':['PDB ID','Cµ4 domains (n)','Cµ4 domain pairs (n)','Median Cα RMSD (Å)','Minimum Cα RMSD (Å)','Maximum Cα RMSD (Å)'],
     '(A2)':['PDB ID 1','PDB ID 2','Cµ4 domains (n₁)','Cµ4 domains (n₂)','Cµ4 domain pairs (n₁ × n₂)','Median Cα RMSD (Å)','Minimum Cα RMSD (Å)','Maximum Cα RMSD (Å)'],
     '(C)':['PDB ID','Arg467 metric','Δmedian','Δmedian > 0 (n)','Δmedian < 0 (n)','Δmedian = 0 (n)','Minimum Δmedian','Maximum Δmedian','Directional agreement (n/N)'],
     '(C, continued)':['Reference-chain inclusion','PDB ID','Fcµ–J-chain contact','Fcµ chains analyzed (n)','Median backbone RMSD (Å)','Median |Δχ₁| (°)','FcµR-D1 contacts (n/N)']}
    rename={'Chain pairs (n)':'Domain pairs (n)','IgM residue':'Cµ4 residue','IgM–J-chain contact':'Fcµ chain contacts J chain','Other IgM-chain contact':'Residue contacts another Fcµ chain','FcµR contacts (n/N)':'FcµR-D1 contacts (n/N)','|Δχ1| (°), median [min–max]':'|Δχ₁| (°), median [min–max]','Min. other-chain distance (Å), median [min–max]':'Minimum residue–other Fcµ chain distance (Å), median [min–max]','Min. J-chain distance (Å), median [min–max]':'Minimum Fcµ chain–J chain distance (Å), median [min–max]'}
    for j in range(1,ws.max_column+1):ws.column_dimensions[get_column_letter(j)].width=23 if j>=5 else 19
    rename.update({
        'Fcµ chain contacts J chain':'Fcµ–J-chain contact',
        'Residue contacts another Fcµ chain':'Contact with another Fcµ chain',
        'Min. other-chain distance (Å), median [min–max]':'Minimum residue–Fcµ heavy-atom distance (Å), median [min–max]',
        'Min. J-chain distance (Å), median [min–max]':'Minimum Fcµ–J-chain heavy-atom distance (Å), median [min–max]'})
    ws.row_dimensions[1].height=46
    panel=''
    for row in ws.iter_rows():
        c=row[0]
        v=str(c.value)
        if v.startswith('('):
            panel=v.split(')')[0]+')'
            if panel in labels:c.value=panel+' '+labels[panel]
            h=c.row+2
            ws.row_dimensions[h].height=96 if panel in ('(B1)','(B2)') else 66
            for j,title in enumerate(headings.get(panel,[]),1):ws.cell(h,j).value=title
        if v.startswith('Note.'):
            pdb, chain = next(r[1] for r in detail.values if r[0]=='Primary').split(':')
            refs = {r[1] for r in detail.values if r[0]=='Alternative'}
            c.value=(
                'Note. RMSD, root-mean-square deviation. Cµ4 numbering follows PDB author numbering.\n'
                'A. Each domain pair was superposed independently using the same Cα positions resolved in all domains. Within-entry and between-entry summaries pool individual pairs separately. In A2, n₁ and n₂ denote the numbers of Cµ4 domains in the first and second PDB entries, respectively. All n₁ × n₂ inter-entry domain pairs were compared. A3 shows within-entry medians on the diagonal and between-entry medians elsewhere.\n'
                'B. Each row groups Fcµ chains by PDB entry, Cµ4 residue and the contact indicators shown (1 = detected, 0 = not detected). Contacts require a minimum distance ≤ 4.5 Å between resolved heavy atoms. '
                'Residue–Fcµ distances are measured from the indicated residue to all other Fcµ chains, excluding its own chain. Fcµ–J-chain distances use the entire Fcµ chain and may recur across residues. Both are minimum heavy-atom distances calculated per chain without a cutoff. '
                f'Backbone RMSDs (N, Cα, C and O) after Cµ4 superposition and absolute circular χ₁ differences (|Δχ₁|) are relative to {pdb} chain {chain}. '
                'In B and C, FcµR-D1 contacts (n/N) count chains contacting FcµR-D1 at the indicated residue among N evaluable Fcµ chains. In B, geometric summaries use N chains unless otherwise indicated. '
                'Only the primary Arg467 backbone RMSD and |Δχ₁| summaries exclude the reference chain. Distance summaries and contact counts retain it. In the inclusion analysis, the chain count applies to the medians.\n'
                'C. Δmedian denotes the difference in median backbone RMSD (Å) or |Δχ₁| (°) between Fcµ chains with and without J-chain contacts (with minus without). '
                f'Counts and extrema summarize {len(refs)} alternative Cµ4 references from 7YTE, 7YSG and 8BPG. Directional agreement (n/N) is the fraction of alternative references yielding the same sign of Δmedian as {pdb} chain {chain}. All sign comparisons used unrounded values. See S8C_details for individual comparisons. Chains, chain pairs and references are not independent biological replicates.'
            ).strip()
            book.properties.description = c.value[6:]
            ws.row_dimensions[c.row].height=365
        for x in row:
            if x.value in rename:x.value=rename[x.value]
        if panel=='(C)' and row[1].value in ('RMSD (Å)','|Δχ₁| (°)'):
            if row[1].value=='RMSD (Å)':row[1].value='Backbone RMSD (Å)'
            ws.row_dimensions[c.row].height=34
            for j in (2,6,7):row[j].number_format='0.000' if 'Å' in row[1].value else '0.00'
        if panel=='(C, continued)' and v in ('Primary','Self included'):
            c.value='Excluded' if v=='Primary' else 'Included'
            row[5].number_format='0.00'
    from copy import copy
    r=next(cell.row for cell in ws['A'] if str(cell.value).startswith('(C) '))+1
    ws.merge_cells(start_row=r,end_row=r,start_column=4,end_column=9)
    for col,title in [(3,f'Primary reference ({pdb} chain {chain})'),(4,f'Alternative Cµ4 reference conformations (n = {len(refs)})')]:
        cell=ws.cell(r,col,title)
        cell._style=copy(ws.cell(r+1,col)._style)
    ws.row_dimensions[r].height=52
    ws.sheet_properties.pageSetUpPr=PageSetupProperties(fitToPage=True)
    ws.page_setup.orientation='landscape'
    ws.page_setup.fitToWidth=1
    ws.page_setup.fitToHeight=0


def add_s8_sheets(path,tables):
    from openpyxl import load_workbook
    from openpyxl.utils import get_column_letter
    from openpyxl.styles import Alignment, Font, PatternFill
    book=load_workbook(path)
    if "Table S8" in book.sheetnames:
        for cell in book["Table S8"]["F"]:
            if "n=" in str(cell.value): book["Table S8"].row_dimensions[cell.row].height=42
    for name,df in tables.items():
        ws=book.create_sheet(name)
        ws.append(list(df.columns))
        for row in df.itertuples(index=False,name=None):
            ws.append(row)
        ws.freeze_panes='D2'
        ws.auto_filter.ref=ws.dimensions
        ws.sheet_view.showGridLines=False
        ws.page_setup.orientation='landscape'
        ws.sheet_properties.pageSetUpPr.fitToPage=True
        ws.page_setup.fitToWidth=1
        ws.page_setup.fitToHeight=0
        for i in range(1,ws.max_column+1):
            ws.column_dimensions[get_column_letter(i)].width=21
        for i,row in enumerate(ws.rows,1):
            ws.row_dimensions[i].height=38 if i==1 else 23
            for c in row:
                c.font=Font(name='Arial',size=10,bold=i==1,color='FFFFFF' if i==1 else '143047')
                c.fill=PatternFill('solid',fgColor='20435A' if i==1 else ('EEF5FA' if i%2==0 else 'FFFFFF'))
                c.alignment=Alignment(horizontal='center',vertical='center',wrap_text=True)
                if isinstance(c.value,float): c.number_format='0.0000'
    format_s8(book)
    if "Table S8" in book:
        from copy import copy
        from openpyxl.worksheet.pagebreak import Break
        main = book["Table S8"]
        detail = book["S8C_details"]
        first = main.max_row + 2
        main.merge_cells(start_row=first,end_row=first,start_column=1,end_column=12)
        title=main.cell(first,1,detail.title)
        title._style=copy(main["A3"]._style)
        main.row_dimensions[first].height=30
        main.row_breaks.append(Break(id=first-1))
        for row in detail:
            r=first+row[0].row
            main.row_dimensions[r].height=110 if r==first+1 else 36
            for src in row:
                if src.value is None: continue
                dst=main.cell(r,src.column,src.value)
                dst._style=copy(src._style)
        last=first+detail.max_row
        main.merge_cells(start_row=last,end_row=last,start_column=1,end_column=12)
        main.row_dimensions[last].height=62
        for col in ('J','K','L'):
            main.column_dimensions[col].width=24
        main.print_area=f'A1:L{last}'
        book.remove(detail)
        book.active=0
        space_publication_tables(main)
        format_grouped_panel(main, '(C)', 2, 9)
    book.save(path)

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
    # Use the same shared Cα positions for every domain pair.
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
    # J-chain contact is assessed over the entire Fcµ chain.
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
            values = g
            if pos==467 and col in ('Backbone_RMSD_A','Absolute_circular_Chi1_difference_deg'):
                values = g[g.Chain.ne(ref_id)]
            v = values[col].dropna()
            rec.update({col+"_n": len(v), col+"_median": v.median() if len(v) else np.nan,
                        col+"_min": v.min() if len(v) else np.nan, col+"_max": v.max() if len(v) else np.nan})
        summary_rows.append(rec)
    ligand_check(sum(x['Chains_total'] for x in summary_rows)==len(hub)==len(keys)*len(HUB), 'S8 grouping lost observations')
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
            {'Item':'J context','Definition':'Fcµ chain with at least one resolved heavy-atom contact to a configured J chain (≤4.5 Å), or no detected contact, or no configured J-chain atoms; not a Cµ4-specific J contact measure. Codes: 1 = contact; 0 = no contact within the cutoff among resolved atoms; J chain not modeled = J-chain coordinates unavailable. Minimum distance is calculated without a cutoff when both partners have resolved atoms.'},
            {'Item':'Other IgM chain context','Definition':'Residue-specific heavy-atom distance to any other configured Fcµ chain (excludes self, FcµR, J chain and nonprotein atoms). Contact ≤4.5 Å. Nearest distance is not cutoff-truncated. Codes: 1 = contact; 0 = no contact within the cutoff among resolved atoms. Absent source/target coordinates retain their specific status. Chain IDs identify detected partners.'},
            {'Item':'Receptor distance','Definition':'Minimum resolved heavy-atom distance from the Fcµ residue to any configured FcµR-D1 chain, without a cutoff. The existing minimum detected contact distance is retained separately; missing source coordinates are unavailable.'},
            {'Item':'Local geometry reference','Definition':f'Each Cµ4 chain fitted to {ref_id} using common resolved Cα positions; median and range are descriptive across modeled chains, not independent biological replicates.'},
            {'Item':'Arg467 sensitivity','Definition':'Primary Arg467 backbone and |Δχ₁| summaries exclude the reference chain only. Contacts retain all evaluable chains. S8C Δ = median with J-chain contact minus median without. Alternative references are Cµ4 chains from 7YTE, 7YSG and 8BPG excluding the primary reference. Directions use unrounded differences.'},
            {'Item':'Missing observations','Definition':'Each geometry metric has its own evaluable count; unresolved positions or undefined χ1 are NA, not zero. Negative contacts are limited to resolved atoms.'},
            {'Item':'Interpretation','Definition':'Assembly types: isolated Cµ4 dimer (7YTE), Fcµ–J (7YTC, 7YTD, 8BPE, 8BPF), and Fcµ–J–SC (7YSG). Modeled FcµR-D1:Fcµ–J stoichiometries: 1:1 (7YTC), 4:1 (7YTD), and 8:1 (8BPE). Grouping is descriptive and confounded by PDB, assembly and model coverage; no causal J-chain effect, ligand energetics or affinity is inferred.'},
        ]),
    })
    add_s8_sheets(out/'Table_S8_IgM_Cµ4_structural_heterogeneity_source_data.xlsx',
                  arg467_tables(hub,domains,xyz,ref_id))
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
    # Only the shorter observed construct permits unpenalized terminal gaps.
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
    # Cα-only copies use reference numbering. The original mapping is retained.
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
            elif k=='FCAMR' and args.fcamr_model_kind=='predicted' and not np.isfinite(pl):
                raise ValueError(f'Missing pLDDT at FcαµR residue {struct}')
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
    # Incomplete atom sets can support a positive contact.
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

def s8_pair_breakdown(pairs):
    from collections import defaultdict
    order = ('7YTE', '7YTC', '7YTD', '7YSG', '8BPE', '8BPF', '8BPG')
    ids = defaultdict(set)
    values = defaultdict(list)
    seen = set()
    for a, b, value in pairs:
        a, b = str(a).strip(), str(b).strip()
        key = tuple(sorted((a, b)))
        require(a != b and key not in seen, f'S8 duplicate or self-pair: {key}')
        seen.add(key)
        for tag in key:
            pdb, _, chain = tag.partition(':')
            require(bool(pdb and chain), f'S8 invalid PDB:chain identifier: {tag}')
            ids[pdb].add(tag)
        v = float(value)
        require(np.isfinite(v) and v >= 0, f'S8 invalid RMSD for {key}')
        values[tuple(t.partition(':')[0] for t in key)].append(v)
    require(set(ids) == set(order), f'S8 unexpected structure set: {sorted(ids)}')
    n = sum(map(len, ids.values()))
    require(len(seen) == n*(n-1)//2, 'S8 incomplete pairwise RMSD records')
    within, between = [], []
    matrix = pd.DataFrame(index=order, columns=order, dtype=object)
    for i, a in enumerate(order):
        for b in order[i:]:
            v = values[tuple(sorted((a, b)))]
            na, nb = len(ids[a]), len(ids[b])
            same = a == b
            expected = na*(na-1)//2 if same else na*nb
            require(len(v) == expected and expected > 0, f'S8 invalid pair count for {a}, {b}')
            med = float(np.median(v))
            row = ({'PDB ID': a, 'Cµ4 domains (n)': na} if same else
                   {'PDB ID 1': a, 'PDB ID 2': b, 'Domains 1 (n)': na, 'Domains 2 (n)': nb})
            row.update({'Chain pairs (n)': len(v), 'Median (Å)': med,
                        'Min (Å)': min(v), 'Max (Å)': max(v)})
            (within if same else between).append(row)
            matrix.loc[a, b] = matrix.loc[b, a] = med
    return pd.DataFrame(within), pd.DataFrame(between), matrix.rename_axis('PDB ID').reset_index()


def s8_expanded(path):
    sections, note = F.s8(path)
    data = F.read(path, 'Pairwise_RMSD')
    a = F.col(data, 'PDB ID and IgM heavy-chain ID 1', 'PDB ID and IgM chain 1')
    b = F.col(data, 'PDB ID and IgM heavy-chain ID 2', 'PDB ID and IgM chain 2')
    v = F.col(data, 'Cα RMSD (Å)')
    within, between, matrix = s8_pair_breakdown(zip(a, b, v))
    extra = [
        ('(A1) Within-entry pairwise Cµ4 Cα RMSDs by PDB entry', within),
        ('(A2) Between-entry pairwise Cµ4 Cα RMSDs by PDB entry pair', between),
        ('(A3) Median pairwise Cα RMSD within and between PDB entries (Å)', matrix),
    ]
    note = ('Panel A pools individual chain pairs separately within and between entries. '
            'A1 and A2 summarize each entry or entry pair. '
            'The reference chain applies only to local measurements in B. ' + note)
    sheets=pd.ExcelFile(path).sheet_names
    if 'S8C_summary' in sheets:
        extra_c=[('(C) Arg467 sensitivity to reference selection',pd.read_excel(path,sheet_name='S8C_summary'))]
        if 'S8C_self' in sheets:
            extra_c.append(('(C, continued) Reference-chain inclusion check',pd.read_excel(path,sheet_name='S8C_self')))
        note=note.replace('The reference chain applies only to local measurements in B. ', '') + (
            ' B and C exclude the reference chain from primary Arg467 backbone and |Δχ₁| summaries only. '
            'Contact counts retain all evaluable chains. C reports Δ = median with J-chain contact minus median without. '
            'The alternative references are Cµ4 domains from 7YTE, 7YSG and 8BPG excluding the primary reference. '
            'Direction counts use unrounded values. See S8C_details for individual comparisons. Reference choices are not independent replicates.')
    else:
        print('[WARN] Legacy source lacks S8C. Run --structures to regenerate.')
        extra_c=[]
    local = sections[1][1].copy()
    jcol = 'Fcµ–J-chain contact'
    dist = 'Min. J-chain distance (Å), median [min–max]'
    no_j = local[jcol].eq('—')
    require(no_j.equals(local[dist].eq('—')), 'Inconsistent J-chain coverage')
    local.rename(columns={'Fcµ residue':'Cµ4 residue',
                          'Other Fcµ-chain contact':'Residue contacts another Fcµ chain',
                          jcol:'Fcµ chain contacts J chain'}, inplace=True)
    for key in ('Residue contacts another Fcµ chain','Fcµ chain contacts J chain'):
        local[key] = local[key].map(lambda v: int(v) if v in ('1','0') else v)
    parts = []
    if (~no_j).any():
        parts.append(('(B1) Backbone RMSDs, |Δχ₁| and interchain contacts at Cµ4 residues Asn465–Glu468 (J chain modeled)', local.loc[~no_j]))
    if no_j.any():
        parts.append(('(B2) Backbone RMSDs, |Δχ₁| and interchain contacts at Cµ4 residues Asn465–Glu468 (no J chain modeled)',
                      local.loc[no_j].drop(columns=['Fcµ chain contacts J chain',dist])))
    for _, frame in parts:
        require(not frame.isin(['—']).any().any(), 'Undefined contact or distance in S8B. Check model coverage.')
    return sections[:1] + extra + parts + extra_c, note


def format_receptor_table(path,number):
    from openpyxl import load_workbook
    from openpyxl.styles import Alignment
    from openpyxl.utils import get_column_letter
    from openpyxl.worksheet.properties import PageSetupProperties
    from openpyxl.worksheet.page import PageMargins
    from copy import copy
    book=load_workbook(path)
    ws=book['Table '+number]
    panels=[c.row for c in ws['A'] if str(c.value).startswith(('(A)','(B)'))]
    a,b=panels
    end=next(c.row for c in ws['A'] if str(c.value).startswith('Note.'))
    if number=='S7':
        title='Contacts and disulfide geometry of FcµR-D1 cysteine residues across FcµR–IgM structures'
        labels=['Cysteine contacts with Fcµ and its Cµ4 domain','Intrachain disulfide geometry in FcµR-D1']
        fields=[
            ['FcµR-D1 cysteine','All heavy atoms\nChains, n/N (c)','Side-chain heavy atoms\nChains, n/N (c)',
             'All heavy atoms\nChains, n/N (c)','All heavy atoms\nPDB entries, n/N',
             'Side-chain heavy atoms\nChains, n/N (c)','Side-chain heavy atoms\nPDB entries, n/N'],
            ['Disulfide pair','Chains with both Sγ atoms (n/N)','Evaluable PDB entries (n)','Sγ–Sγ distance (Å), median [min–max]']]
        widths=[21,23,23,26,23,23,23]
        note=(
                'FcµR-D1 numbering follows UniProt O60667. In A, atom selection applies to FcµR-D1 cysteine residues; all resolved heavy atoms of the corresponding Fcµ or Cµ4 region are considered. '
                'A contact requires a minimum distance ≤ 4.5 Å between resolved heavy atoms. '
                'For FcµR-D1 chains, n counts chains with a contact, N counts chains with a calculable minimum distance and c counts evaluable chains with the complete expected cysteine atom set for the specified selection. '
                'For PDB entries, n/N counts entries with at least one contact among entries with at least one evaluable chain. '
                'In B, n/N counts chains with both Sγ atoms resolved among all modeled FcµR-D1 chains. An entry is evaluable if both Sγ atoms are resolved in the same chain. Distances are calculated from the deposited coordinates.'
            ).strip()
    else:
        n_positions=len({ws.cell(i,1).value for i in range(b+3,end) if ws.cell(i,1).value})
        title='Sequence and structure alignments of FcµR-D1 with the FcαµR Ig-like domain and pIgR-D1'
        labels=['Pairwise structural alignments with FcµR-D1',
                'Residue correspondence at selected FcµR-D1 positions']
        fields=[['Comparison domain','Structure type','Aligned residue pairs (n)','Cα RMSD (Å)',
                 'TM-score (FcµR-D1 normalization)','TM-score (comparison-domain normalization)'],
                ['FcµR-D1 residue','Comparison domain','Aligned residue (MAFFT L-INS-i)',
                 'Aligned residue (MAFFT G-INS-i)','Aligned residue (TM-align)',
                 'Concordance']]
        widths=[20,24,24,24,32,25]
        for row in ws.iter_rows(min_row=a+3,max_row=b-1):
            for j in (3,4,5):
                if isinstance(row[j].value,(float,int)):
                    row[j].number_format='0.00' if j==3 else '0.00000'
    ws['A1']='Table '+number+'. '+title
    if number=='S9':
        note=str(ws.cell(end,1).value).removeprefix('Note. ')
    ws.cell(end,1).value='Note. '+note.strip()
    book.properties.title=ws['A1'].value
    book.properties.description=note
    for i,w in enumerate(widths[:max(map(len,fields))],1):
        ws.column_dimensions[get_column_letter(i)].width=w
    for idx,label,headers in zip(panels,labels,fields):
        ws.cell(idx,1).value=ws.cell(idx,1).value[:3]+' '+label
        cols=[c for c in ws[idx+2] if c.value is not None]
        require(len(cols)==len(headers),'Unexpected '+number+' columns')
        for c,h in zip(cols,headers): c.value=h
        ws.row_dimensions[idx+2].height=72 if number=='S9' else 60
        ws.row_dimensions[idx].height=23
    for i in range(1,end):
        if i not in (1,a,b,a+2,b+2):
            ws.row_dimensions[i].height=(34 if number=='S9' else 26) if ws.cell(i,1).value is not None else 7
    ws.row_dimensions[end].height=248 if number=='S9' else 190
    ws.row_dimensions[1].height=46
    ws['A1'].alignment=Alignment(wrap_text=True,vertical='center')
    if number=='S7':
        for start,stop,label in [(2,3,'Contacts with Fcµ'),(4,7,'Contacts with Cµ4')]:
            ws.merge_cells(start_row=a+1,end_row=a+1,start_column=start,end_column=stop)
            cell=ws.cell(a+1,start,label)
            cell._style=copy(ws.cell(a+2,start)._style)
        ws.row_dimensions[a+1].height=26
        ws.row_dimensions[a+2].height=74
    ws.print_area=f'A1:{get_column_letter(max(map(len,fields)))}{end}'
    ws.sheet_properties.pageSetUpPr=PageSetupProperties(fitToPage=True)
    ws.page_setup.paperSize=ws.PAPERSIZE_A3 if number=='S9' else ws.PAPERSIZE_A4
    ws.page_setup.orientation='portrait' if number=='S9' else 'landscape'
    ws.page_setup.fitToWidth=ws.page_setup.fitToHeight=1
    ws.page_margins=PageMargins(left=.3,right=.3,top=.4,bottom=.4)
    if number=="S7":
        space_publication_tables(ws)
        format_grouped_panel(ws, '(A)', 1, 7)
    book.save(path)


def s9_publication(path):
    sections, _ = F.s9(path)
    a, b = (frame.copy() for _,frame in sections)
    names={'FcαµR':'FcαµR Ig-like domain','pIgR':'pIgR-D1'}
    types=dict(zip(a.iloc[:,0],a.iloc[:,1]))
    for frame in (a,b):
        frame['Target receptor']=frame['Target receptor'].map(names)
        require(frame['Target receptor'].notna().all(),'Unexpected receptor name')
    raw=F.read(path,'Residue_Correspondence')
    marks=F.col(raw,'TM-align correspondence marker','TM-align marker','TM align marker')
    mapping=[]
    for idx,row in b.iterrows():
        seq1,seq2,struct=row.iloc[2:5]
        kind=types[{'FcαµR Ig-like domain':'FcαµR','pIgR-D1':'pIgR'}[row.iloc[1]]]
        available=struct not in ('Unaligned','No model')
        confident=True
        if kind=='Predicted' and available:
            v=row['TM-align candidate pLDDT']
            require(isinstance(v,(int,float,np.number)) and 0<=v<=100,
                    f'Invalid or absent pLDDT for {struct}')
            b.at[idx,'TM-align candidate']=f'{struct} ({v:.2f})'
            confident=v>=70
        if kind=='No model':
            mapping.append('No model')
            continue
        match=bool(available and seq1==seq2==struct and str(marks.iloc[idx])==':' and confident)
        require(match==(row['Candidate status']=='Concordant'),
                f'Inconsistent correspondence at {row.iloc[0]} in {row.iloc[1]}')
        mapping.append(int(match))
    b=b.drop(columns=['TM-align candidate pLDDT'],errors='ignore')
    b['Candidate status']=mapping
    manifest=pd.read_excel(path,sheet_name='Input_manifest')
    manifest.columns=[str(col).replace('_',' ').strip().lower() for col in manifest.columns]
    sources=[]
    for key,label in [('FCMR','FcµR-D1'),('FCAMR','FcαµR'),('PIGR','pIgR-D1')]:
        hit=manifest[manifest['input']==key+'_structure']
        if hit.empty and types.get('FcαµR')=='No model' and key=='FCAMR':
            continue
        require(len(hit)==1, f'Check structural provenance for {key}')
        rec=hit.iloc[0]
        name=Path(str(rec['path']).replace(chr(92),'/')).stem
        chain=rec['author chain']
        kind=str(rec['model kind']).lower()
        if kind=='predicted':
            origin=('AlphaFold DB ' if name.startswith('AF-') else 'predicted model ')+name
        else:
            origin=('PDB ' if len(name)==4 else 'experimental structure ')+name
        sources.append(f'{label} ({origin}, chain {chain})')
    note=('Structures used were '+', '.join(sources[:-1])+' and '+sources[-1]+'. '
          'Residue numbering follows UniProt O60667 (FcµR), RefSeq NP_114418.2 (FcαµR) and UniProt P01833 (pIgR). '
          'RMSD, root-mean-square deviation. Domain length is the number of Cα positions supplied to TM-align. '
          'In B, concordance requires that both MAFFT alignments and TM-align map the FcµR-D1 residue to the same position with a Cα–Cα distance < 5 Å after superposition. '
          'For predicted structures, the aligned residue must also have a predicted local distance difference test score (pLDDT) ≥ 70. Values in parentheses indicate pLDDT scores for structurally aligned residues in the predicted FcαµR domain. '
          'Concordance is coded as 1 when all criteria are met and 0 otherwise. Amino acid identity is not required. '
          'Gap indicates a gap in the aligned comparison sequence. Unaligned indicates no TM-align counterpart.')
    if 'No model' in mapping:
        a=a.replace('—','No model')
        note+=' No model indicates that no structure was supplied for the domain.'
    return [(sections[0][0],a),(sections[1][0],b)],note


def format_grouped_panel(ws, panel, labels, columns):
    from copy import copy
    from openpyxl.styles import Alignment, Border, Side, PatternFill
    title = next(c.row for c in ws['A'] if str(c.value).startswith(panel+' '))
    top = title + 2
    bottom = top + 1
    last = bottom
    while ws.cell(last + 1, 1).value is not None:
        last += 1
    rule = Side(style='medium', color='222222')
    fine = Side(style='thin', color='555555')
    for col in range(1, labels + 1):
        anchor = ws.cell(top, col)
        lower = ws.cell(bottom, col)
        require(anchor.value is None and lower.value is not None, 'Unexpected grouped header')
        anchor.value = lower.value
        anchor._style = copy(lower._style)
        ws.merge_cells(start_row=top, end_row=bottom, start_column=col, end_column=col)
    ws.row_dimensions[top].height = 32 if panel == '(A)' else 48
    ws.row_dimensions[bottom].height = 56
    for r in range(top, last + 1):
        for col in range(1, columns + 1):
            cell = ws.cell(r, col)
            cell.fill = PatternFill()
            cell.alignment = Alignment(horizontal='left' if r > bottom and col == 1 else 'center',
                                       vertical='center', wrap_text=True)
            cell.border = Border(top=rule if r == top else None,
                                 bottom=rule if r == last else fine if r == bottom or (r == top and col > labels) else None)
    if panel == '(C)':
        ws.cell(top, 3).value = ws.cell(top, 3).value.replace(' (', '\n(', 1)


def space_publication_tables(ws):
    from openpyxl.utils import get_column_letter
    def empty(r):
        return all(cell.value is None for cell in ws[r])
    titles = [c.row for c in ws['A'] if str(c.value).startswith(('Table S', '('))
              or c.value == 'S8C_details']
    for r in reversed(titles):
        if empty(r + 1):
            continue
        pos = r + 1
        ranges = list(ws.merged_cells.ranges)
        ws.merged_cells.ranges.clear()
        ws.insert_rows(pos)
        for k in sorted(list(ws.row_dimensions), reverse=True):
            if k >= pos:
                dim = ws.row_dimensions.pop(k)
                dim.index = k + 1
                ws.row_dimensions[k + 1] = dim
        for area in ranges:
            if area.min_row >= pos:
                area.shift(row_shift=1)
            ws.merged_cells.add(area)
        for br in ws.row_breaks.brk:
            if br.id >= pos:
                br.id += 1
        ws.row_dimensions[pos].height = 7 if ws.title == 'Table S7' else 18
    ws.print_area = f'A1:{get_column_letter(ws.max_column)}{ws.max_row}'


def export_formal_tables(root, only=None):
    targets = {
        'S7': ('Table_S7_FcµR_D1_cysteine_geometry_source_data.xlsx', lambda p: F.s7(F,p)),
        'S8': ('Table_S8_IgM_Cµ4_structural_heterogeneity_source_data.xlsx', s8_expanded),
        'S9': ('Table_S9_receptor_domain_comparison_source_data.xlsx', s9_publication),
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
        if number=='S8':
            require({'S8C_summary','S8C_details','S8C_self'} <= set(pd.ExcelFile(path).sheet_names),
                    'Regenerate the complete S8 source with --structures before submission.')
        sections, note = build(path)
        dest = root / 'Submission_Tables' / {'S7':'Table_S7_FcµR_D1_cysteine_disulfide_geometry.xlsx','S8':'Table_S8_FcµR_Cµ4_local_geometry.xlsx','S9':'Table_S9_receptor_correspondence.xlsx'}[number]
        dest.parent.mkdir(parents=True, exist_ok=True)
        F.write_table(dest, number, sections, note)
        if number in ("S7","S9"):
            format_receptor_table(dest,number)
        if number=='S8' and 'S8C_summary' in pd.ExcelFile(path).sheet_names:
            add_s8_sheets(dest,{'S8C_details':pd.read_excel(path,sheet_name='S8C_details',usecols='A:L').rename(columns={'PDB entry analyzed':'Target PDB ID'}).dropna(subset=['Target PDB ID'])})
        if number in ('S8','S9'):
            from openpyxl import load_workbook
            verify=load_workbook(dest, read_only=True)
            try:
                for sheet in verify:
                    for row in sheet.values:
                        require(not any('—' in str(v) or v=='Alignment disagreement' for v in row),
                                f'Unexpected placeholder in {sheet.title}')
            finally:
                verify.close()
        completed.append(number)
        print(f'[OK] {dest.resolve()}')
    require(bool(completed), 'No completed S7–S9 workbooks available.')
    return completed


DEFAULT_FCMR_FASTA = Path(F.REFERENCE_FASTA)
DEFAULT_FCAMR_FASTA = Path(F.PDB_DIR) / 'NP_114418.2.fasta'
DEFAULT_PIGR_FASTA = Path(F.PDB_DIR) / 'P01833.fasta'
DEFAULT_FCMR_PDB = Path(F.PDB_DIR) / '8BPF.pdb'
DEFAULT_PIGR_PDB = Path(F.PDB_DIR) / '6KXS.pdb'
DEFAULT_FCAMR_PDB = None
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
    roots=[Path.home()/'bin', Path('/opt/homebrew/bin'),
           Path('/usr/local/bin'), Path.home()/'.local/bin']
    for prefix in ('miniforge3','miniconda3','anaconda3','mambaforge'):
        roots.append(Path.home()/prefix/'envs/fcmr-align/bin')
    for root in roots:
        found=shutil.which(str(root/value))
        if found: return found
    return value


def prepare_receptor_inputs(args):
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
    p.add_argument('--export-s8-s9', action='store_true',help='Export S8 and S9 only from existing source workbooks')
    args=p.parse_args(argv); root=args.out_dir
    if args.export_s8_s9:
        if args.structures or args.receptors or args.cysteines or args.export_submission:
            p.error('--export-s8-s9 must be used alone with --out-dir')
        return export_formal_tables(root,only={'S8','S9'})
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
