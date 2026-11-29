"""Region selection, group composition and numerical regression tests."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from ipsae.cli import main, parse_args
from ipsae.contacts import prepare_geometry
from ipsae.objects import build_objects, ObjectContacts
from ipsae.readers import load_model
from ipsae.scores import calculate_scores, score_direction

DATA = Path(__file__).parent / 'data'


@pytest.fixture
def model(tmp_path):
    # Two proteins, a nucleotide chain, and a ligand. The second half of A
    # is far from B; A1 and A2 are close enough for an intrachain interface.
    rows = []
    for chain, typ, coords in [('A','prot',[0,2,40,42]), ('B','prot',[1,3,60,62]),
                               ('C','nuc',[0,2,4,6]), ('D','lig',[1])]:
        for i,x in enumerate(coords,1):
            if typ == 'prot':
                res, atoms = 'ALA', [('N','N',0,0),('CA','C',.5,0),('C','C',.5,.7)]
            elif typ == 'nuc':
                res, atoms = 'DA', [("C1'",'C',0,0),("C3'",'C',.5,0),("C4'",'C',.5,.7)]
            else:
                res, atoms = 'ATP', [('C1','C',0,0)]
            for atom,element,dx,dy in atoms:
                rows.append(f'{"HETATM" if typ=="lig" else "ATOM"} {len(rows)+1} {element} "{atom}" . {res} {chain} {i} {x+dx} {dy} 0 {i} {chain}')
    cif = tmp_path/'model.cif'
    cif.write_text('''data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
'''+'\n'.join(rows)+'\n')
    pae = np.full((13,13), 3.0)
    np.fill_diagonal(pae,0)
    pae[0,1]=2; pae[1,0]=6
    pae[:4,12]=1; pae[12,:4]=9
    pae[0,2]=15
    p = tmp_path/'pae.json'; p.write_text(json.dumps({'pae':pae.tolist()}))
    d = load_model([str(cif),str(p)], verbose=False)
    return d, prepare_geometry(d.atoms), cif, p


def test_regions_all_pairs_and_original_scores(model):
    d,g,*_ = model
    base = calculate_scores(d.pae,d.tokens,g,all_pairs=True)
    result = calculate_scores(d.pae,d.tokens,g,all_pairs=True,regions=['A,B:1-2=PH','A,B:3-4=Kinase'])
    pd.testing.assert_frame_equal(base,result.iloc[:len(base)].reset_index(drop=True))
    # Four regions against other regions (6 pairs) plus each against three
    # full chains (12 pairs). Full parent vs own region is never scored.
    assert len(result)==len(base)+18
    assert not any(r.chn1==r.chn2 and ('AA_4' in (r.mol1,r.mol2)) for r in result.itertuples())
    assert result.iloc[len(base):].iptm.isna().all()
    row = result[(result.chn1=='A')&(result.chn2=='A')].iloc[0]
    assert {row.mol1,row.mol2}=={'PH','Kinase'}
    assert row.n0_12 <= 2 and row.n0_21 <= 2
    fixed = calculate_scores(d.pae,d.tokens,g,all_pairs=True,regions=['A:1=H1','A:2=H2'],protein_fixed_d0=4)
    r = fixed[(fixed.mol1=='H1')&(fixed.mol2=='H2')].iloc[0]
    assert r.d0_12==r.d0_21==4
    assert r.ipsae12==pytest.approx(1/(1+(2/4)**2))
    assert r.ipsae21==pytest.approx(1/(1+(6/4)**2))
    assert r.ipsae==r.ipsae12


def test_contacts_are_region_specific(model):
    d,g,*_=model
    specs=['A:1=H1','A:2=H2','A:3-4=Far','B:1-2=Near']
    objs=build_objects(d.tokens,specs)
    lookup={o.mol:o for o in objs if o.kind=='region'}
    contacts=ObjectContacts(d.tokens,g)
    assert contacts.contacts(lookup['H1'],lookup['H2'],5)==({'A:res:1:ALA'},{'A:res:2:ALA'})
    assert contacts.contacts(lookup['Far'],lookup['Near'],5)==(set(),set())
    r=calculate_scores(d.pae,d.tokens,g,regions=specs)
    assert ((r.mol1=='H1')&(r.mol2=='H2')).any()
    assert not ((r.mol1=='Far')&(r.mol2=='Near')).any()


def test_union_nested_groups_and_nucleic_acid(model):
    d,g,*_=model
    specs=['A,B:1-2=PH','A:2-3=Overlap','C:1+3=DNApart']
    groups=['A:PH+Overlap=Union','Union+B:PH=Both','DNApart+D=DNAwithLigand']
    objs=build_objects(d.tokens,specs,groups)
    by={(o.chn,o.mol):o for o in objs}
    assert by['A','Union'].indices.tolist()==[0,1,2]
    assert by['A+B','Both'].indices.tolist()==[0,1,2,4,5]
    assert by['C','DNApart'].indices.tolist()==[8,10]
    r=calculate_scores(d.pae,d.tokens,g,regions=specs,groups=groups,all_pairs=True,protein_fixed_d0=3)
    assert not any({x.mol1,x.mol2}=={'Union','Both'} for x in r.itertuples())
    row=r[(r.mol1=='Both')&(r.mol2=='DNAwithLigand')].iloc[0]
    assert row.n0_12==3 and row.n0_21==5
    assert row.d0_12==2 and row.d0_21==3
    assert row.ipsae==max(row.ipsae12,row.ipsae21)
    # Plain regions maintain protein->ligand direction, not max of both.
    lig=r[(r.mol1=='PH')&(r.mol2=='ATP')&(r.chn1=='A')].iloc[0]
    assert lig.ipsae_source=='ipsae12'


@pytest.mark.parametrize('regions,groups,message',[
    (['A,B:1=PH'],['PH+C=G'],'Ambiguous'),
    (['A:1-5=Bad'],[],'missing modeled'),
    (['A:3-1=Bad'],[],'Reversed'),
    (['A:1=H','A:2=H'],[],'Duplicate'),
    (['D:1=Bad'],[],'requires a polymer'),
    (['X:1=Bad'],[],'Unknown'),
    (['A:1=B'],[],'conflicts'),
    (['A:1=H'],['H+A:H=G'],'repeated molecular'),
    (['A:1=H'],['G+H=Q','A+B=G'],'Unknown'),
])
def test_validation(model,regions,groups,message):
    d,*_=model
    with pytest.raises(ValueError,match=message):
        build_objects(d.tokens,regions,groups)


def test_modified_residue_units_not_double_counted(model):
    d,*_=model
    tokens=d.tokens.copy()
    # Mimic a modified residue represented by two atom tokens, with both
    # sharing its original residue unit key.
    copy=tokens.iloc[[0]].copy(); copy['token_id']=14; copy['atom_name']='CB'; copy['frame_valid']=False
    tokens=pd.concat([tokens,copy],ignore_index=True)
    objects=build_objects(tokens,['A:1=Modified'])
    o=next(o for o in objects if o.mol=='Modified')
    assert o.indices.tolist()==[0,13]
    pae=np.full((14,14),2.0)
    res=score_direction(pae,tokens,[1],o.indices,'prot',set())
    assert res.n0==1


def test_cli_diagnostics_and_multi_specs(model):
    d,g,cif,p=model
    argv=['--region','A:1=H1','A:2=H2',str(cif),'--group','H1+H2=Helix','B+C=Partner',str(p),
          '--all-pairs','--write-by-token','--write-interface','--write-pymol','--write-pae-png']
    args=parse_args(argv)
    assert args.files==[str(cif),str(p)]
    assert args.region==['A:1=H1','A:2=H2']
    assert args.group==['H1+H2=Helix','B+C=Partner']
    assert main(argv)==0
    root=cif.parent
    out=pd.read_csv(root/'model_ipsae.tsv',sep='\t')
    objects=pd.read_csv(root/'model_objects.tsv',sep='\t')
    by=pd.read_csv(root/'model_ipsae_by_token.tsv',sep='\t')
    interface=pd.read_csv(root/'model_interface.tsv',sep='\t')
    assert {'H1','H2','Helix','Partner'} <= set(objects.mol)
    assert ((by.mol1=='H1')&(by.mol2=='H2')&(by.chn1=='A')&(by.chn2=='A')).any()
    assert ((interface.mol=='H1')&(interface.partner_mol=='H2')).any()
    assert (root/'model_pae.png').exists()
    script=(root/'model_interface.pml').read_text()
    labels=[line.split(',')[0] for line in script.splitlines() if line.startswith('select ')]
    assert len(labels)==len(set(labels))
    for pair in out.itertuples():
        for direction in ('12','21'):
            vals=by[(by.chn1==pair.chn1)&(by.chn2==pair.chn2)&(by.mol1==pair.mol1)&(by.mol2==pair.mol2)&(by.direction.astype(str)==direction)]
            score=getattr(pair,'ipsae'+direction)
            if pd.notna(score):
                assert vals.ipsae.max()==pytest.approx(score,abs=1e-6)


def test_batch_region_and_openfold3_discovery(tmp_path):
    from ipsae.batch import discover_models
    for name,src in [('job_model.pdb','model.pdb'),('job_confidences.json','pae.json'),('job_confidences_aggregated.json','summary.json')]:
        (tmp_path/name).write_bytes((DATA/src).read_bytes())
    jobs,warnings=discover_models(tmp_path)
    assert len(jobs)==1 and jobs[0][2].name=='job_confidences_aggregated.json'
    assert not warnings
    assert main([str(tmp_path),'--region','A:1=Single','--protein-fixed-d0','4','--all-pairs'])==0
    assert (tmp_path/'job_model_objects.tsv').exists()
    assert (tmp_path/'ipsae_all.tsv').exists()
