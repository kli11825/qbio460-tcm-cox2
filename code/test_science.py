"""Tests for scientific failure modes, not just happy-path execution."""
import unittest
import numpy as np
from common import TARGETS
from curate import normalize,potency,eligibility
from benchmark import scaffold_split
from sensitivity import components
import pandas as pd

class ScientificGuards(unittest.TestCase):
    def test_salt_parent_matches_neutral_parent(self):
        a=normalize('CC(C)Cc1ccc(C(C)C(=O)O)cc1')
        b=normalize('[Na+].CC(C)Cc1ccc(C(C)C(=O)[O-])cc1')
        self.assertEqual(a['inchikey'],b['inchikey'])
    def test_stereo_is_preserved_but_scaffold_is_shared(self):
        a=normalize('C[C@H](O)c1ccccc1');b=normalize('C[C@@H](O)c1ccccc1')
        self.assertNotEqual(a['inchikey'],b['inchikey']);self.assertEqual(a['scaffold'],b['scaffold'])
    def test_potency_units_censoring_and_endpoint(self):
        self.assertAlmostEqual(potency(100,'nM','=','IC50'),7)
        self.assertAlmostEqual(potency(.1,'uM','=','IC50'),7)
        for x in [(100,'nM','>','IC50'),(100,'nM','=','Ki'),(0,'nM','=','IC50'),(10,'ug.mL-1','=','IC50')]:self.assertIsNone(potency(*x))
    def test_high_confidence_wrong_target_description_is_rejected(self):
        r={'target_organism':'Homo sapiens','target_chembl_id':TARGETS['COX-2'],'standard_type':'IC50','standard_relation':'=','standard_value':100,'standard_units':'nM','standard_flag':1}
        a={'assay_organism':'Homo sapiens','confidence_score':9,'assay_type':'B','description':'Human PTGES biochemical enzyme inhibition with prostaglandin H2 substrate.'}
        self.assertIn('assay_description_does_not_confirm_requested_COX_isoform',eligibility(r,a))
        a['description']='Inhibition of human recombinant COX-2 using arachidonic acid substrate by ELISA.'
        self.assertEqual(eligibility(r,a,{'title':'Synthesis and experimental evaluation of novel COX-2 inhibitors'}),[])
        a['description']='Inhibition of COX-2 (unknown origin) using arachidonic acid.'
        self.assertIn('assay_text_species_unresolved',eligibility(r,a))
    def test_review_compilation_is_not_a_primary_assay_source(self):
        flags=eligibility({}, {}, {'title':'Recent advances in selective COX-2 inhibitors'})
        self.assertIn('review_source_requires_original_experiment',flags)
    def test_cellular_and_species_conflicts_remain_excluded(self):
        r={'target_organism':'Homo sapiens','target_chembl_id':TARGETS['COX-2']}
        a={'assay_organism':'Mus musculus','confidence_score':9,'assay_type':'B','description':'COX-2 inhibition in LPS stimulated macrophage cells.'}
        flags=eligibility(r,a)
        self.assertIn('assay_species_not_confirmed_human',flags);self.assertIn('cellular_or_mixed_assay_context',flags)
    def test_group_split_has_no_scaffold_leakage(self):
        groups=np.array(['a']*70+['b']*10+['c']*8+['d']*7+['e']*6+['f']*6+['g']*5+['h']*5)
        parts=scaffold_split(groups);again=scaffold_split(groups)
        self.assertEqual(len(set(np.concatenate(parts))),len(groups))
        for i in range(3):
            np.testing.assert_array_equal(parts[i],again[i])
            for j in range(i):self.assertFalse(set(groups[parts[i]])&set(groups[parts[j]]))
    def test_publication_scaffold_connections_are_transitive(self):
        g=pd.DataFrame({'scaffold':['a','b','b','c'],'document_id':['p1','p1','p2','p3']})
        labels=components(g)
        self.assertEqual(labels[0],labels[1]);self.assertEqual(labels[1],labels[2]);self.assertNotEqual(labels[2],labels[3])

if __name__=='__main__':unittest.main(verbosity=2)
