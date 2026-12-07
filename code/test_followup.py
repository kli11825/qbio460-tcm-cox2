"""Checks for endpoint, species, unit, and source control separation."""
import unittest
from followup import make_rows,SOURCES
from refit_supplement import fit

class FollowupGuards(unittest.TestCase):
 def test_panel_counts_and_missingness(self):
  rows=make_rows();self.assertEqual(len(rows),69)
  self.assertEqual(sum(x['relation']=='nd' for x in rows),5)
  self.assertTrue(all(x['value'] is None for x in rows if x['relation']=='nd'))
 def test_control_same_assay_and_species(self):
  rows=make_rows()
  for study in SOURCES:
   controls=[r for r in rows if r['study']==study and r['endpoint']=='IC50' and r['target']=='COX-2' and r['role']=='pharmaceutical control']
   self.assertEqual(len(controls),1);self.assertEqual(controls[0]['value'],SOURCES[study]['control_uM'])
  self.assertTrue(all(r['species']=='ovine COX-1' for r in rows if r['target']=='COX-1'))
 def test_censored_and_screen_values_remain_distinct(self):
  rows=make_rows();self.assertEqual(sum(r['target']=='COX-2' and r['relation']=='>' for r in rows),3)
  self.assertTrue(all(r['tested_concentration_uM'] is not None for r in rows if r['endpoint']=='percent inhibition'))
 def test_curve_requires_five_doses_and_bracketing(self):
  rows=[{'concentration_uM':i,'reported_inhibition_percent':v} for i,v in [(1,5),(2,8),(3,9),(4,10),(5,11)]]
  self.assertEqual(fit('x',rows,1)['status'],'insufficient_concentrations_or_no_50_percent_bracket')
if __name__=='__main__':unittest.main(verbosity=2)
