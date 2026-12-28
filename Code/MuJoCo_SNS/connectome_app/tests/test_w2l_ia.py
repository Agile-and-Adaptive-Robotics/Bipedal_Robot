"""Static role and source-identity checks. No native simulation is started."""
import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from controller_library import REPO, hierarchy, native108
from graph_ops import flat_document
from native_w2l import build_bytes, dec
from project import FileSession, classify_w2l_ia

SOURCE = (REPO / 'Neuromechanical_Models' / 'W2L_VirtualWalker_Newer_20261031'
          / 'W2L_VirtualWalker_Newer.aproj')


class IaRoles(unittest.TestCase):
    def assert_roles(self, doc):
        d = flat_document(doc)
        self.assertEqual((len(d['nodes']), len(d['edges'])), (108, 216))
        by_name = {n['label']: n for n in d['nodes']}
        links = {(e['fromId'], e['toId'], e['sign']) for e in d['edges']}
        sensors = {a['target_id'] for a in d.get('native', {}).get('adapters', [])
                   if a['source_data_type'] == 'Ia'}
        for side in ('L', 'R'):
            for joint in ('Hip', 'Knee', 'Ank'):
                prefix = f'{side} {joint} '
                for action, other in [('ext','flx'), ('flx','ext')]:
                    aff = by_name[prefix+action+' Ia IN']
                    inhibitory = by_name[prefix+action+' Ia']
                    self.assertEqual((aff['type'], aff['layer']), ('SN-Ia', 'Afferents'))
                    self.assertEqual((inhibitory['type'], inhibitory['layer']), ('IN-IaIN', 'Reflex INs'))
                    if 'native' in d:
                        self.assertIn(aff['id'], sensors)
                        self.assertNotIn(inhibitory['id'], sensors)
                    pf_joint = 'Knee' if joint == 'Ank' else joint
                    pf = by_name[f'{side} {pf_joint} PF {action}']
                    antagonist = by_name[prefix+'MN '+other]
                    self.assertIn((aff['id'], inhibitory['id'], 'exc'), links)
                    self.assertIn((pf['id'], inhibitory['id'], 'exc'), links)
                    self.assertIn((inhibitory['id'], antagonist['id'], 'inh'), links)

    def test_old_saved_and_new_ledger(self):
        flat = native108()
        self.assert_roles(flat)
        saved = hierarchy(flat)
        before = copy.deepcopy(saved)
        for group in saved['nodes']:
            for n in group['sub']['nodes']:
                if n['label'].endswith(' Ia IN'):
                    n.update(type='IN-IaIN', layer='Reflex INs')
                elif n['label'].endswith(' Ia'):
                    n.update(type='SN-Ia', layer='Afferents')
        self.assertNotEqual(saved, before)
        with tempfile.TemporaryDirectory() as temp:
            p = Path(temp) / 'old.sns.json'
            p.write_text(json.dumps(saved), encoding='utf8')
            opened = FileSession().open(p, 'old')
            self.assert_roles(opened)
            self.assertEqual(opened, before)
            self.assertEqual(json.loads(p.read_text(encoding='utf8')), saved)

    @unittest.skipUnless(SOURCE.is_file(), 'Reference project unavailable')
    def test_native_adapters_and_lossless_export(self):
        for path in (SOURCE, SOURCE.with_suffix('.asim')):
            d = FileSession().open(path, 'native')
            self.assert_roles(d)
            asim, project = build_bytes(d)
            self.assertEqual(asim, dec(d['native']['asim_b64']))
            self.assertEqual(project, SOURCE.read_bytes())

    def test_similar_names_alone_cannot_change_types(self):
        pair = [{'id': str(i), 'type': 'IN-IaIN',
                 'source_record': {'native_name': name, 'native_id': str(i)}}
                for i, name in enumerate(('L Hip ext Ia IN', 'L Hip ext Ia'))]
        before = copy.deepcopy(pair)
        classify_w2l_ia(pair, neuron_sha256='not the archived ledger')
        self.assertEqual(pair, before)
        classify_w2l_ia(pair, adapters=[{'direction':'PhysicalToNode',
                                        'source_data_type':'Ia', 'target_id':'1'}])
        self.assertEqual(pair, before)


if __name__ == '__main__':
    unittest.main()
