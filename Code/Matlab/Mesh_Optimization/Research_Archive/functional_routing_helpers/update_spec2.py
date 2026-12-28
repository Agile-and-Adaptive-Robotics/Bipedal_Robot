import json

p = 'objective_spec.json'
spec = json.load(open(p, encoding='utf-8'))
names = [t['name'] for t in spec['terms']] if not isinstance(spec['terms'], list) else [t['name'] for t in spec['terms']]
have = set()
for t in spec['terms']:
    have.add(t['name'])
if 'attachment_deviation' not in have:
    spec['terms'].append({
        'name': 'attachment_deviation',
        'class': 'regularizer',
        'weight': 2.0,
        'normalization': 'mean displacement in mm divided by 25 mm',
        'definition': ('Ben 2026-11-04 (Connor-methods lineage, light): mean '
                       'displacement of the movable attachments from their ORIGINAL '
                       'human seed points, owning-body frame. Keeps the force vector '
                       'roughly aligned with the anatomy it replaces and prevents the '
                       'far-off-bone solutions accepted by old Opt_run/Opt_run_Ext '
                       'campaigns. Shortening is never penalized by this term.')
    })
if 'actuator_length' not in have:
    spec['terms'].append({
        'name': 'actuator_length',
        'class': 'regularizer',
        'weight': 2.0,
        'normalization': 'lengthening beyond seed length, fraction of seed (L0Seed+tendonSeed)',
        'definition': ('Ben 2026-11-04: only LENGTHENING penalized — shortening is '
                       'free. Per-group weights make long muscles pay more: grac 8, '
                       'vas_int 4, bifemlh 4 (lengthWeightOverrides), default 2. '
                       'Makes the long pinned+bowden setup more expensive for gracilis '
                       'than a small reverse pulley.'),
        'lengthWeightOverrides': [
            {'name': 'grac', 'weight': 8.0},
            {'name': 'vas_int', 'weight': 4.0},
            {'name': 'bifemlh', 'weight': 4.0}
        ]
    })
if 'lengthWeightOverrides' not in spec:
    spec['lengthWeightOverrides'] = [
        {'name': 'grac', 'weight': 8.0},
        {'name': 'vas_int', 'weight': 4.0},
        {'name': 'bifemlh', 'weight': 4.0}
    ]
spec['status_note'] = spec.get('status_note', '') + (
    ' | 2026-11-04 evening: attachment_deviation + actuator_length terms added '
    '(Ben directive), signed deficit in force.')
json.dump(spec, open(p, 'w', encoding='utf-8'), indent=2)
print('spec terms now:', [t['name'] for t in spec['terms']])
