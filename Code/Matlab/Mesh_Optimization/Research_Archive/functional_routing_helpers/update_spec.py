import json

p = 'objective_spec.json'
spec = json.load(open(p, encoding='utf-8'))
for t in spec['terms']:
    if t['name'] == 'torque_capacity_deficit':
        t['definition'] = (
            'sum over pose grid of max(0, |tau_target| - proj), where '
            'proj = tau_primary * sign(tau_target): the SIGNED '
            'meet-or-beat deficit. A wrong-sign torque projects negative '
            'and costs |tau_target| + |tau_robot| - strictly more than '
            'producing nothing (Ben 2026-11-04: opposite sign from the '
            'human target will not do).')
        t['sign_convention'] = (
            'same-axis signed convention; wrong-sign torque is '
            'penalized, never credited toward the meet')
spec['status_note'] = spec.get('status_note', '') + (
    ' | 2026-11-04 signed-deficit correction applied after the figure '
    'review caught opposite-sign robot curves.')
json.dump(spec, open(p, 'w', encoding='utf-8'), indent=2)
print('spec updated:', spec['status'])
