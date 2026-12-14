"""Optional settings for the biarticular pattern-formation layers of BiW2Lvar+.

Inactive unless a trial configuration carries "biartic". Without it the built network and every
conductance are what they were.

Deng, Hunt, Chiel and Quinn (Living Machines 2023, Fig. 1B and 1E) place one integration cell per
biarticular muscle between the joint pattern-formation layers and the motoneurons: the cell for a
hip-and-knee muscle combines the hip signal and the knee signal of the muscle's two actions. The
hamstrings (hip extension with knee flexion), rectus femoris (hip flexion with knee extension) and
gastrocnemius (knee flexion with ankle extension) are built that way already. With "design": "deng",
sartorius, gracilis and tensor fascia lata get one integration cell each as well, in place of their
two-cell pairs.

A trial configuration may carry:
    "biartic": {
        "design": "deng",
        "balance": {"HAM": {"PF_HIP-E": 2.65, "PF_KNEE-F": 1.0}},   relative input weights; the group's
                                                                       total input conductance is kept
        "scale": {"HAM": 1.5},                                     multiplier on a group's total input conductance
        "outputs": {"bifemlh": 1.4},                               multiplier on the drive from the cell to a muscle,
                                                                     by muscle or by group
        "outputs_absolute": {"sar": 0.0584},                       that drive in microsiemens
        "reciprocal": 0.0}                                         multiplier on the hamstrings-to-rectus inhibition
Left and right always receive the same numbers. physical_eval.py applies the settings after the fitted
profiles, so they act on the conductances the trial would otherwise run with.
"""
import re

# Fig. 1E applied to the human biarticular groups without a counterpart in the paper.
DENG_ALL = {
    'SAR': (('PF_HIP-F_{side}', .5), ('PF_KNEE-F_{side}', .5)),
    'GRAC': (('PF_KNEE-F_{side}', .5), ('PF_FUNC_HIP_X_P_{side}', .5)),
    'TFL': (('PF_HIP-F_{side}', 1. / 3.), ('PF_FUNC_HIP_X_N_{side}', 1. / 3.), ('PF_KNEE-E_{side}', 1. / 3.)),
}
PAPER = {  # groups built as single integration cells before this module
    'HAM': (('PF_HIP-E', .967), ('PF_KNEE-F', .365)),
    'RECT': (('PF_HIP-F', .236), ('PF_KNEE-E', .872)),
    'GAS': (('PF_KNEE-F', 1.), ('PF_FUNC_ANKLE_Z_P', .3)),
}
JOINT = ('PF_HIP-', 'PF_KNEE-', 'PF_FUNC_ANKLE_Z_', 'PF_FUNC_HIP_X_')
CELL = re.compile(r'^PF_(?:BI_JOINT_(?P<i>[A-Z]+)|FUNC_BI_(?P<p>[A-Z]+)_[PN])_(?P<side>[rl])$')
RELAY = re.compile(r'^PF_IN_BI_PAIR_([A-Z]+)_(r|l)$')


def build_options(options):
    """Builder options a "biartic" setting needs at build time (the cells to add)."""
    spec = (options or {}).get('biartic') or {}
    if spec.get('design') != 'deng':
        return {}
    return {'biartic_inputs': {**DENG_ALL, **(spec.get('cells') or {})}}


def index(net):
    """Biarticular cells of a built network: input edges, output edges and inhibition relays."""
    c, names = net.compiled, net.names
    fitted = {int(e) for e in net.bi_edges}   # conductances that come from net.bi_gain at every step
    inputs, outputs, relays = [], [], []
    for e, (pre, post) in enumerate(zip(c.pre, c.post)):
        a, b = names[pre], names[post]
        target, source = CELL.match(b), CELL.match(a)
        if target is not None and a.startswith(JOINT):
            inputs.append((e, target.group('i') or target.group('p'), target.group('side'), a.rsplit('_', 1)[0]))
        if source is not None and b.startswith('MN_'):
            outputs.append((e, source.group('i') or source.group('p'), b[3:-2], b[-2:]))
        if source is None and RELAY.match(a) and b.startswith('PF_BI_JOINT_'):
            relays.append(e)
    return inputs, outputs, relays, fitted


def prepare(net):
    """Called once at install. An integration cell added by a trial has no fitted drive, so its drive
    starts at the conductance it was built with."""
    if not (net.options.get('biartic') or {}):
        return
    added = set(net.options.get('biartic_inputs') or {}) - set(PAPER)
    if not added:
        return
    _, outputs, _, _ = index(net)
    for e, family, _, _ in outputs:
        if family in added and net.ff_gain[e] == 0.:
            net.ff_gain[e] = float(net.compiled.gmax[e])


def apply_settings(net, spec):
    """Applies a "biartic" setting to the conductances the network carries now. Returns what it set."""
    inputs, outputs, relays, fitted = index(net)
    c = net.compiled
    base = net.__dict__.setdefault('_biartic_base', {})
    for e, *_ in inputs:
        base.setdefault(('in', e), float(net.bi_gain[e]) if e in fitted else float(c.gmax[e]))
    for e, *_ in outputs:
        base.setdefault(('out', e), float(net.ff_gain[e]))   # one edge per leg
    for e in relays:
        base.setdefault(('relay', e), float(net.bi_gain[e]))

    def put_in(e, value):
        if e in fitted:
            net.bi_gain[e] = value
        else:
            c.gmax[e] = value

    unknown = (set(spec.get('balance') or {}) | set(spec.get('scale') or {})) - {family for _, family, _, _ in inputs}
    if unknown:
        raise ValueError('biartic: no biarticular cells for ' + ', '.join(sorted(unknown)))
    for key in list(spec.get('outputs') or {}) + list(spec.get('outputs_absolute') or {}):
        if key not in {muscle for _, _, muscle, _ in outputs} | {family for _, family, _, _ in outputs}:
            raise ValueError('biartic: outputs names an unknown muscle or group: ' + key)

    report = {}
    for family, weights in (spec.get('balance') or {}).items():
        for side in ('r', 'l'):
            rows = [r for r in inputs if r[1] == family and r[2] == side]
            if {r[3] for r in rows} != set(weights):
                raise ValueError('biartic: balance for %s must list %s' % (family, sorted({r[3] for r in rows})))
            total = sum(base[('in', e)] for e, *_ in rows) * float((spec.get('scale') or {}).get(family, 1.))
            share = sum(float(w) for w in weights.values())
            for e, _, _, key in rows:
                put_in(e, total * float(weights[key]) / share)
                report['%s_%s' % (family, key)] = round(total * float(weights[key]) / share, 6)
    for family, factor in (spec.get('scale') or {}).items():
        if family in (spec.get('balance') or {}):
            continue
        for side in ('r', 'l'):
            for e, f, s, key in inputs:
                if f == family and s == side:
                    put_in(e, base[('in', e)] * float(factor))
                    report['%s_%s' % (family, key)] = round(base[('in', e)] * float(factor), 6)
    mult, absolute = spec.get('outputs') or {}, spec.get('outputs_absolute') or {}
    groups = {}
    for e, family, muscle, side in outputs:
        groups.setdefault((family, muscle, side), []).append(e)
    for (family, muscle, side), edges in groups.items():
        if muscle in absolute:
            now = [base[('out', e)] for e in edges]
            weights = now if sum(now) > 0. else [1.] * len(edges)
            total = float(absolute[muscle])
            for e, w in zip(edges, weights):
                net.ff_gain[e] = total * w / sum(weights)
        else:
            factor = float(mult.get(muscle, mult.get(family, 1.)))
            for e in edges:
                net.ff_gain[e] = base[('out', e)] * factor
        if side == '_r':
            report['drive_' + muscle] = round(sum(float(net.ff_gain[e]) for e in edges), 6)
    for e in relays:
        net.bi_gain[e] = base[('relay', e)] * float(spec.get('reciprocal', 1.))
    return report


def describe(net):
    """One line per biarticular cell of the right leg: its inputs and the muscles it drives."""
    c, names = net.compiled, net.names
    lines = []
    for post, name in enumerate(names):
        if not name.endswith('_r') or not CELL.match(name):
            continue
        lines.append(name)
        for e, pre in enumerate(c.pre):
            if int(c.post[e]) == post and float(c.gmax[e]) > 0.:
                lines.append('    in : %s (%.4g uS)' % (names[int(pre)], c.gmax[e]))
        for e, target in enumerate(c.post):
            if int(c.pre[e]) == post and names[int(target)].startswith('MN_'):
                lines.append('    out: %s (%.4g uS)' % (names[int(target)], c.gmax[e]))
    return '\n'.join(lines)
