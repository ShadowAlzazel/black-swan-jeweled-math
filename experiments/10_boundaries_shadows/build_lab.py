"""Embed exact recorded cases, preserving large counts as decimal strings."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
WEB = HERE.parents[1] / 'web/10_boundaries_shadows_lab.html'


def visual_payload():
    bpath, spath = HERE / 'boundary_results.json', HERE / 'shadow_results.json'
    boundary = json.loads(bpath.read_text())['example']
    source = json.loads(spath.read_text())
    runs = {}
    for row in boundary['runs']:
        stopped = [t['step'] for t in row['trace'] if t.get('cap_reached')]
        trace = [dict(step=0, variable=None, frontier=[], states=1, partial_assignments='1')]
        trace += [dict(step=t['step'], variable=t['variable'], frontier=t['frontier'],
                       states=t['states'], partial_assignments=t['partial_assignments_decimal'])
                  for t in row['trace'] if not t.get('cap_reached')]
        runs[row['order_name']] = dict(order=row['order'], status=row['status'],
                                      count=row['count_decimal'], trace=trace,
                                      cap_step=stopped[0] if stopped else None)
    groups = []
    for census in source['censuses']:
        cells = []
        for cell in census['cells']:
            reason = cell.get('filter_reason')
            explanation = '' if reason is None else f"{reason['stage']}: {reason['reason']}"
            exact = cell.get('exact_realizability_reason') or {}
            if exact.get('kind') == 'forced_extra_orders':
                note = ('Every enumerated set of this size that vanishes on the required orders '
                        'also vanishes at the extra orders ' + str(exact['forced_orders']) + '.')
            elif exact.get('kind') == 'no_set_vanishes_on_shadow':
                note = 'No enumerated set of this size vanishes at all the required orders.'
            else:
                note = ''
            cells.append(dict(size=cell['size'], shadow_mask=cell['shadow_mask'],
                              orders=cell['orders'], status=cell['status'], reason=explanation,
                              realizations=cell['realizations'], representative_A=cell['representative_A'],
                              realizability_note=note))
        groups.append(dict(N=census['N'], orders=census['orders'], columns=1 << len(census['orders']),
                           enumerated=census['nonempty_subsets_enumerated'], realized=census['realized_pairs'],
                           cells=cells))
    return dict(
        sources={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (bpath, spath)},
        boundary=dict(id=boundary['id'], n=boundary['n'], points=boundary['points'],
                      edges=boundary['edges'], runs=runs,
                      description=f"One {boundary['width']} × {boundary['height']} strip formula, {boundary['n']} variables"),
        censuses=groups,
        scope='Capped partial tables are excluded; every displayed table is a completed exact prefix. Integer counts are decimal strings.')


def main():
    payload = visual_payload()
    text = json.dumps(payload, separators=(',', ':'))
    content, count = re.subn(r'const DATA = .*?;\nconst \$=',
                            lambda _: 'const DATA = ' + text + ';\nconst $=',
                            WEB.read_text(), count=1, flags=re.S)
    assert count == 1
    WEB.write_text(content)
    print(json.dumps(dict(output=str(WEB), embedded_bytes=len(text),
                          group_cells=sum(len(c['cells']) for c in payload['censuses']))))


if __name__ == '__main__':
    main()
