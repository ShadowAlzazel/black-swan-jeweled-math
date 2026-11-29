"""Embed compact, display-rounded recorded assays into the standalone lab."""
from __future__ import annotations
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
WEB = HERE.parents[1] / 'web/09_spectral_crystal_lab.html'
METHODS = {'latitude_longitude': 'regular', 'fibonacci': 'fibonacci',
           'random': 'random', 'adaptive_observed': 'adaptive'}


def visual_payload():
    source = json.loads((HERE / 'crystal_results.json').read_text())
    cases = []
    for example in source['sphere_examples']:
        for row in example['cases']:
            cases.append(dict(degree=example['degree'], trial=example['trial'],
                axis=example['axis'], method=METHODS[row['method']], n=row['n'],
                points=[[round(x, 7) for x in point] for point in row['sample_points']],
                center=row['fitted_center'], radius=row['fitted_radius'],
                sample_sd=row['sample_sd'], holdout_sd=row['holdout_sd']))
    return dict(source='crystal_results.json: sphere_examples, trial 0',
                draw_coordinates_rounded_decimal_places=7,
                cases=cases)


def main():
    data = json.dumps(visual_payload(), separators=(',', ':'))
    content, count = re.subn(r'const DATA = .*?;\nconst \$=',
        lambda _: 'const DATA = ' + data + ';\nconst $=', WEB.read_text(),
        count=1, flags=re.S)
    assert count == 1
    WEB.write_text(content)
    print(json.dumps({'output': str(WEB), 'embedded_bytes': len(data),
                      'cases': len(visual_payload()['cases'])}))


if __name__ == '__main__':
    main()
