"""HTTP regression check against a running Docker stack. No third-party packages.
Usage: python3 scripts/smoke_api.py [--base-url http://localhost:8090] [--save]
--save persists one control example with the user-provided reference PNGs.
"""
import argparse
import base64
import json
import time
from pathlib import Path
import urllib.error
import urllib.request

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument('--base-url', default='http://localhost:8090')
parser.add_argument('--save', action='store_true')
args = parser.parse_args()


def call(path, body=None, expected=200):
    payload = None if body is None else json.dumps(body).encode()
    req = urllib.request.Request(args.base_url + path, data=payload, headers={'Content-Type': 'application/json'})
    for attempt in range(6):
        try:
            response = urllib.request.urlopen(req, timeout=120)
        except urllib.error.HTTPError as error:
            response = error
        if response.status != 429 or expected == 429 or attempt == 5:
            break
        response.close()
        time.sleep(3.1)  # Respect nginx's 20 requests/minute limit.
    with response:
        assert response.status == expected, (path, response.status, response.read()[:500])
        data = response.read()
        return json.loads(data) if response.headers.get('Content-Type', '').startswith('application/json') else data


baseline = json.loads((root / 'reference/python-baseline.json').read_text())
p = dict(baseline['parameters'])
p['diskDiameter'] = p.pop('D')
p['diskInnerDiameter'] = p.pop('D0')
p['lr'] = p.pop('l')
request = {'parameters': p, 'settings': {'sigmaStart': 0, 'sigmaEnd': 50, 'sigmaStep': .05}}
assert call('/api/health')['status'] == 'ok'
result = call('/api/calculate', request)
for hit in result['intersections']:
    assert hit['refined']
    assert abs(hit['first']['a0'] - hit['x']) < 1e-8
    assert abs(hit['second']['a0'] - hit['x']) < 1e-8
    assert abs(hit['first']['omega'] - hit['y']) < 1e-8
    assert abs(hit['second']['omega'] - hit['y']) < 1e-8
    assert abs(hit['first']['sigma'] - hit['second']['sigma']) > .1
assert abs(result['mass'] - 46.875) < 1e-12
assert abs(result['inertia'] - 1.083984375) < 1e-12
scaled_parameters = {**p}
for key in ('lr', 'd', 'd0', 'h1', 'h0', 'l1', 'diskDiameter', 'diskInnerDiameter'):
    scaled_parameters[key] *= 4
scaled = call('/api/calculate', {**request, 'parameters': scaled_parameters})
assert scaled['mass'] == result['mass']
assert scaled['inertia'] == result['inertia']
assert scaled['curves'] == result['curves']
for unit, dimensional in zip(result['modes'], scaled['modes'], strict=True):
    assert unit['beta'] == dimensional['beta']
    assert unit['betaR'] == dimensional['betaR'] * 4
zero_thickness = call('/api/calculate', {'parameters': {**p, 'h0': 0, 'h1': 0}})
assert zero_thickness['mass'] == 0
assert len(zero_thickness['modes']) == 5
for h0, h1 in [(-.1, .3), (.4, .3), (0, 1), (0, 1.1)]:
    invalid = call('/api/calculate', {'parameters': {**p, 'h0': h0, 'h1': h1}}, expected=400)
    assert invalid['message'] == 'Нужно 0 ≤ h0 ≤ h1 < lr'
zero_disk = call('/api/calculate', {'parameters': {**p, 'diskDiameter': 0, 'diskInnerDiameter': 0}})
assert zero_disk['mass'] == 0
for inner, outer in [(-.1, .5), (.6, .5), (0, 1), (0, 1.1)]:
    disk_error = call('/api/calculate', {'parameters': {**p, 'diskInnerDiameter': inner, 'diskDiameter': outer}}, expected=400)
    assert disk_error['message'] == 'Нужно 0 ≤ D0 ≤ D < lr'
    shaft_error = call('/api/calculate', {'parameters': {**p, 'd0': inner, 'd': outer}}, expected=400)
    assert shaft_error['message'] == 'Нужно 0 ≤ d0 ≤ d < lr'
zero_section = call('/api/calculate', {'parameters': {**p, 'd0': .05, 'd': .05}}, expected=400)
assert 'нулевое сечение вала' in zero_section['message']
call('/api/calculate', {'parameters': {**p, 'l1': 1}}, expected=400)
call('/api/calculate', {}, expected=400)
call('/api/calculations/00000000-0000-0000-0000-000000000000', expected=404)
if args.save:
    images = [(root / 'src/Figure_1.png').read_bytes(), (root / 'src/Figure_2.png').read_bytes()]
    data_urls = ['data:image/png;base64,' + base64.b64encode(image).decode() for image in images]
    saved = call('/api/calculations', {
        'request': request, 'title': 'Контрольный расчёт',
        'comment': 'HTTP regression test with PNG fixtures for storage round-trip verification.',
        'eigenfunctionsPng': data_urls[0], 'regionsPng': data_urls[1]
    }, expected=201)
    fetched = call('/api/calculations/' + saved['id'])
    assert fetched['result'] == result
    for name, image in zip(['eigenfunctions', 'regions'], images):
        assert call('/api/calculations/' + saved['id'] + '/images/' + name) == image
    print('Saved example:', args.base_url + saved['path'])
print('PASS: HTTP calculation, dimensional scaling and error responses' + (', PostgreSQL/S3 round trip' if args.save else ''))
