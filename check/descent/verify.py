"""Check curve identity, lower bound and upper bound with Jain's independent checker."""
from pathlib import Path
import sys, json, subprocess, os, gzip

def verify(k, cores):
    d = json.loads(Path(f'../{k}.json').read_text())
    w = Path(f'icarm{k}.witness.json.gz')
    with gzip.open(w, 'rt') as f:
        data = json.load(f)
    if data['rank_lower_bound']['points'] != d['points'] or data['curve']['ainvs'] != d['ainvs']:
        raise ValueError('Witness points or coefficients differ from ICARM')
    del data
    # Jain's rankbound (GPL-2.0-or-later) is not included here. Install it at commit
    # 7783c50625594480a52da54528a619d6bb09b4a7, or set RANKBOUND_DIR to a checkout of that commit.
    env = dict(os.environ)
    if os.environ.get('RANKBOUND_DIR'):
        env['PYTHONPATH'] = os.environ['RANKBOUND_DIR']
    p = subprocess.run([sys.executable, '-m', 'rankbound', 'check', '--json', '--curve', ','.join(d['ainvs']),
                        '--cores', str(cores), str(w)], env=env, stdout=subprocess.PIPE, text=True)
    print(p.stdout, end='')
    p.check_returncode()
    v = json.loads(p.stdout)
    if v['verdict'] != 'accepted' or not v['r_proved'] or v['rank_upper_bound'] != 32 or v['rank_lower_bound'] != 32:
        raise ValueError('No verified equality')
if __name__ == '__main__':
    verify(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv)>2 else 2)
