"""Negative controls: damaged certificates must be rejected by both checkers.  usage: controls.py"""
import copy, json, os, subprocess, sys, tempfile
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__))
base = json.load(open(os.path.join(here, '..', 'certs', 'n8.json')))


def first(node, key):
    """first node (depth first) that is a kernel leaf (key 'Z') or a split (key 'm')"""
    if isinstance(node, str):
        return None
    if key in node:
        return node
    if 'm' in node:
        return first(node['L'], key) or first(node['R'], key)


def variant(name):
    c = copy.deepcopy(base)
    if name == 'one kernel entry changed':
        z = first(c['tree'], 'Z')
        z['Z'][0][2] += 2 ** 24
    elif name == 'one bound c_k lowered by 1 per cent':
        z = first(c['tree'], 'Z')
        k = max(range(len(z['c'])), key=lambda i: z['c'][i])
        z['c'][k] = z['c'][k] * 99 // 100
    elif name == 'U below the optimum':
        c['U'] = str(Fr(c['U']) - Fr(1, 10 ** 5))
    elif name == 'U too large':
        c['U'] = str(Fr(c['U']) * Fr(102, 100))
    elif name == 'region N enlarged':
        c['r'][0] = str(Fr(c['r'][0]) + Fr(1, 16))
    elif name == 'kernel leaf replaced by N':
        def rep(node):
            for s in ('L', 'R'):
                if isinstance(node[s], dict) and 'Z' in node[s]:
                    node[s] = 'N'
                    return True
                if isinstance(node[s], dict) and rep(node[s]):
                    return True
            return False
        rep(c['tree'])
    elif name == 'kernel leaf replaced by empty':
        def rep(node):
            for s in ('L', 'R'):
                if isinstance(node[s], dict) and 'Z' in node[s]:
                    node[s] = 'E'
                    return True
                if isinstance(node[s], dict) and rep(node[s]):
                    return True
            return False
        rep(c['tree'])
    return c


bad = 0
names = ['unchanged', 'one kernel entry changed', 'one bound c_k lowered by 1 per cent', 'U below the optimum', 'U too large',
         'region N enlarged', 'kernel leaf replaced by N', 'kernel leaf replaced by empty']
with tempfile.TemporaryDirectory() as tmp:
    for name in names:
        p = os.path.join(tmp, 'c.json')
        json.dump(variant(name), open(p, 'w'))
        res = []
        for prog in ('verify.py', os.path.join('..', 'independent', 'check2.py')):
            r = subprocess.run([sys.executable, os.path.join(here, prog), '8', p], capture_output=True, text=True)
            res.append((r.returncode, (r.stdout.strip().split('\n') or [''])[0][:70]))
            if 'Traceback' in r.stderr:
                res[-1] = (r.returncode, 'CRASH')
                bad += 1
        want = 0 if name == 'unchanged' else 1
        ok = all((a != 0) == bool(want) for a, _ in res)
        bad += not ok
        print(('ok  ' if ok else 'BAD ') + name + ': ' + ' | '.join(b for _, b in res))
sys.exit(1 if bad else 0)
