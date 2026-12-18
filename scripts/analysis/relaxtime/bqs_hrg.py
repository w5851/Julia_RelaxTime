"""Run with Thermal-FIST c506f065817fed38eb35746d31a43588833b6bdd/input/list/PDG2020/list.dat and output.csv."""
import csv
import hashlib
import sys
from pathlib import Path

import numpy as np
from scipy.special import kn
from scipy.optimize import root


def particles(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == 'a4b365357d6c8ef0dab096a94d02672a2c0d670f497efa1fae8f9a3e76cd5b1f'
    rows = []
    for line in path.read_text(encoding='utf8').splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        pid, _, _, m, g, stat, b, q, s, *_ = line.split()
        if not float(g) or not any(map(int, (b, q, s))):
            continue
        for sign in (1, -1):
            rows.append([sign*int(pid), 1000*float(m), float(g), int(stat),
                         sign*int(b), sign*int(q), sign*int(s)])
    return np.array(rows).T


def scan(data, writer):
    pid, m, g, stat, b, q, s = data
    assert len(set(pid)) == len(pid)
    idx = [np.flatnonzero(pid == i).item() for i in (211, -211, 321, -321)]
    for t in range(20, 221):
        j = np.arange(1, 65)[:, None]
        coef = (g*(m/t)**2/(2*np.pi**2) * (-stat)**(j-1) * kn(2, j*m/t)/j)
        for x in (0, 1, 2, 2.5, 3, 4):
            def densities(z, order):
                u = b*x + q*z[0] + s*z[1]
                return (coef[:order]*np.exp(j[:order]*u)).sum(axis=0)
            def solve(order):
                def residual(z):
                    n = densities(z, order)
                    return [((q-.4*b)@n)/(abs(q)@n), (s@n)/(abs(s)@n)]
                z = root(residual, [-.02*x, .2*x], tol=1e-11).x
                err = max(abs(np.array(residual(z))))
                assert err < 1e-10 and np.all(b*x+q*z[0]+s*z[1] < m/t)
                p, a, k, l = densities(z, order)[idx]
                return np.array([k/p, l/a]), z, err
            r, z, err = solve(64)
            change = max(abs(solve(32)[0]/r-1))
            assert change < 1e-8 and (x or abs(r[0]-r[1]) < 1e-12)
            writer.writerow([t,x,*(t*z),*r,err,change])


if __name__ == '__main__':
    with open(sys.argv[2], 'x', newline='') as out:
        writer = csv.writer(out)
        writer.writerow('T x Q S Rp Rm residual change'.split())
        scan(particles(Path(sys.argv[1])), writer)
