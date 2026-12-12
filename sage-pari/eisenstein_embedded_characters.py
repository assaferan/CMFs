"""
For each complex embedding of an Eisenstein newform E_{psi,phi}, with
a_n = sum_{m|n} psi(n/m) phi(m) m^(k-1), find the Dirichlet characters psi and
phi of that embedding, and write them, as the embedded_related_objects of
mf_newforms, to a file for update_from_file.

The newform's related_objects give the Galois orbits of psi and phi, which are
primitive, of moduli multiplying to the level N; an embedding with Conrey
character chi mod N has psi phi = chi.  So psi is determined by phi, and phi is
the member of its orbit for which psi(p) + phi(p) p^(k-1) matches the stored
a_p of the embedding at the first primes not dividing N (compared relatively:
in double precision a_p cannot determine psi(p) next to p^(k-1) for large k,
but it determines phi(p)).  psi is then found exactly from its values.

Only newforms whose embeddings are all in mf_hecke_cc are written; the others
have no embedded newform pages.

Usage, with the lmfdb repository on the python path (it reads the database
configured there)::

    PYTHONPATH=~/lmfdb sage -python eisenstein_embedded_characters.py OUTFILE [--table mf_newforms_eis]
"""
import argparse
import cmath
from collections import defaultdict
from math import gcd

try:  # psycodict uses psycopg (3) or psycopg2, depending on the version
    from psycopg.sql import SQL, Identifier
except ImportError:
    from psycopg2.sql import SQL, Identifier
from sage.all import pari, primes_first_n

from lmfdb import db

NPRIMES = 15
PRIMES = primes_first_n(NPRIMES)


def orbit_url(url):
    """'Character/Dirichlet/13/e' -> (13, 'e')"""
    q, o = url.split('/')[2:4]
    return int(q), o


class Characters:
    """Values of Conrey characters at small primes, as exponents x with value e(x)."""
    def __init__(self):
        self.groups = {}
        self.cache = {}

    def group(self, q):
        if q not in self.groups:
            self.groups[q] = pari(f'znstar({q},1)')
        return self.groups[q]

    def values(self, q, n):
        """{p: exponent in [0,1)} for the primes in PRIMES not dividing q"""
        if (q, n) not in self.cache:
            if q == 1:
                vals = {p: 0 for p in PRIMES}
            else:
                G = self.group(q)
                chi = pari.znconreychar(G, n)
                vals = {p: float(pari.chareval(G, chi, p)) for p in PRIMES if q % p}
            self.cache[q, n] = vals
        return self.cache[q, n]

    def orbit(self, q, first, order):
        """Conrey indices of the Galois orbit of chi_q(first, .)"""
        if q == 1:
            return [1]
        return sorted({pow(first, a, q) for a in range(1, order + 1) if gcd(a, order) == 1})


def e(x):
    return cmath.exp(2j * cmath.pi * x)


def same(x, y):
    d = (x - y) % 1
    return min(d, 1 - d) < 1e-9


def main(outfile, table):
    C = Characters()
    forms = list(db[table].search({'is_cuspidal': False}, ['label', 'level', 'weight', 'dim', 'related_objects', 'hecke_orbit_code']))
    orbits = sorted({'.'.join(map(str, orbit_url(u))) for f in forms for u in f['related_objects']})
    chars = {r['label']: r for r in db.char_dirichlet.search({'label': {'$in': orbits}}, ['label', 'modulus', 'first', 'order'])}
    # a_p / p^((k-1)/2) at the first primes, for every embedding of an Eisenstein newform
    cols = SQL(', ').join(SQL('an_normalized[{0}][1], an_normalized[{0}][2]').format(SQL(str(p))) for p in PRIMES)
    cur = db._execute(SQL("SELECT hecke_orbit_code, embedding_m, conrey_index, {0} FROM {1} WHERE label LIKE %s").format(
        cols, Identifier(table.replace('newforms', 'hecke_cc'))), ['%.E.%'])
    embeddings = defaultdict(list)
    for code, m, n, *vals in cur:
        embeddings[code].append({'embedding_m': m, 'conrey_index': n,
                                 'ap': {p: complex(vals[2 * i], vals[2 * i + 1]) for i, p in enumerate(PRIMES)}})
    written = skipped = 0
    with open(outfile, 'w') as out:
        out.write('label|embedded_related_objects\ntext|text[]\n\n')
        for f in forms:
            N, k = f['level'], f['weight']
            rows = sorted(embeddings[f['hecke_orbit_code']], key=lambda r: r['embedding_m'])
            if len(rows) != f['dim']:
                skipped += 1
                continue
            (qpsi, opsi), (qphi, ophi) = map(orbit_url, f['related_objects'])
            cpsi, cphi = chars[f'{qpsi}.{opsi}'], chars[f'{qphi}.{ophi}']
            psis = C.orbit(qpsi, cpsi['first'], cpsi['order'])
            phis = C.orbit(qphi, cphi['first'], cphi['order'])
            ps = [p for p in PRIMES if N % p]
            pairs = []
            for r in rows:
                chi = C.values(N, r['conrey_index'])
                ap = {p: r['ap'][p] * p ** ((k - 1) / 2) for p in ps}
                found = []
                for nphi in phis:
                    vphi = C.values(qphi, nphi)
                    # psi(p) = chi(p) / phi(p)
                    xpsi = {p: (chi[p] - vphi[p]) % 1 for p in ps}
                    pred = {p: e(xpsi[p]) + e(vphi[p]) * p ** (k - 1) for p in ps}
                    if all(abs(pred[p] - ap[p]) <= 1e-8 * max(1, abs(ap[p])) for p in ps):
                        npsi = [n for n in psis if all(same(C.values(qpsi, n)[p], xpsi[p]) for p in ps)]
                        if len(npsi) == 1:
                            found.append((npsi[0], nphi))
                if len(found) != 1:
                    raise ValueError(f"{f['label']} embedding {r['embedding_m']}: {len(found)} matching character pairs")
                npsi, nphi = found[0]
                pairs.append([f'Character/Dirichlet/{qpsi}/{npsi}', f'Character/Dirichlet/{qphi}/{nphi}'])
            out.write('%s|{%s}\n' % (f['label'], ','.join('{%s}' % ','.join(p) for p in pairs)))
            written += 1
            if written % 1000 == 0:
                print(written, 'written', flush=True)
    print(f'{written} newforms written, {skipped} without all embeddings skipped')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('outfile')
    parser.add_argument('--table', default='mf_newforms_eis')
    args = parser.parse_args()
    main(args.outfile, args.table)
