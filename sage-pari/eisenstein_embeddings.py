r"""
Complex embeddings of the Eisenstein newforms that have none in mf_hecke_cc,
which are those of dimension > 20 (the exact data stops at degree 20, but the
cusp forms have embeddings in every degree).

An embedding of E_{psi,phi} is given by a pair of Dirichlet characters, and

    a_n = sum_{d | n} psi(n/d) phi(d) d^(k-1),

so the rows are computed exactly from the characters, in the layout that
magma/mfpgdata.m (FormatHeckeCCData, Eisenstein := true) writes for embedded
eigenvalue data without a defining polynomial:

- an_normalized = a_n / n^((k-1)/2) for n <= 1000, as [re, im] pairs;
- angles: for each prime p <= 1000, theta_p = Arg(alpha_p)/(2 pi) in (-1/2, 1/2]
  with alpha_p = phi(p) p^((k-1)/2), or null for p | N;
- embeddings grouped by Conrey index, in increasing order, and within a Conrey
  index ordered lexicographically by (Re a_n, Im a_n), n = 1, 2, ...;
- embedding_root_real/imag null, since there is no defining polynomial;
- the dual embedding is the complex conjugate, (psi^-1, phi^-1).

It also writes embedded_related_objects for mf_newforms, the pair of
characters of each embedding, in embedding_m order.

The pairs of characters are those the newform pages use
(lmfdb.classical_modular_forms.eisenstein_twists.character_pairs), and the
script checks that they reproduce the stored traces.

Usage, with the lmfdb repository on the python path (it reads the database
configured there)::

    sage -python eisenstein_embeddings.py generate OUTDIR
    sage -python eisenstein_embeddings.py validate [--limit L]

generate writes OUTDIR/hecke_cc.txt (new rows of mf_hecke_cc, for copy_from)
and OUTDIR/embedded_related_objects.txt (for update_from_file on mf_newforms).
validate recomputes the stored rows of Eisenstein newforms of dimension <= 20
and compares them.
"""
import argparse
import os
import sys
from fractions import Fraction
from math import gcd

import numpy as np
from sage.all import pari, prime_range

from lmfdb import db
from lmfdb.classical_modular_forms.eisenstein_twists import (
    NEWFORM_COLUMNS, character_pairs, induce, order)

TABLE_NF = 'mf_newforms_eis'
TABLE_CC = 'mf_hecke_cc_eis'
COEFFS = 1000
PRIMES = list(prime_range(COEFFS + 1))
CC_COLUMNS = [
    ('label', 'text'),
    ('an_normalized', 'double precision[]'),
    ('angles', 'double precision[]'),
    ('char_orbit_index', 'smallint'),
    ('conrey_index', 'integer'),
    ('dual_conrey_index', 'integer'),
    ('dual_embedding_index', 'integer'),
    ('dual_embedding_m', 'integer'),
    ('embedding_index', 'integer'),
    ('embedding_m', 'integer'),
    ('embedding_root_imag', 'double precision'),
    ('embedding_root_real', 'double precision'),
    ('hecke_orbit', 'integer'),
    ('hecke_orbit_code', 'bigint'),
    ('level', 'integer'),
    ('weight', 'smallint'),
]

# the pairs (n, d) with d | n <= COEFFS, sorted by n
_N, _D = zip(*[(n, d) for n in range(1, COEFFS + 1) for d in range(1, n + 1) if n % d == 0])
_N, _D = np.array(_N), np.array(_D)
_E = _N // _D
_START = np.searchsorted(_N, np.arange(1, COEFFS + 1))

_tables = {}


def exponents(q, n):
    """
    (o, x): chi_q(n, m) = e(x[m]/o) for gcd(m, q) = 1, and x[m] = -1 otherwise.
    """
    if (q, n) not in _tables:
        if q == 1:
            _tables[q, n] = (1, np.zeros(1, dtype=np.int64))
        else:
            o = order(q, n)
            x = pari('my(G = znstar(%d,1), c = znconreychar(G, %d)); vector(%d, m, if(gcd(m-1, %d) == 1, chareval(G, c, m-1, %d), -1))'
                     % (q, n, q, q, o))
            _tables[q, n] = (o, np.array([int(a) for a in x], dtype=np.int64))
    return _tables[q, n]


def embeddings(f, pairs):
    r"""
    The embeddings of the newform ``f``, as dictionaries, in embedding_m order.
    """
    N, k = f['level'], f['weight']
    (q1, n1), (q2, n2) = min(pairs)
    o1, x1 = exponents(q1, n1)
    o2, x2 = exponents(q2, n2)
    M = o1 * o2 // gcd(o1, o2)
    A = np.array([a for a in range(1, M + 1) if gcd(a, M) == 1], dtype=np.int64)
    conj = {((q1, pow(n1, int(a), q1) if q1 > 1 else 1), (q2, pow(n2, int(a), q2) if q2 > 1 else 1)): int(a) for a in A}
    assert set(conj) == set(pairs) and len(A) == f['dim'], f['label']
    c0 = induce(q1, n1, N) * induce(q2, n2, N) % N if N > 1 else 1

    # a_n / n^((k-1)/2) = sum_{d | n} psi(n/d) phi(d) (d / (n/d))^((k-1)/2)
    xe, xd = x1[_E % q1], x2[_D % q2]
    ok = (xe >= 0) & (xd >= 0)
    phase = (np.outer(A, np.where(ok, xe, 0)) * (M // o1) + np.outer(A, np.where(ok, xd, 0)) * (M // o2)) % M
    terms = np.exp(2j * np.pi * phase / M) * (np.where(ok, (_D / _E) ** ((k - 1) / 2), 0.0))
    an = np.add.reduceat(terms, _START, axis=1)
    scale = np.arange(1, COEFFS + 1) ** ((k - 1) / 2)  # a_n / n^(k-1) = an / scale, bounded by d(n)

    res = []
    for i, a in enumerate(A):
        a = int(a)
        psi = (q1, pow(n1, a, q1) if q1 > 1 else 1)
        phi = (q2, pow(n2, a, q2) if q2 > 1 else 1)
        c = pow(c0, a, N) if N > 1 else 1
        key = tuple(v for z in an[i] / scale for v in (round(z.real, 9), round(z.imag, 9)))
        angles = []
        for p in PRIMES:
            if N % p == 0:
                angles.append(None)
            else:
                t = Fraction(a * int(x2[p % q2]), o2) % 1 if q2 > 1 else Fraction(0)
                angles.append(float(t - 1 if t > Fraction(1, 2) else t))
        res.append({'a': a, 'conrey_index': c, 'key': key, 'an': an[i], 'angles': angles, 'pair': (psi, phi)})
    L = sorted({e['conrey_index'] for e in res})
    rd = f['dim'] // len(L)
    res.sort(key=lambda e: (e['conrey_index'], e['key']))
    where = {}
    for m, e in enumerate(res):
        j = m - L.index(e['conrey_index']) * rd + 1
        assert 1 <= j <= rd
        e.update(embedding_index=j, embedding_m=m + 1)
        where[e['a'] % M] = e
    for e in res:
        d = where[(-e['a']) % M]
        e.update(dual_conrey_index=d['conrey_index'], dual_embedding_index=d['embedding_index'],
                 dual_embedding_m=d['embedding_m'])
        e['label'] = '%s.%s.%s' % (f['label'], e['conrey_index'], e['embedding_index'])
    return res


def check_traces(f, embs, nmax=100):
    """The embeddings must reproduce the stored traces a_1, ..., a_nmax."""
    k = f['weight']
    n = np.arange(1, nmax + 1)
    tr = sum(e['an'][:nmax] for e in embs) * n ** ((k - 1) / 2)
    stored = np.array([float(t) for t in f['traces'][:nmax]])
    # relative to dim * n^(k-1), the size of the terms: a small trace can come from cancellation
    err = np.max(np.abs(tr - stored) / (len(embs) * n ** (k - 1.0)))
    assert err < 1e-9, (f['label'], err)


def pg(v):
    if v is None:
        return r'\N'
    if isinstance(v, (list, tuple)):
        return '{' + ','.join('NULL' if x is None else (pg(x) if isinstance(x, (list, tuple)) else repr(x) if isinstance(x, float) else '"' + str(x) + '"') for x in v) + '}'
    return repr(v) if isinstance(v, float) else str(v)


def cc_row(f, e):
    an = [[float(z.real), float(z.imag)] for z in e['an']]
    d = dict(label=e['label'], an_normalized=an, angles=e['angles'], char_orbit_index=f['char_orbit_index'],
             conrey_index=e['conrey_index'], dual_conrey_index=e['dual_conrey_index'],
             dual_embedding_index=e['dual_embedding_index'], dual_embedding_m=e['dual_embedding_m'],
             embedding_index=e['embedding_index'], embedding_m=e['embedding_m'],
             embedding_root_imag=None, embedding_root_real=None, hecke_orbit=f['hecke_orbit'],
             hecke_orbit_code=f['hecke_orbit_code'], level=f['level'], weight=f['weight'])
    return '|'.join(pg(d[c]) for c, _ in CC_COLUMNS)


def forms(query):
    return list(db[TABLE_NF].search(dict(query, is_cuspidal=False), NEWFORM_COLUMNS + ['traces', 'char_degree'], sort=['level', 'weight', 'char_orbit_index', 'hecke_orbit']))


def generate(outdir):
    F = forms({'dim': {'$gt': 20}})
    assert not db[TABLE_CC].exists({'hecke_orbit_code': {'$in': [f['hecke_orbit_code'] for f in F]}})
    pairs = character_pairs(F)
    os.makedirs(outdir, exist_ok=True)
    ncc = 0
    with open(os.path.join(outdir, 'hecke_cc.txt'), 'w') as cc, open(os.path.join(outdir, 'embedded_related_objects.txt'), 'w') as er:
        cc.write('|'.join(c for c, _ in CC_COLUMNS) + '\n' + '|'.join(t for _, t in CC_COLUMNS) + '\n\n')
        er.write('label|embedded_related_objects\ntext|%s\n\n' % db[TABLE_NF].col_type['embedded_related_objects'])
        for i, f in enumerate(F):
            embs = embeddings(f, pairs[f['label']])
            check_traces(f, embs)
            for e in embs:
                cc.write(cc_row(f, e) + '\n')
            ncc += len(embs)
            er.write('%s|%s\n' % (f['label'], pg([['Character/Dirichlet/%s/%s' % c for c in e['pair']] for e in embs])))
            if i % 200 == 0:
                print('%d/%d newforms, %d embeddings (%s)' % (i, len(F), ncc, f['label']), flush=True)
    print('wrote %d embeddings of %d newforms' % (ncc, len(F)))


def validate(limit):
    """Compare with the stored rows of the newforms of dimension <= 20."""
    F = forms({'dim': {'$lte': 20}})
    if limit:
        F = F[::max(1, len(F) // limit)]
    pairs = character_pairs(F)
    stats = dict(forms=0, rows=0, an_err=0.0, angle_err=0.0, label_mismatch=0, order_differs=0, fields_mismatch=0, ero_mismatch=0)
    cols = ['label', 'an_normalized', 'angles', 'conrey_index', 'embedding_index', 'embedding_m',
            'dual_conrey_index', 'dual_embedding_index', 'dual_embedding_m']
    bad = []
    for f in F:
        if f['weight'] == 2 and pairs[f['label']] == {((1, 1), (1, 1))}:
            continue  # E_2(z) - q E_2(qz), not of the form E_{psi,phi}
        embs = embeddings(f, pairs[f['label']])
        check_traces(f, embs)
        stored = list(db[TABLE_CC].search({'hecke_orbit_code': f['hecke_orbit_code']}, cols, sort=['embedding_m']))
        assert len(stored) == len(embs), f['label']
        stats['forms'] += 1
        stats['rows'] += len(embs)
        scale = np.arange(1, COEFFS + 1) ** ((f['weight'] - 1) / 2)
        mine = {e['label']: e for e in embs}
        if [e['label'] for e in embs] != [s['label'] for s in stored]:
            stats['label_mismatch'] += 1
        # match each stored row with the computed embedding with the same coefficients
        for s in stored:
            z = np.array([complex(*x) for x in s['an_normalized'][:COEFFS]])
            cands = [e for e in embs if e['conrey_index'] == s['conrey_index']]
            errs = [np.max(np.abs(e['an'][:len(z)] - z) / scale[:len(z)]) for e in cands]
            e = cands[int(np.argmin(errs))]
            stats['an_err'] = max(stats['an_err'], min(errs))
            if e['label'] != s['label']:
                stats['order_differs'] += 1
            a1 = [x for x in s['angles']]
            a2 = e['angles'][:len(a1)]
            for x, y in zip(a1, a2):
                if (x is None) != (y is None):
                    stats['angle_err'] = float('inf')
                elif x is not None:
                    stats['angle_err'] = max(stats['angle_err'], min(abs(x - y), 1 - abs(x - y)))
            if e['label'] == s['label'] and any(e[c] != s[c] for c in cols[3:]):
                stats['fields_mismatch'] += 1
                bad.append((s['label'], {c: (e[c], s[c]) for c in cols[3:] if e[c] != s[c]}))
        if f.get('embedded_related_objects'):
            computed = [['Character/Dirichlet/%s/%s' % c for c in e['pair']] for e in embs]
            if computed != f['embedded_related_objects']:
                stats['ero_mismatch'] += 1
    print(stats)
    for b in bad[:10]:
        print(b)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='cmd', required=True)
    g = sub.add_parser('generate')
    g.add_argument('outdir')
    v = sub.add_parser('validate')
    v.add_argument('--limit', type=int, default=0)
    args = parser.parse_args()
    if args.cmd == 'generate':
        generate(args.outdir)
    else:
        validate(args.limit)
    sys.exit(0)
