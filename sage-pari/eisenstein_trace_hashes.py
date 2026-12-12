r"""
Trace hashes of Eisenstein newforms.

The trace hash of a newform orbit is `\sum_{2^{12} < p < 2^{13}} \mathrm{Tr}(a_p) c_p
\bmod 2^{61} - 1`, with the constants `c_p` of ``TraceHash`` in ``magma/hash.m``
(Sec. 4.3 of https://doi.org/10.1112/S146115701600019X).

For `E_{\psi,\varphi}` of weight `k` and level `N < 2^{12}`, every such `p` is prime
to `N`, and `a_p = \psi(p) + \varphi(p) p^{k-1}`, so
`\mathrm{Tr}(a_p) = \sum \psi(p) + p^{k-1} \sum \varphi(p)`, summing over the pairs
`(\psi, \varphi)` of the embeddings of the orbit. The pairs are Galois conjugate, so
`\sum \psi(p)` is `\dim / |[\psi]|` times the sum over the Galois orbit `[\psi]`
of `\psi`, which is the trace of the root of unity `\psi(p)` from `\Q(\zeta_o)`,
`o` the order of `\psi`: `\mu(o') \phi(o) / \phi(o')`, `o'` the order of `\psi(p)`.
The exception is `E_2(z) - qE_2(qz)`, with `a_p = 1 + p`.

The pairs of characters are those the newform pages use, from
lmfdb/classical_modular_forms/eisenstein_twists.py. Writes ``OUT/trace_hash.txt``
in the format of psycodict's ``update_from_file``, after checking the hash on
elliptic curves against the stored hashes of their newforms.

Usage, with the lmfdb repository on the python path::

    PYTHONPATH=~/lmfdb sage -python eisenstein_trace_hashes.py OUT
"""
import os
import re
import sys
from functools import lru_cache

from sage.all import pari, prime_range, EllipticCurve, euler_phi, moebius

from lmfdb import db
from lmfdb.classical_modular_forms.eisenstein_twists import NEWFORM_COLUMNS, character_pairs

MOD = 2**61 - 1
PRIMES = prime_range(2**12, 2**13)


def hash_constants():
    """The constants c_p of TraceHash, read from magma/hash.m."""
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'magma', 'hash.m')).read()
    body = src[src.index('c:=['):src.index('];')]
    c = [int(x) for x in re.findall(r'\d+', body[4:])]
    assert len(c) == len(PRIMES), (len(c), len(PRIMES))
    return c


C = hash_constants()


def trace_hash(ap):
    """ap: a function from the primes 2^12 < p < 2^13 to the integers."""
    return sum(ap(p) * c for p, c in zip(PRIMES, C)) % MOD


@lru_cache(maxsize=None)
def _znstar(q):
    return pari('znstar(%d,1)' % q)


@lru_cache(maxsize=None)
def _log(q, n):
    return pari.znconreylog(_znstar(q), n)


@lru_cache(maxsize=None)
def _order(q, n):
    return 1 if q == 1 else int(pari('znorder(Mod(%d,%d))' % (n, q)))


def orbit_trace(q, n, p):
    """The sum of the values at p, prime to q, of the Galois conjugates of the character q.n."""
    if q == 1:
        return 1
    o = _order(q, n)
    o1 = int(pari.chareval(_znstar(q), _log(q, n), p).denominator())  # the order of the value
    return moebius(o1) * euler_phi(o) // euler_phi(o1)


def char_trace(chars, p):
    """The sum of the values at p of the characters (q, n), Galois conjugates of the first."""
    q, n = chars[0]
    o = _order(q, n)
    assert len(chars) % euler_phi(o) == 0
    return len(chars) // euler_phi(o) * orbit_trace(q, n, p)


def eisenstein_trace_hash(f, pairs):
    k, N = f['weight'], f['level']
    assert N < 2**12
    if k == 2 and pairs == {((1, 1), (1, 1))}:
        return trace_hash(lambda p: 1 + p)
    psis = [a for a, b in pairs]
    phis = [b for a, b in pairs]
    return trace_hash(lambda p: char_trace(psis, p) + p**(k - 1) * char_trace(phis, p))


def check_elliptic_curves():
    """The hash agrees with the stored trace hashes of the newforms of some elliptic curves."""
    n = 0
    for label, ec in [('11.2.a.a', '11.a2'), ('37.2.a.a', '37.a1'), ('389.2.a.a', '389.a1'), ('5077.2.a.a', '5077.a1')]:
        stored = db.mf_newforms.lookup(label, 'trace_hash')
        if stored is None:
            continue
        E = EllipticCurve(db.ec_curvedata.lookup(ec, 'ainvs'))
        assert trace_hash(lambda p: int(E.ap(p))) == stored, label
        n += 1
    assert n >= 3
    print('TraceHash agrees on %d elliptic curves' % n)


def main(outdir):
    check_elliptic_curves()
    os.makedirs(outdir, exist_ok=True)
    rows = []
    for k in db.mf_newforms_eis.distinct('weight', {'is_cuspidal': False}):
        forms = list(db.mf_newforms_eis.search({'is_cuspidal': False, 'weight': k}, NEWFORM_COLUMNS))
        pairs = character_pairs(forms)
        for f in forms:
            assert sum(1 for _ in pairs[f['label']]) == f['dim'], f['label']
            rows.append((f['label'], eisenstein_trace_hash(f, pairs[f['label']])))
        print('weight', k, len(forms), 'newforms', flush=True)
    hashes = [h for _, h in rows]
    print(len(rows), 'newforms,', len(set(hashes)), 'distinct hashes')
    with open(os.path.join(outdir, 'trace_hash.txt'), 'w') as out:
        out.write('label|trace_hash\ntext|bigint\n\n')
        out.writelines('%s|%s\n' % r for r in rows)


if __name__ == '__main__':
    main(sys.argv[1])
