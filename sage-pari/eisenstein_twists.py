r"""
Twist data of Eisenstein newforms.

The Eisenstein newform `E_{\psi,\varphi}` of weight `k`, with `\psi, \varphi`
primitive and `a_n = \sum_{d \mid n} \psi(n/d) \varphi(d) d^{k-1}`, twisted by a
primitive character `\chi` is `E_{(\psi\chi)^*, (\varphi\chi)^*}`, where `^*`
denotes the primitive character inducing.  So the twist class of
`E_{\psi,\varphi}` is determined by the weight and the primitive character
`\lambda = (\psi \bar\varphi)^*`: its members are the `E_{\alpha,\beta}` with
`(\alpha\bar\beta)^* = \lambda`, twists of `E_{\psi,\varphi}` by `(\alpha \bar\psi)^*`.
The twist-minimal members are those of the smallest level, `\mathrm{cond}(\lambda)`.

The exception is weight 2 with `\lambda = 1`, which has no newform of level 1;
instead the quasimodular `E^{(q)} = E_2(z) - qE_2(qz)` of every prime level `q`
has `\psi = \varphi = 1`.  As `a_q(E^{(q)}) = 1` but `\sigma_1(q) = 1 + q`,
`E^{(q)}` is a twist of a newform of level `N` only if `q \mid N`.  So every
`E^{(q)}` is twist minimal, and the minimal twist of `E_{\alpha,\alpha}` is
`E^{(q)}` for the smallest prime `q \mid \mathrm{cond}(\alpha)`.

The twists themselves are not stored for Eisenstein newforms: the newform pages
compute them in the same way (lmfdb/classical_modular_forms/eisenstein_twists.py).
This script computes, from the characters of the newforms in the database
(``embedded_related_objects``, or for the newforms with no embeddings stored,
the Galois orbits in ``related_objects``), and writes in the format of
psycodict's ``update_from_file``:

- ``OUT/newforms.txt``: ``minimal_twist``, ``is_twist_minimal``, ``inner_twists``
  and ``inner_twist_count`` of mf_newforms;
- ``OUT/twists_nf.txt``: the twists in the format of mf_twists_nf, to compare
  with the pages.

It also compares the inner twists with the stored ones, and reports differences.

Usage, with the lmfdb repository on the python path::

    PYTHONPATH=~/lmfdb sage -python eisenstein_twists.py OUT
"""
import os
import sys
from collections import defaultdict, Counter
from math import gcd

from sage.all import pari, euler_phi, lcm, Integer, prime_divisors

from lmfdb import db


def label_key(label):
    """Sort key of a newform label N.k.E.c.a, as the LMFDB orders labels."""
    from sage.databases.cremona import class_to_int
    N, k, _, c, a = label.split('.')
    return (int(N), int(k), class_to_int(c), class_to_int(a))


class Characters():
    r"""
    Arithmetic of Dirichlet characters given by Conrey labels `(q, n)`.
    """
    def __init__(self):
        self._G = {}
        self._prim = {}
        self._orbit = {}

    def G(self, q):
        if q not in self._G:
            self._G[q] = pari('znstar(%d,1)' % q)
        return self._G[q]

    def log(self, q, n):
        return pari.znconreylog(self.G(q), n)

    def induce(self, q, n, Q):
        """The Conrey number mod Q of the character mod Q induced by chi_q(n, .)."""
        if q == Q:
            return n
        if q == 1:
            return 1
        return int(pari.znconreyexp(self.G(Q), pari.zncharinduce(self.G(q), self.log(q, n), self.G(Q))))

    def primitive(self, q, n):
        """The primitive character (c, m) inducing chi_q(n, .)."""
        key = (q, n)
        if key not in self._prim:
            if q == 1 or n % q == 1:
                self._prim[key] = (1, 1)
            else:
                f = pari('my(f = znconreyconductor(znstar(%d,1), %d, &p)); [if(type(f) == "t_VEC", f[1], f), p]' % (q, n))
                c = int(f[0])
                self._prim[key] = (c, 1 if c == 1 else int(pari.znconreyexp(self.G(c), f[1])))
        return self._prim[key]

    def product(self, a, b, conj_b=False):
        """The primitive character inducing a * b (or a * conj(b)), for Conrey labels a, b."""
        (q1, n1), (q2, n2) = a, b
        Q = lcm(q1, q2)
        m1, m2 = self.induce(q1, n1, Q), self.induce(q2, n2, Q)
        if conj_b:
            m2 = int(Integer(m2).inverse_mod(Q)) if Q > 1 else 1
        return self.primitive(Q, (m1 * m2) % Q if Q > 1 else 1)

    def order(self, q, n):
        return 1 if q == 1 else int(pari('znorder(Mod(%d,%d))' % (n, q)))

    def galois_orbit_min(self, q, n):
        """The smallest Conrey number in the Galois orbit of chi_q(n, .)."""
        key = (q, n)
        if key not in self._orbit:
            if q == 1:
                self._orbit[key] = 1
            else:
                o = self.order(q, n)
                self._orbit[key] = min(pow(n, a, q) for a in range(1, o + 1) if gcd(a, o) == 1)
        return self._orbit[key]

    def is_odd(self, q, n):
        return q > 1 and bool(pari.zncharisodd(self.G(q), self.log(q, n)))


def conrey_pair(urls):
    """['Character/Dirichlet/1/1', 'Character/Dirichlet/13/4'] -> ((1, 1), (13, 4))"""
    return tuple(tuple(int(x) for x in url.split('/')[2:4]) for url in urls)


def galois_conjugates(C, pair):
    r"""The Galois conjugates `(\psi^a, \varphi^a)` of a pair of characters."""
    (q1, n1), (q2, n2) = pair
    m = lcm(C.order(q1, n1), C.order(q2, n2))
    return {((q1, pow(n1, a, q1) if q1 > 1 else 1), (q2, pow(n2, a, q2) if q2 > 1 else 1))
            for a in range(1, m + 1) if gcd(a, m) == 1}


def main(outdir):
    C = Characters()
    os.makedirs(outdir, exist_ok=True)

    forms = {}
    for k in db.mf_newforms_eis.distinct('weight', {'is_cuspidal': False}):
        for f in db.mf_newforms_eis.search({'is_cuspidal': False, 'weight': k},
                                           ['label', 'level', 'weight', 'dim', 'char_orbit_index', 'char_orbit_label',
                                            'hecke_orbit', 'hecke_orbit_code', 'char_is_minimal', 'related_objects',
                                            'embedded_related_objects', 'inner_twists', 'inner_twist_count']):
            forms[f['label']] = f
    print(len(forms), 'Eisenstein newforms', flush=True)

    orbit_labels = set()
    for f in forms.values():
        orbit_labels.update('.'.join(url.split('/')[2:4]) for url in f['related_objects'])
        orbit_labels.add('%s.%s' % (f['level'], f['char_orbit_label']))
    chars = {r['label']: r for r in db.char_dirichlet.search({'label': {'$in': sorted(orbit_labels)}},
                                                            ['label', 'modulus', 'first', 'orbit'])}

    # the pairs of characters of each newform orbit
    groups = Counter((f['level'], f['weight'], f['char_orbit_label'], tuple(f['related_objects'])) for f in forms.values())
    pairs = {}
    for label, f in forms.items():
        ero = f.get('embedded_related_objects')
        if ero:
            pairs[label] = galois_conjugates(C, conrey_pair(ero[0]))
            assert pairs[label] == {conrey_pair(e) for e in ero}, label
        else:
            assert groups[(f['level'], f['weight'], f['char_orbit_label'], tuple(f['related_objects']))] == 1, label
            o1, o2 = ('.'.join(url.split('/')[2:4]) for url in f['related_objects'])
            q1, n1 = chars[o1]['modulus'], chars[o1]['first']
            q2 = chars[o2]['modulus']
            target = chars['%s.%s' % (f['level'], f['char_orbit_label'])]['first']
            N = f['level']
            for n2 in sorted({pow(chars[o2]['first'], a, q2) for a in range(1, q2 + 1) if gcd(a, q2) == 1} if q2 > 1 else {1}):
                m = C.induce(q1, n1, N) * C.induce(q2, n2, N) % N if N > 1 else 1
                if C.galois_orbit_min(N, m) == target:
                    break
            else:
                raise ValueError('no pair of characters for %s' % label)
            pairs[label] = galois_conjugates(C, ((q1, n1), (q2, n2)))
        assert len(pairs[label]) == f['dim'], (label, len(pairs[label]), f['dim'])
    print('pairs of characters found', flush=True)

    # twist classes: (weight, lambda) -> [(newform label, pair)]
    classes = defaultdict(list)
    lam = {}
    for label, ps in pairs.items():
        k = forms[label]['weight']
        for p in ps:
            lam[p, k] = C.product(p[0], p[1], conj_b=True)
            classes[k, lam[p, k]].append((label, p))
    print(len(classes), 'twist classes of embeddings', flush=True)

    # minimal twists, for the classes of newform orbits: (weight, Galois orbit of lambda)
    def orbit_class(label):
        p = min(pairs[label])
        c, m = lam[p, forms[label]['weight']]
        return (forms[label]['weight'], c, C.galois_orbit_min(c, m))
    orbit_classes = defaultdict(list)
    for label in forms:
        orbit_classes[orbit_class(label)].append(label)
    minimal_twist, twist_minimal = {}, {}
    def quasimodular(label):
        return forms[label]['weight'] == 2 and pairs[label] == {((1, 1), (1, 1))}
    for (k, c, _), members in orbit_classes.items():
        if k == 2 and c == 1:
            # each E^{(q)} is twist minimal, and the minimal twists of E_{alpha,alpha} are the E^{(q)} for q | N
            quasi = {forms[label]['level']: label for label in members if quasimodular(label)}
            for label in members:
                twist_minimal[label] = quasimodular(label)
                minimal_twist[label] = label if quasimodular(label) else quasi[min(prime_divisors(forms[label]['level']))]
            continue
        for label in members:
            twist_minimal[label] = forms[label]['level'] == c
        candidates = [label for label in members if twist_minimal[label] and forms[label]['char_is_minimal']]
        assert candidates, (k, c, members[:3])
        rep = min(candidates, key=label_key)
        for label in members:
            minimal_twist[label] = rep

    # twisting characters: their Galois orbits, as in char_dirichlet
    needed = set()
    twist_nf = defaultdict(Counter)    # source label -> Counter((target label, twisting (c, orbit min)))
    for label, ps in pairs.items():
        k = forms[label]['weight']
        p0 = min(ps)
        for target, p in classes[k, lam[p0, k]]:
            if quasimodular(target) and forms[label]['level'] % forms[target]['level']:
                continue   # E^{(q)} is a twist only of the newforms of level divisible by q
            chi = C.product(p[0], p0[0], conj_b=True)
            orb = (chi[0], C.galois_orbit_min(*chi))
            needed.add(orb)
            twist_nf[label][target, orb] += 1
    cd = {}
    for c in sorted({c for c, _ in needed}):
        for r in db.char_dirichlet.search({'modulus': c}, ['label', 'first', 'orbit', 'order', 'is_even']):
            cd[c, r['first']] = r
    print('twists of newform orbits computed', flush=True)

    # inner twists: compare with the stored ones
    inner = {}
    differences = []
    for label, counter in twist_nf.items():
        it = []
        for (target, orb), mult in counter.items():
            if target != label:
                continue
            r = cd[orb]
            it.append([1, mult, orb[0], r['orbit'], 1 if r['is_even'] else -1, r['order'], 1 if orb[0] == 1 else 0])
        it.sort(key=lambda t: (t[6] == 0, t[2], t[3]))
        inner[label] = it
        f = forms[label]
        stored = f.get('inner_twist_count')
        if stored is not None and stored != -1:
            if stored != sum(t[1] for t in it) or sorted(map(tuple, f['inner_twists'])) != sorted(map(tuple, it)):
                differences.append((label, f['inner_twists'], it))
    print(len(differences), 'newforms whose stored inner twists differ, such as', differences[:3], flush=True)

    with open(os.path.join(outdir, 'newforms.txt'), 'w') as out:
        out.write('label|minimal_twist|is_twist_minimal|inner_twists|inner_twist_count\ntext|text|boolean|integer[]|integer\n\n')
        for label in sorted(forms, key=label_key):
            it = inner[label]
            out.write('%s|%s|%s|{%s}|%s\n' % (label, minimal_twist[label], 't' if twist_minimal[label] else 'f',
                                              ','.join('{%s}' % ','.join(map(str, t)) for t in it), sum(t[1] for t in it)))

    nf_cols = ['multiplicity', 'parity', 'weight', 'source_char_orbit', 'target_char_orbit', 'twisting_char_orbit',
               'source_label', 'target_label', 'twisting_char_label', 'twist_class_label', 'source_is_minimal',
               'target_is_minimal', 'conductor', 'order', 'degree', 'source_hecke_orbit', 'target_hecke_orbit',
               'source_level', 'target_level', 'source_dim', 'target_dim', 'twist_class_level', 'self_twist_disc']
    nf_types = ['smallint', 'smallint', 'smallint', 'smallint', 'smallint', 'smallint', 'text', 'text', 'text', 'text',
                'boolean', 'boolean', 'integer', 'integer', 'integer', 'integer', 'integer', 'integer', 'integer',
                'integer', 'integer', 'integer', 'integer']
    nrows = 0
    with open(os.path.join(outdir, 'twists_nf.txt'), 'w') as out:
        out.write('|'.join(nf_cols) + '\n' + '|'.join(nf_types) + '\n\n')
        for label in sorted(forms, key=label_key):
            f = forms[label]
            for (target, orb), mult in sorted(twist_nf[label].items(), key=lambda x: (label_key(x[0][0]), x[0][1])):
                g, r = forms[target], cd[orb]
                rep = minimal_twist[label]
                row = [mult, 1 if r['is_even'] else -1, f['weight'], f['char_orbit_index'], g['char_orbit_index'], r['orbit'],
                       label, target, r['label'], rep, twist_minimal[label], twist_minimal[target],
                       orb[0], r['order'], euler_phi(r['order']), f['hecke_orbit'], g['hecke_orbit'],
                       f['level'], g['level'], f['dim'], g['dim'], forms[rep]['level'],
                       1 if (orb[0] == 1 and target == label) else 0]
                out.write('|'.join('t' if x is True else 'f' if x is False else str(x) for x in row) + '\n')
                nrows += 1
    print(nrows, 'rows of mf_twists_nf', flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
