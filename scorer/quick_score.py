#!/usr/bin/env python3
"""Quick scorer for SN107 (Minos) score v2: no Docker, no hap.py, Python standard library only, about 0.5 s per VCF.

Counts like the official scorer: one count per record, two-allele calls are split the way hap.py does it, false SNPs count as snp_het,
and calls written differently from the truth are compared by the DNA they give (both copies, best subset of nearby records: the vcfeval idea).
A false call takes the size class of the truth variant written at the same place, and one truth variant cannot explain two calls.
Against 148 official results the average error is 0.003 points (first version: 0.033), the worst 0.044.
It is an approximation. It does not copy the official plausibility gates. Confirm final choices with the official scorer.

usage: quick_score.py ROUND_FOLDER [--ref reference.fa] calls.vcf.gz [more.vcf.gz ...]"""
import argparse, bisect, gzip, json, math

W = {'snp_hom': .02, 'snp_het': .18, 'indel_1bp': .40, 'indel_2_3bp': .16, 'indel_4_7bp': .10, 'indel_8bp': .14}


class Ref:
    def __init__(self, fa, chrom, start, end, pad=2000):
        name, length, off, lb, lw = None, 0, 0, 0, 0
        for l in open(fa + '.fai'):
            f = l.split('\t')
            if f[0] == chrom:
                length, off, lb, lw = int(f[1]), int(f[2]), int(f[3]), int(f[4])
        self.s = max(1, start - pad)
        e = min(length, end + pad)
        with open(fa, 'rb') as fh:
            b0 = off + (self.s - 1) // lb * lw + (self.s - 1) % lb
            b1 = off + (e - 1) // lb * lw + (e - 1) % lb + 1
            fh.seek(b0)
            self.seq = fh.read(b1 - b0).replace(b'\n', b'').upper().decode()

    def base(self, pos):
        return self.seq[pos - self.s]


def norm(pos, ref, alt, R):
    """trim and left-align one allele"""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if len(ref) != len(alt) and ref[0] == alt[0] and (len(ref) == 1 or len(alt) == 1):
        while pos > R.s + 1 and ref[-1] == alt[-1]:
            b = R.base(pos - 1)
            ref, alt, pos = b + ref[:-1], b + alt[:-1], pos - 1
    return pos, ref, alt


GAP = 50; MAXN = 7
def records(path, R, lo, hi, minq=None, calls=True):
    """[(key, class, qual)], key = sorted tuple of (hap alleles); allele = normalized (pos, ref, alt) or None"""
    out = []
    for l in gzip.open(path, 'rt'):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t'); pos = int(f[1])
        if f[6] not in ('.', 'PASS') or pos < lo or pos > hi: continue
        Q = float(f[5]) if f[5] != '.' else 1e9
        if minq is not None and Q < minq: continue
        A = f[4].split(','); gt = f[9].split(':')[0]
        for p1, r1, a1, g1 in (split(pos, f[3], A, gt) if calls and len(A) > 1 else ((pos, f[3], A, gt),)):
            r = rec(p1, r1, a1, g1, R, calls)
            if r: out.append(r + (Q,))
    return out
def split(pos, ref, alts, gt):
    """hap.py turns a two-allele call into two records when its alleles, cut from the left, start at different places or are SNP + indel"""
    g = [int(x) for x in gt.replace('|', '/').split('/') if x.isdigit()]
    if len(g) == 2 and g[0] != g[1] and g[0] and g[1] and '*' not in (alts[g[0] - 1], alts[g[1] - 1]):
        v = []
        for x in g:
            r, a, p = ref, alts[x - 1], pos
            while len(r) > 1 and len(a) > 1 and r[0] == a[0]: r, a, p = r[1:], a[1:], p + 1
            while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]: r, a = r[:-1], a[:-1]
            v.append((p, r, a))
        if v[0][0] != v[1][0] or (len(v[0][1]) == len(v[0][2])) != (len(v[1][1]) == len(v[1][2])): return [(p, r, [a], '0/1') for p, r, a in v]
    return [(pos, ref, alts, gt)]
def rec(pos, ref, alts, gt, R, call=False):
    g = [int(x) for x in gt.replace('|', '/').split('/') if x.isdigit()]
    if not any(g): return None
    if len(g) == 1: g *= 2
    al = [None if x == 0 or alts[x - 1] == '*' or alts[x - 1][0] == '<' else norm(pos, ref, alts[x - 1], R) for x in g]
    if al[0] is None and al[1] is None: return None
    a = alts[next(x for x in (g[::-1] if call else g) if x and alts[x - 1] != '*') - 1]      # official: first allele of hap.py's genotype, which reads 2/1 for a two-allele call
    d = abs(len(ref) - len(a)); c = 'indel_8bp' if d >= 8 else 'indel_4_7bp' if d >= 4 else 'indel_2_3bp' if d >= 2 else 'indel_1bp' if d else 'snp_hom' if g[0] == g[1] else 'snp_het'
    return tuple(sorted(al, key=lambda x: x or (0,))), c
def place(r):
    """(position, reference bases) the record is written with"""
    p = min(a[0] for a in r[0] if a); return p, max((a[1] for a in r[0] if a and a[0] == p), key=len)
def edit(a):
    """(start, end, new bases) of one allele, 1-based half-open, without the shared first base"""
    p, r, t = a
    if len(r) != len(t) and r[0] == t[0]: return p + 1, p + len(r), t[1:]
    return p, p + len(r), t
def options(recs, seq, s0):
    """{(copy 1, copy 2): (number of records used, bit mask)}: every subset and every phase"""
    st = [(0, 0, '', s0, '', s0)]                                     # used, mask, copy 1, its reference end, copy 2, its end
    def put(h, e, a):
        if a is None: return h, e
        s, t, b = edit(a)
        return None if s < e else (h + seq[e - s0:s - s0] + b, t)
    for i, k in enumerate(recs):
        new = list(st)
        for n, m, h1, e1, h2, e2 in st:
            for a, b in ((k[0], k[1]), (k[1], k[0])) if k[0] != k[1] else ((k[0], k[1]),):
                x = put(h1, e1, a); y = put(h2, e2, b)
                if x and y: new.append((n + 1, m | 1 << i, x[0], x[1], y[0], y[1]))
        st = new
    out = {}; end = s0 + len(seq)
    for n, m, h1, e1, h2, e2 in st:
        a = h1 + seq[e1 - s0:] if e1 <= end else None; b = h2 + seq[e2 - s0:] if e2 <= end else None
        if a is None or b is None: continue
        z = (a, b) if a <= b else (b, a); v = out.get(z)
        if v is None or n > v[0]: out[z] = (n, m)
    return out
def span(k):
    e = [edit(a) for a in k if a]; return min(x[0] for x in e), max(x[1] for x in e)
class Round:
    def __init__(self, folder, reference=None):
        """folder holds round.json ({"region": "chr6:1-100"}), truth.vcf.gz and mutations.vcf.gz; reference is an indexed FASTA"""
        self.dir = folder; self.chrom, se = json.load(open(folder + '/round.json'))['region'].split(':'); self.lo, self.hi = map(int, se.split('-'))
        self.R = Ref(reference or f'{folder}/../../reference/{self.chrom}/{self.chrom}.fa', self.chrom, self.lo, self.hi)
        self.targets = sum(1 for l in gzip.open(folder + '/mutations.vcf.gz', 'rt') if l[0] != '#')
        self.trec = sorted((r for r in records(self.dir + '/truth.vcf.gz', self.R, self.lo, self.hi, calls=False)), key=lambda r: span(r[0])); self.memo = {}; self.tpos = {place(r): r[1] for r in self.trec}
    def best(self, T, Q):
        """(mask of truth records, mask of query records) that give the same two DNA copies; as many records as possible"""
        key = (T, Q); v = self.memo.get(key)
        if v is None:
            sp = [span(k) for k in T + Q]; s0 = max(self.R.s, min(x[0] for x in sp) - 1); e0 = max(x[1] for x in sp) + 1; seq = self.R.seq[s0 - self.R.s:e0 - self.R.s]
            A = options(T, seq, s0); B = options(Q, seq, s0); v = (0, 0, 0)
            for z, (n, m) in A.items():
                o = B.get(z)
                if o and n and o[0] and n + o[0] > v[0]: v = (n + o[0], m, o[1])
            self.memo[key] = v = v[1:]
        return v
    def match(self, q):
        """(truth found [bool], call right [bool]) for the calls q = records(...)"""
        T = self.trec; tt = [False] * len(T); qq = [False] * len(q); idx = {}; pair = {}
        for i, r in enumerate(T): idx.setdefault(r[0], []).append(i)
        for j, r in enumerate(q):
            L = idx.get(r[0])
            if L: i = L.pop(); tt[i] = qq[j] = True; pair[i] = j
        ev = sorted([(span(r[0]), 0, i) for i, r in enumerate(T) if not tt[i]] + [(span(r[0]), 1, j) for j, r in enumerate(q) if not qq[j]])
        mt = sorted((span(T[i][0]), i) for i in range(len(T)) if tt[i]); ms = [x[0][0] for x in mt]; cl = []; end = -10**9
        for s, side, i in ev:
            if s[0] > end + GAP: cl.append([]); end = s[1]
            cl[-1].append((s, side, i)); end = max(end, s[1])
        for c in cl:
            a = [x[2] for x in c if x[1] == 0]; b = [x[2] for x in c if x[1] == 1]
            if not a or not b: continue
            for a1, b1 in self.parts(a, b, T, q):
                if not a1 or not b1: continue
                s = min([span(T[i][0])[0] for i in a1] + [span(q[j][0])[0] for j in b1]); e = max([span(T[i][0])[1] for i in a1] + [span(q[j][0])[1] for j in b1])
                near = [mt[x][1] for x in range(bisect.bisect_left(ms, s - 30), bisect.bisect_right(ms, e + 30))]      # right calls next to them take part too
                room = MAXN - max(len(a1), len(b1)); near = sorted(near, key=lambda i: max(0, s - span(T[i][0])[1], span(T[i][0])[0] - e))[:max(0, room)]
                TT = sorted([(span(T[i][0]), T[i][0], i, 1) for i in a1] + [(span(T[i][0]), T[i][0], i, 0) for i in near], key=lambda x: (x[0], x[1][1])); QQ = sorted([(span(q[j][0]), q[j][0], j, 1) for j in b1] + [(span(T[i][0]), T[i][0], i, 0) for i in near], key=lambda x: (x[0], x[1][1]))
                mT, mQ = self.best(tuple(x[1] for x in TT), tuple(x[1] for x in QQ)); gain = bin(mT).count('1') + bin(mQ).count('1') - 2 * len(near)
                if gain <= 0: continue
                for n, x in enumerate(TT):
                    if x[3] and mT >> n & 1: tt[x[2]] = True
                for n, x in enumerate(QQ):
                    if x[3] and mQ >> n & 1: qq[x[2]] = True
                ut = {x[2] for n, x in enumerate(TT) if not x[3] and mT >> n & 1}; uq = {x[2] for n, x in enumerate(QQ) if not x[3] and mQ >> n & 1}
                for i in ut - uq: qq[pair[i]] = False      # its truth variant is explained by other calls: the call itself is extra
                for i in uq - ut: tt[i] = False
        return tt, qq
    def parts(self, a, b, T, q):
        """split a crowded group at its widest gaps until each side has at most MAXN records"""
        if max(len(a), len(b)) <= MAXN: return [(a, b)]
        p = sorted([(span(T[i][0]), 0, i) for i in a] + [(span(q[j][0]), 1, j) for j in b]); g = max(range(1, len(p)), key=lambda n: (p[n][0][0] - p[n - 1][0][1], -abs(n - len(p) // 2)))
        f = lambda P: ([x[2] for x in P if x[1] == 0], [x[2] for x in P if x[1] == 1]); return self.parts(*f(p[:g]), T, q) + self.parts(*f(p[g:]), T, q)
    def count(self, q):
        tt, qq = self.match(q); cc = {k: {'tp': 0, 'fn': 0, 'fp': 0} for k in W}
        for r, ok in zip(self.trec, tt): cc[r[1]]['tp' if ok else 'fn'] += 1
        for r, ok in zip(q, qq):
            if not ok: cc[self.fpclass(r)]['fp'] += 1
        return cc
    def fpclass(self, r):
        """official size class of a false call: that of the truth variant at the same place with the same reference bases, if there is one"""
        t = self.tpos.get(place(r)); return t if t else 'snp_het' if r[1] == 'snp_hom' else r[1]
    def points(self, cc):
        acc = tw = 0.0
        for c, w in W.items():
            tp, fn, fp = cc[c]['tp'], cc[c]['fn'], cc[c]['fp']
            if tp + fn <= 0: tw += w if fp > 0 else 0; continue
            acc += w * 2 * tp / (2 * tp + fp + fn); tw += w
        fps = sum(v['fp'] for v in cc.values()); core = acc / tw; germ = math.exp(-fps / self.targets / 8)
        return {'score': 100 * (.7 * core + .3 * germ), 'core': 70 * core, 'germ': 30 * germ, 'fp': fps, 'tp': sum(v['tp'] for v in cc.values()), 'cc': cc}
    def load(self, vcf, minq=None): return records(vcf, self.R, self.lo, self.hi, minq)
    def score(self, vcf, minq=None): return self.points(self.count(self.load(vcf, minq)))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('round'); p.add_argument('vcf', nargs='+'); p.add_argument('--ref'); p.add_argument('--min-qual', type=float)
    a = p.parse_args(); rd = Round(a.round.rstrip('/'), a.ref)
    for v in a.vcf:
        s = rd.score(v, a.min_qual); print(f"{s['score']:.3f}  core {s['core']:.3f}  germline {s['germ']:.3f}  false {s['fp']}  true {s['tp']}  {v}")
