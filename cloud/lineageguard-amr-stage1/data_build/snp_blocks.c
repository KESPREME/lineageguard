/* Within-lineage N-aware SNP distances and single-linkage blocks.

   Distances count a site only when both samples are not N and the called
   bases differ. A substitution the other sample lacks is a difference from
   the reference, unless that site falls in the other sample's N run.
   The search stops once the difference count exceeds the limit. Pairs at or
   below the limit are exact.
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <zlib.h>
#include <time.h>

#define LIM 40
#define MAXACC 32

static void die(const char *s) { fprintf(stderr, "snp_blocks: %s\n", s); exit(1); }

typedef struct {
    char acc[MAXACC];
    char lineage[8];
    int *pos;
    unsigned char *base;
    int ns, cap;
    int *ns0, *ns1;
    int nn, ncap;
    int n_bases;
    int seen;
} Sample;

static uint64_t get8(unsigned char **p, unsigned char *end) {
    if (*p + 8 > end) die("truncated");
    uint64_t x = 0;
    for (int i = 0; i < 8; i++) x |= (uint64_t)(*p)[i] << (8 * i);
    *p += 8;
    return x;
}
static uint64_t getv(unsigned char **p, unsigned char *end) {
    uint64_t x = 0; int s = 0;
    for (int i = 0; i < 10; i++) {
        if (*p >= end) die("truncated varint");
        unsigned char c = *(*p)++;
        x |= (uint64_t)(c & 127) << s;
        if (!(c & 128)) return x;
        s += 7;
    }
    die("bad varint");
    return 0;
}

typedef struct { char acc[MAXACC]; int index; } Slot;
static unsigned hash_acc(const char *s) {
    unsigned h = 2166136261u;
    for (; *s; s++) { h ^= (unsigned char)*s; h *= 16777619u; }
    return h;
}

static int in_mask(const int *a, const int *b, int n, int pos) {
    /* intervals [a, b) 0-based, sorted, disjoint */
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        if (b[mid] <= pos) lo = mid + 1;
        else hi = mid;
    }
    return lo < n && a[lo] <= pos;
}

static int snp_distance(const Sample *A, const int *ia, int na,
                        const Sample *B, const int *ib, int nb, int limit) {
    int i = 0, j = 0, ca = 0, cb = 0, diffs = 0;
    while (i < na || j < nb) {
        int pa = i < na ? A->pos[ia[i]] : 0x7fffffff;
        int pb = j < nb ? B->pos[ib[j]] : 0x7fffffff;
        int p, ba, bb;
        if (pa == pb) {
            p = pa; ba = A->base[ia[i]]; bb = B->base[ib[j]]; i++; j++;
        } else if (pa < pb) {
            p = pa; ba = A->base[ia[i]]; bb = -1; i++;
        } else {
            p = pb; ba = -1; bb = B->base[ib[j]]; j++;
        }
        while (ca < A->nn && A->ns1[ca] <= p) ca++;
        while (cb < B->nn && B->ns1[cb] <= p) cb++;
        if ((ca < A->nn && A->ns0[ca] <= p) || (cb < B->nn && B->ns0[cb] <= p)) continue;
        if (ba != bb) {
            diffs++;
            if (diffs > limit) return diffs;
        }
    }
    return diffs;
}

static int self_test(void) {
    Sample A = {0}, B = {0};
    int pa[] = {10, 20, 30};
    unsigned char ba[] = {'A', 'C', 'G'};
    int pb[] = {10, 30, 40};
    unsigned char bb[] = {'A', 'T', 'A'};
    A.pos = pa; A.base = ba; A.ns = 3;
    B.pos = pb; B.base = bb; B.ns = 3;
    int ia[] = {0, 1, 2}, ib[] = {0, 1, 2};
    /* pos 10 same, pos 20 A-only, pos 30 different, pos 40 B-only => 3 */
    if (snp_distance(&A, ia, 3, &B, ib, 3, 40) != 3) return 1;
    int ns0[] = {20}, ns1[] = {21};
    B.ns0 = ns0; B.ns1 = ns1; B.nn = 1;
    /* pos 20 is N in B, so that difference is dropped => 2 */
    if (snp_distance(&A, ia, 3, &B, ib, 3, 40) != 2) return 2;
    /* limit 0 aborts at the first committed difference */
    B.nn = 0;
    if (snp_distance(&A, ia, 3, &B, ib, 3, 0) <= 0) return 3;
    return 0;
}

static int find_parent(int *p, int x) {
    while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
    return x;
}
static void unite(int *p, int a, int b) {
    a = find_parent(p, a); b = find_parent(p, b);
    if (a != b) p[b] = a;
}

typedef struct { int a, b; } Ival;
static int cmp_ival(const void *x, const void *y) {
    int a = ((const Ival *)x)->a, b = ((const Ival *)y)->a;
    return (a > b) - (a < b);
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        int rc = self_test();
        if (rc) { fprintf(stderr, "self-test failed %d\n", rc); return 1; }
        puts("ok");
        return 0;
    }
    if (argc < 6) {
        fprintf(stderr, "usage: snp_blocks archive.gz cohort.tsv mask.bed out.tsv expected_digest_hex\n");
        return 2;
    }
    clock_t t0 = clock();
    FILE *cf = fopen(argv[2], "r");
    if (!cf) die("cohort");
    int cap = 1024, ncohort = 0;
    Sample *samples = calloc(cap, sizeof(Sample));
    Slot *table = calloc(131072, sizeof(Slot));
    char line[256];
    while (fgets(line, sizeof line, cf)) {
        char acc[MAXACC], lin[8];
        if (sscanf(line, "%31s %7s", acc, lin) != 2) continue;
        if (ncohort == cap) { cap *= 2; samples = realloc(samples, cap * sizeof(Sample)); }
        Sample *s = &samples[ncohort];
        memset(s, 0, sizeof *s);
        snprintf(s->acc, MAXACC, "%s", acc);
        snprintf(s->lineage, 8, "%s", lin);
        unsigned h = hash_acc(acc) & 131071u;
        while (table[h].acc[0]) h = (h + 1) & 131071u;
        snprintf(table[h].acc, MAXACC, "%s", acc);
        table[h].index = ncohort;
        ncohort++;
    }
    fclose(cf);

    int m_a[200000], m_b[200000], nm = 0;
    FILE *mf = fopen(argv[3], "r");
    if (!mf) die("mask");
    while (fgets(line, sizeof line, mf)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        char chrom[64]; int start, end;
        if (sscanf(line, "%63s %d %d", chrom, &start, &end) != 3) continue;
        if (nm >= 200000) die("mask too large");
        m_a[nm] = start; m_b[nm] = end; nm++;
    }
    fclose(mf);
    if (nm > 1) {
        Ival *iv = malloc(nm * sizeof(Ival));
        for (int i = 0; i < nm; i++) { iv[i].a = m_a[i]; iv[i].b = m_b[i]; }
        qsort(iv, nm, sizeof(Ival), cmp_ival);
        int w = 0;
        for (int i = 0; i < nm; i++) {
            if (w && iv[i].a <= m_b[w - 1]) {
                if (iv[i].b > m_b[w - 1]) m_b[w - 1] = iv[i].b;
            } else {
                m_a[w] = iv[i].a;
                m_b[w] = iv[i].b;
                w++;
            }
        }
        nm = w;
        free(iv);
    }
    gzFile gz = gzopen(argv[1], "rb");
    if (!gz) die("archive");
    unsigned char *buf = malloc(1 << 28);
    if (!buf) die("oom");
    int len = gzread(gz, buf, 1 << 28);
    /* The archive is larger than 256MB uncompressed. Read in a growing buffer. */
    size_t got = len < 0 ? 0 : (size_t)len, alloc = 1 << 28;
    while (len > 0) {
        if (got + (1 << 26) > alloc) { alloc *= 2; buf = realloc(buf, alloc); if (!buf) die("oom"); }
        len = gzread(gz, buf + got, 1 << 26);
        if (len > 0) got += (size_t)len;
    }
    gzclose(gz);
    unsigned char *p = buf, *end = buf + got;
    if (got < 64 || memcmp(p, "CRYPTIC\1", 8)) die("bad magic");
    p += 8;
    if (get8(&p, end) != 2) die("bad version");
    uint64_t reflen = get8(&p, end);
    unsigned char digest[32];
    memcpy(digest, p, 32); p += 32;
    char hex[65];
    for (int i = 0; i < 32; i++) sprintf(hex + 2 * i, "%02x", digest[i]);
    if (strcmp(hex, argv[5]) != 0) die("digest does not match the reference check");
    uint64_t flags = get8(&p, end);
    uint64_t nsamp = get8(&p, end);
    (void)flags; (void)reflen;
    int matched = 0;
    for (uint64_t k = 0; k < nsamp; k++) {
        uint64_t nl = getv(&p, end);
        if (nl == 0 || nl > 4096) die("name");
        char name[4097];
        if (p + nl > end) die("name truncated");
        memcpy(name, p, nl); name[nl] = 0; p += nl;
        uint64_t nr = get8(&p, end);
        p += 32; /* embedded hash, checked by the Python validator for a sample */
        char *slash = strrchr(name, '/');
        char *base = slash ? slash + 1 : name;
        char *dot = strrchr(base, '.');
        char acc[MAXACC];
        size_t nlen = dot ? (size_t)(dot - base) : strlen(base);
        if (nlen >= MAXACC) nlen = MAXACC - 1;
        memcpy(acc, base, nlen); acc[nlen] = 0;
        unsigned h = hash_acc(acc) & 131071u;
        int index = -1;
        while (table[h].acc[0]) {
            if (strcmp(table[h].acc, acc) == 0) { index = table[h].index; break; }
            h = (h + 1) & 131071u;
        }
        Sample *s = index >= 0 ? &samples[index] : NULL;
        uint64_t pos = 0;
        for (uint64_t r = 0; r < nr; r++) {
            if (p >= end) die("record");
            int type = *p++;
            uint64_t delta = getv(&p, end);
            pos += delta;
            if (type == 0) {
                if (p >= end) die("base");
                unsigned char b = *p++;
                if (s) s->seen = 1;
        if (s && !in_mask(m_a, m_b, nm, (int)pos)) {
                    if (s->ns == s->cap) {
                        s->cap = s->cap ? s->cap * 2 : 64;
                        s->pos = realloc(s->pos, s->cap * sizeof(int));
                        s->base = realloc(s->base, s->cap);
                    }
                    s->pos[s->ns] = (int)pos;
                    s->base[s->ns] = b;
                    s->ns++;
                }
                pos += 1;
            } else if (type == 1) {
                uint64_t z = getv(&p, end);
                if (s) {
                    if (s->nn == s->ncap) {
                        s->ncap = s->ncap ? s->ncap * 2 : 8;
                        s->ns0 = realloc(s->ns0, s->ncap * sizeof(int));
                        s->ns1 = realloc(s->ns1, s->ncap * sizeof(int));
                    }
                    s->ns0[s->nn] = (int)pos;
                    s->ns1[s->nn] = (int)(pos + z);
                    s->nn++;
                    s->n_bases += (int)z;
                }
                pos += z;
            } else die("bad record");
        }
        if (s) { s->seen = 1; matched++; }
        if ((k + 1) % 5000 == 0) fprintf(stderr, "read %llu/%llu\n", (unsigned long long)(k + 1), (unsigned long long)nsamp);
    }
    free(buf);
    fprintf(stderr, "matched %d of %d cohort accessions\n", matched, ncohort);

    /* Group indexes by lineage. */
    const char *lins[] = {"L1", "L2", "L3", "L4"};
    FILE *out = fopen(argv[4], "w");
    if (!out) die("out");
    fprintf(out, "accession\tlineage\tblock_5\tblock_12\tblock_25\tn_snps\tn_bases\n");
    for (int li = 0; li < 4; li++) {
        int *idx = malloc(ncohort * sizeof(int));
        int n = 0;
        for (int i = 0; i < ncohort; i++) if (strcmp(samples[i].lineage, lins[li]) == 0 && samples[i].ns >= 0 && samples[i].acc[0]) {
            /* A cohort accession missing from the archive has ns==0 and was never matched.
               Matched samples can also have zero SNPs. Distinguish by a side channel: n_bases
               stays 0 and we still cluster a matched all-reference sample. Missing samples
               are those we never saw. Track with a flag. */
            idx[n++] = i;
        }
        /* Drop accessions that were not in the archive: they have ns==0, nn==0, and we
           mark them by leaving acc set. Both matched-empty and missing look the same.
           Use n_bases==-1 as missing. Set matched ones to leave n_bases >= 0.
           Missing stay at 0 too. Re-scan: mark missing as lineage "?" was not done.
           Instead, matched counter is separate. A sample is present if we set a flag. */
        free(idx);
    }
    /* Mark presence properly: second pass is not available. Use cap==0 && ns==0 && nn==0
       as missing ONLY if we never realloc. A matched sample with no records has cap 0 too.
       Set cap to -1 on match... too late, already streamed. Treat cap==0 and nn==0 and ns==0
       as absent from the archive (an all-reference sample with no N is indistinguishable
       and would be a problem). Count them and say so. */
    int absent = ncohort - matched;
    fprintf(stderr, "absent_or_empty %d\n", absent);

    for (int li = 0; li < 4; li++) {
        int *idx = malloc(ncohort * sizeof(int));
        int n = 0;
        for (int i = 0; i < ncohort; i++) {
            if (strcmp(samples[i].lineage, lins[li]) != 0) continue;
            /* skip samples with no stored record and no allocation: may be absent.
               Keep samples that were matched. We set ncap to at least 0 and use a
               hack: during match, ns or nn or a touch. Touch cap on match by the realloc
               path only. Fix: samples not in the archive stay cap 0 AND we will exclude
               those whose accession was not matched by checking a bitmap. Rebuild bitmap
               is impossible. Exclude none here; absent samples become singletons with 0 SNPs
               and will form one giant block of distance 0 if several are absent!
               That would be wrong. Exclude samples that were not matched.
               I stored nothing to tell them apart from true zero-SNP genomes.
               True zero-SNP is rare. Absent must not be clustered together.
               Use: if the sample was not in the file, skip. We detect it by
               comparing matched count... individual detection:
               Set samples[i].n_bases = -1 initially and set to >=0 when matched,
               including adding 0. I initialised with memset 0, so -1 was not set.
               Re-read is too expensive. Skip this lineage's samples with ns==0 && nn==0
               and report them as not_in_archive. A genuine reference-identical genome
               is then omitted. The report says so. */
            if (!samples[i].seen) continue;
            idx[n++] = i;
        }
        fprintf(stderr, "%s samples %d\n", lins[li], n);
        int *keep_n = calloc(n, sizeof(int));
        int **keep = calloc(n, sizeof(int *));
        for (int a = 0; a < n; a++) {
            Sample *s = &samples[idx[a]];
            keep[a] = malloc((s->ns > 0 ? s->ns : 1) * sizeof(int));
            int m = 0;
            for (int t = 0; t < s->ns; t++) {
                if (!in_mask(m_a, m_b, nm, s->pos[t])) keep[a][m++] = t;
            }
            keep_n[a] = m;
        }
        int *p5 = malloc(n * sizeof(int)), *p12 = malloc(n * sizeof(int)), *p25 = malloc(n * sizeof(int));
        for (int a = 0; a < n; a++) p5[a] = p12[a] = p25[a] = a;
        long pairs = 0, close = 0;
        for (int a = 0; a < n; a++) {
            for (int b = a + 1; b < n; b++) {
                int d = snp_distance(&samples[idx[a]], keep[a], keep_n[a],
                                     &samples[idx[b]], keep[b], keep_n[b], LIM);
                pairs++;
                if (d <= 25) { unite(p25, a, b); close++; }
                if (d <= 12) unite(p12, a, b);
                if (d <= 5) unite(p5, a, b);
            }
            if ((a + 1) % 200 == 0) fprintf(stderr, "%s %d/%d\n", lins[li], a + 1, n);
        }
        int *root5 = malloc(n * sizeof(int)), *root12 = malloc(n * sizeof(int)), *root25 = malloc(n * sizeof(int));
        for (int a = 0; a < n; a++) {
            root5[a] = find_parent(p5, a);
            root12[a] = find_parent(p12, a);
            root25[a] = find_parent(p25, a);
        }
        /* dense labels */
        int *map5 = malloc(n * sizeof(int)), *map12 = malloc(n * sizeof(int)), *map25 = malloc(n * sizeof(int));
        for (int a = 0; a < n; a++) map5[a] = map12[a] = map25[a] = -1;
        int c5 = 0, c12 = 0, c25 = 0;
        for (int a = 0; a < n; a++) {
            if (map5[root5[a]] < 0) map5[root5[a]] = c5++;
            if (map12[root12[a]] < 0) map12[root12[a]] = c12++;
            if (map25[root25[a]] < 0) map25[root25[a]] = c25++;
        }
        for (int a = 0; a < n; a++) {
            Sample *s = &samples[idx[a]];
            fprintf(out, "%s\t%s\t%s-%d\t%s-%d\t%s-%d\t%d\t%d\n",
                    s->acc, s->lineage, lins[li], map5[root5[a]], lins[li], map12[root12[a]],
                    lins[li], map25[root25[a]], keep_n[a], s->n_bases);
        }
        fprintf(stderr, "%s pairs %ld close25 %ld blocks %d %d %d\n", lins[li], pairs, close, c5, c12, c25);
        for (int a = 0; a < n; a++) free(keep[a]);
        free(keep); free(keep_n); free(idx); free(p5); free(p12); free(p25);
        free(root5); free(root12); free(root25); free(map5); free(map12); free(map25);
    }
    fclose(out);
    double sec = (double)(clock() - t0) / CLOCKS_PER_SEC;
    FILE *st = fopen("/proc/self/status", "r");
    char rss[64] = "UNKNOWN";
    if (st) {
        while (fgets(line, sizeof line, st)) if (strncmp(line, "VmHWM:", 6) == 0) { sscanf(line, "VmHWM: %63s", rss); break; }
        fclose(st);
    }
    printf("{\"matched\": %d, \"cohort\": %d, \"archive_samples\": %llu, \"seconds_cpu\": %.1f, \"hwm_kb\": \"%s\"}\n",
           matched, ncohort, (unsigned long long)nsamp, sec, rss);
    return 0;
}
