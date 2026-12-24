/* Which bases of the given intervals are covered by a 31-base word that occurs once in the genome, on either strand?
 *
 *   unique_words genome.fa intervals.bed > covered.bed
 *
 * Build: cc -O3 -fopenmp -o unique_words unique_words.c. Needs about 5 GB plus the genome's size for 2^29 slots.
 */
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define K 31
#define MASK ((1ULL << (2 * K)) - 1)
#ifndef BITS
#define BITS 29
#endif
#define SLOTS (1ULL << BITS)

static uint64_t *keys;             /* canonical word + 1, 0 is empty */
static uint8_t *seen;              /* occurrences in the genome, more than 1 means repeated */
static uint8_t code[256];
typedef struct { char *name; uint8_t *base; int64_t n; } Contig;
static Contig contig[4096];
static int contigs;

static void die(const char *why) { fprintf(stderr, "unique_words: %s\n", why); exit(2); }

static uint64_t slot(uint64_t word) {              /* where the word is, or the empty slot where it would go */
    uint64_t i = (word * 0x9E3779B97F4A7C15ULL) >> (64 - BITS);
    while (keys[i] && keys[i] != word + 1) i = (i + 1) & (SLOTS - 1);
    return i;
}

typedef struct { uint64_t fwd, rev; int run; } Roll;

static int step(Roll *r, uint8_t c, uint64_t *word) {   /* 1 if a word without N ends at this base */
    if (c > 3) { r->run = 0; return 0; }
    r->fwd = (r->fwd << 2 | c) & MASK;
    r->rev = r->rev >> 2 | (uint64_t)(3 - c) << (2 * (K - 1));
    *word = r->fwd < r->rev ? r->fwd : r->rev;
    return ++r->run >= K;
}

static void load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) die("no genome");
    char *line = NULL;
    size_t room = 0;
    ssize_t n;
    int64_t size = 0;
    Contig *c = NULL;
    while ((n = getline(&line, &room, f)) > 0) {
        if (line[0] == '>') {
            if (contigs == 4096) die("too many contigs");
            c = &contig[contigs++];
            c->name = strdup(strtok(line + 1, " \t\n"));
            size = 0;
            continue;
        }
        if (!c) die("the genome does not start with a name");
        if (c->n + n > size) {
            size = size ? 2 * size : 1 << 20;
            if (!(c->base = realloc(c->base, size))) die("no memory");
        }
        for (ssize_t i = 0; i < n; i++) if (line[i] > ' ') c->base[c->n++] = code[(uint8_t)line[i]];
    }
    free(line);
    fclose(f);
}

int main(int argc, char **argv) {
    if (argc != 3) die("usage: unique_words genome.fa intervals.bed");
    memset(code, 4, sizeof code);
    for (int i = 0; i < 4; i++) code[(int)"ACGT"[i]] = code[(int)"acgt"[i]] = (uint8_t)i;
    keys = calloc(SLOTS, sizeof *keys);
    seen = calloc(SLOTS, 1);
    if (!keys || !seen) die("no memory");
    load(argv[1]);

    for (int print = 0; print < 2; print++) {      /* first list the words of the intervals, later print the result */
        FILE *f = fopen(argv[2], "r");
        if (!f) die("no intervals");
        char name[256];
        int64_t start, end;
        uint64_t words = 0;
        while (fscanf(f, "%255s %" SCNd64 " %" SCNd64 "%*[^\n]", name, &start, &end) == 3) {
            Contig *c = contig;
            while (c < contig + contigs && strcmp(c->name, name)) c++;
            if (c == contig + contigs || start < 0 || end > c->n || start >= end) die("an interval is not in the genome");
            int64_t from = start < K - 1 ? 0 : start - (K - 1), to = end + K - 1 < c->n ? end + K - 1 : c->n;
            int64_t left = -1, right = -1;         /* the covered run that is being built */
            Roll r = {0, 0, 0};
            uint64_t word;
            for (int64_t p = from; p < to; p++) {
                if (!step(&r, c->base[p], &word)) continue;
                uint64_t i = slot(word);
                if (!print) {
                    if (!keys[i]) { keys[i] = word + 1; if (++words > SLOTS / 10 * 8) die("too many words"); }
                } else if (seen[i] == 1) {
                    int64_t a = p - K + 1 < start ? start : p - K + 1, b = p + 1 > end ? end : p + 1;
                    if (a > right) {
                        if (right > left) printf("%s\t%" PRId64 "\t%" PRId64 "\n", name, left, right);
                        left = a;
                    }
                    right = b;
                }
            }
            if (right > left) printf("%s\t%" PRId64 "\t%" PRId64 "\n", name, left, right);
        }
        fclose(f);
        if (print) break;
        fprintf(stderr, "%" PRIu64 " words, %d contigs\n", words, contigs);

        #pragma omp parallel for schedule(dynamic)
        for (int k = 0; k < contigs; k++) {
            Roll r = {0, 0, 0};
            uint64_t word;
            for (int64_t p = 0; p < contig[k].n; p++) {
                if (!step(&r, contig[k].base[p], &word)) continue;
                uint64_t i = slot(word);
                /* two threads may both pass the test, so this can reach 1 + the number of threads, never wrap round */
                if (keys[i] && __atomic_load_n(&seen[i], __ATOMIC_RELAXED) < 2) __atomic_fetch_add(&seen[i], 1, __ATOMIC_RELAXED);
            }
        }
    }
    return 0;
}
