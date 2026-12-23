/* Find or count a fixed list of 31-base words, on either strand. Used by copy_total.py, which picks the words.
 *
 *   wordscan words.txt places < genome.fa            contig, position and word number of every hit
 *   wordscan words.txt counts [bases] < reads.fastq  reads, bases, then one count per word; stops after `bases`
 *
 * Build: cc -O3 -o wordscan wordscan.c. A word is listed only if hash() keeps it, which skips 3 of 4 words early.
 */
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define K 31
#define MASK ((1ULL << (2 * K)) - 1)
#define MUL 0x9E3779B97F4A7C15ULL
#define BITS 22                    /* table size: at least 4 times the number of words, checked below */

static uint64_t keys[1 << BITS];   /* canonical word + 1, 0 is empty */
static uint32_t ids[1 << BITS];
static uint64_t maybe[1 << 14];    /* one bit for each value of 20 hash bits: small enough to stay in the cache */
static uint64_t *count;
static uint8_t code[256];

static inline int find(uint64_t word) {      /* slot that holds the word, or -1 */
    uint64_t h = word * MUL;
    uint32_t b = h >> 42 & 0xFFFFF;
    /* one branch that is rarely taken: testing hash()'s two bits first would mispredict on every fourth word */
    if (!(maybe[b >> 6] >> (b & 63) & (h >> 62 == 0))) return -1;
    for (uint32_t i = (h >> (62 - BITS)) & ((1 << BITS) - 1); keys[i]; i = (i + 1) & ((1 << BITS) - 1))
        if (keys[i] == word + 1) return (int)i;
    return -1;
}

typedef struct { uint64_t fwd, rev; int run; } Roll;

static inline int step(Roll *r, uint8_t base) {      /* slot of the word that ends at this base, or -1 */
    uint64_t c = code[base];
    if (c > 3) { r->run = 0; return -1; }
    r->fwd = (r->fwd << 2 | c) & MASK;
    r->rev = r->rev >> 2 | (3 - c) << (2 * (K - 1));
    if (++r->run < K) return -1;
    return find(r->fwd < r->rev ? r->fwd : r->rev);
}

static void die(const char *why) { fprintf(stderr, "wordscan: %s\n", why); exit(2); }

int main(int argc, char **argv) {
    if (argc < 3) die("usage: wordscan words.txt places|counts [bases]");
    memset(code, 4, sizeof code);
    for (int i = 0; i < 4; i++) code[(int)"ACGT"[i]] = code[(int)"acgt"[i]] = (uint8_t)i;
    FILE *f = fopen(argv[1], "r");
    if (!f) die("no word list");
    char *line = NULL;
    size_t room = 0;
    ssize_t n;
    uint32_t words = 0;
    while ((n = getline(&line, &room, f)) > 0) {
        Roll r = {0, 0, 0};
        if (n != K + 1) die("a word is not 31 bases long");
        for (int i = 0; i < K; i++) step(&r, (uint8_t)line[i]);
        if (r.run != K) die("a word has a base other than A, C, G, T");
        uint64_t w = r.fwd < r.rev ? r.fwd : r.rev, h = w * MUL;
        if (h >> 62) die("a word that hash() skips");
        maybe[h >> 48] |= 1ULL << (h >> 42 & 63);
        uint32_t i = (h >> (62 - BITS)) & ((1 << BITS) - 1);
        for (; keys[i]; i = (i + 1) & ((1 << BITS) - 1)) if (keys[i] == w + 1) die("a word is listed twice");
        keys[i] = w + 1;
        ids[i] = words++;
        if (words > 1u << (BITS - 2)) die("too many words");
    }
    fclose(f);
    setvbuf(stdin, NULL, _IOFBF, 1 << 20);
    if (!strcmp(argv[2], "places")) {
        char name[256] = "";
        uint64_t at = 0;
        Roll r = {0, 0, 0};
        while ((n = getline(&line, &room, stdin)) > 0) {
            if (line[0] == '>') {
                sscanf(line + 1, "%255s", name);
                at = 0;
                r.run = 0;
                continue;
            }
            for (ssize_t i = 0; i < n && line[i] != '\n'; i++, at++) {
                int s = step(&r, (uint8_t)line[i]);
                if (s >= 0) printf("%s\t%" PRIu64 "\t%u\n", name, at + 1 - K, ids[s]);
            }
        }
        return ferror(stdin) ? 1 : 0;
    }
    count = calloc(words, sizeof *count);
    uint64_t reads = 0, bases = 0, most = argc > 3 ? strtoull(argv[3], NULL, 10) : UINT64_MAX, row = 0;
    while (bases < most && (n = getline(&line, &room, stdin)) > 0) {
        if (row++ % 4 != 1) continue;
        Roll r = {0, 0, 0};
        if (line[n - 1] == '\n') n--;
        for (ssize_t i = 0; i < n; i++) {
            int s = step(&r, (uint8_t)line[i]);
            if (s >= 0) count[ids[s]]++;
        }
        reads++;
        bases += (uint64_t)n;
    }
    if (ferror(stdin) || (bases < most && row % 4)) die("reads end in the middle of a record");
    printf("%" PRIu64 "\n%" PRIu64 "\n", reads, bases);
    for (uint32_t i = 0; i < words; i++) printf("%" PRIu64 "\n", count[i]);
    return 0;
}
