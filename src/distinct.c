/*
 * distinct.c -- merge fingerprint record files written by fp, count distinct
 * keys, and list every key that occurs in more than one record.
 *
 * fp removes duplicate keys within each free tree, so a repeated key here
 * means two orientations of *different* free trees (hence non-isomorphic
 * digraphs) share a fingerprint: a collision that must be checked exactly.
 *
 * Usage: distinct file1.bin [file2.bin ...]
 * Prints: "records R distinct D" then one line per colliding record:
 *         "COLLISION key0 key1 tree mask"
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct { uint64_t key[2]; uint32_t tree; uint32_t mask; } rec;

static int cmprec(const void *a, const void *b) {
    const rec *x = a, *y = b;
    if (x->key[0] != y->key[0]) return x->key[0] < y->key[0] ? -1 : 1;
    if (x->key[1] != y->key[1]) return x->key[1] < y->key[1] ? -1 : 1;
    return 0;
}

int main(int argc, char **argv) {
    size_t total = 0;
    for (int i = 1; i < argc; i++) {
        FILE *f = fopen(argv[i], "rb");
        if (!f) { perror(argv[i]); return 1; }
        fseek(f, 0, SEEK_END);
        total += (size_t)ftell(f) / sizeof(rec);
        fclose(f);
    }
    rec *r = malloc(total * sizeof(rec) + 1);
    if (!r) { fprintf(stderr, "out of memory for %zu records\n", total); return 1; }
    size_t m = 0;
    for (int i = 1; i < argc; i++) {
        FILE *f = fopen(argv[i], "rb");
        m += fread(r + m, sizeof(rec), total - m, f);
        fclose(f);
    }
    qsort(r, m, sizeof(rec), cmprec);
    size_t distinct = 0;
    for (size_t i = 0; i < m; i++) {
        int dup_prev = i > 0 && cmprec(&r[i], &r[i - 1]) == 0;
        int dup_next = i + 1 < m && cmprec(&r[i], &r[i + 1]) == 0;
        if (!dup_prev) distinct++;
        if (dup_prev || dup_next)
            printf("COLLISION %llu %llu %u %u\n", (unsigned long long)r[i].key[0],
                   (unsigned long long)r[i].key[1], r[i].tree, r[i].mask);
    }
    printf("records %zu distinct %zu\n", m, distinct);
    return 0;
}
