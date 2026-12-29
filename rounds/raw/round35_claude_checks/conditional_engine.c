/* Round 35: the compiled parts of a conditional test given the margins of the selected reads.
 *
 * A read is a 45-bit mask of substituted window positions and one letter code per position. The reference is the
 * 74-letter product; position j of the window is position 13 + j of the product.
 *
 * admissible(): the selection rule, as cost == number of substitutions (S0-anchor) and, in addition, one optimal
 * path (S0-model). Unit-cost global alignment in a band of half-width k/2: between two 74-mers every path of cost
 * at most k has at most k/2 insertions, so the band holds all of them.
 *
 * swap_chain(): pick two substitutions at random and exchange the reads that carry them. Each read keeps its number
 * of substitutions and each (position, letter) keeps its count. A move that would put two substitutions on one
 * position of a read, or leave a read outside the selected set, is refused. The proposal is symmetric, so the chain
 * is reversible with the uniform distribution on the admissible matrices with these margins as stationary law.
 */
#include <stdint.h>
#include <string.h>

#define L 74
#define W 45

static uint64_t next(uint64_t *s) {                     /* splitmix64 */
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static uint32_t below(uint64_t *s, uint32_t n) { return (uint32_t)(((next(s) >> 32) * (uint64_t)n) >> 32); }

static int align_rule(int k, uint64_t mask, const uint8_t *letters, const uint8_t *ref, int unique) {
    uint8_t read[L];
    for (int i = 0; i < L; i++) read[i] = ref[i];
    for (uint64_t m = mask; m; m &= m - 1) { int j = __builtin_ctzll(m); read[13 + j] = letters[j]; }
    int h = k / 2;
    int cost[2][2 * 45 + 3], ways[2][2 * 45 + 3];       /* index d = j - i + h + 1 */
    int width = 2 * h + 3, big = 1000;
    for (int d = 0; d < width; d++) {
        int j = d - h - 1;
        cost[0][d] = (j >= 0 && j <= h) ? j : big;
        ways[0][d] = (j >= 0 && j <= h) ? 1 : 0;
    }
    int row = 0;
    for (int i = 1; i <= L; i++) {
        int *pc = cost[row], *pw = ways[row], *cc = cost[1 - row], *cw = ways[1 - row];
        cc[0] = big; cw[0] = 0; cc[width - 1] = big; cw[width - 1] = 0;
        for (int d = 1; d < width - 1; d++) {
            int j = i + d - h - 1;
            if (j < 0 || j > L) { cc[d] = big; cw[d] = 0; continue; }
            if (j == 0) { cc[d] = i; cw[d] = 1; continue; }
            int diag = pc[d] + (read[j - 1] != ref[i - 1]);
            int up = pc[d + 1] + 1, left = cc[d - 1] + 1;
            int best = diag, n = 0;
            if (up < best) best = up;
            if (left < best) best = left;
            if (diag == best) n += pw[d];
            if (up == best) n += pw[d + 1];
            if (left == best) n += cw[d - 1];
            cc[d] = best; cw[d] = n > 2 ? 2 : n;
        }
        row = 1 - row;
    }
    return cost[row][h + 1] == k && (!unique || ways[row][h + 1] == 1);
}

/* Decisions already made are kept in a direct-mapped table, used for reads with up to 9 substitutions. The key holds
 * the mask, two bits per letter and the rule, so two different reads never share it. The table is emptied when the
 * reference changes. */
#define SLOTS (1u << 20)
static uint64_t keys[SLOTS];
static uint8_t values[SLOTS];
static uint8_t cached_ref[L];

int admissible(uint64_t mask, const uint8_t *letters, const uint8_t *ref, int unique) {
    int k = __builtin_popcountll(mask);
    if (k < 2) return 1;                                /* a gapped path costs at least 2 */
    if (k > 9) return align_rule(k, mask, letters, ref, unique);
    if (memcmp(cached_ref, ref, L)) {
        memset(keys, 0, sizeof keys);                   /* a key is never 0: the mask has at least two bits */
        memcpy(cached_ref, ref, L);
    }
    uint64_t code = 0;
    int shift = 0;
    for (uint64_t m = mask; m; m &= m - 1, shift += 2) code |= (uint64_t)letters[__builtin_ctzll(m)] << shift;
    uint64_t key = mask | (code << W) | ((uint64_t)(unique != 0) << 63);
    uint64_t h = key;
    uint32_t slot = (uint32_t)(next(&h) >> 44);
    if (keys[slot] == key) return values[slot];
    int v = align_rule(k, mask, letters, ref, unique);
    keys[slot] = key;
    values[slot] = (uint8_t)v;
    return v;
}

void select_rows(int n, const uint64_t *mask, const uint8_t *letters, const uint8_t *ref, int unique, uint8_t *keep) {
    for (int r = 0; r < n; r++) keep[r] = (uint8_t)admissible(mask[r], letters + (long)r * W, ref, unique);
}

/* owner[e], pos[e]: read and position of substitution e. Returns the number of accepted moves. */
long swap_chain(long steps, int n_entries, int32_t *owner, uint8_t *pos, uint64_t *mask, uint8_t *letters,
                const uint8_t *ref, int unique, uint64_t *seed) {
    long accepted = 0;
    if (n_entries < 2) return 0;
    for (long t = 0; t < steps; t++) {
        uint32_t a = below(seed, n_entries), b = below(seed, n_entries);
        int r1 = owner[a], r2 = owner[b], j1 = pos[a], j2 = pos[b];
        if (r1 == r2) continue;
        uint64_t b1 = 1ULL << j1, b2 = 1ULL << j2;
        if (j1 != j2 && ((mask[r2] & b1) || (mask[r1] & b2))) continue;
        uint8_t *l1 = letters + (long)r1 * W, *l2 = letters + (long)r2 * W;
        uint8_t x = l1[j1], y = l2[j2];
        uint64_t m1 = (mask[r1] ^ b1) | b2, m2 = (mask[r2] ^ b2) | b1;
        uint8_t keep12 = l1[j2], keep21 = l2[j1];
        l1[j2] = y; l2[j1] = x;                         /* letters travel with their substitution */
        if (admissible(m1, l1, ref, unique) && admissible(m2, l2, ref, unique)) {
            mask[r1] = m1; mask[r2] = m2;
            owner[a] = r2; owner[b] = r1;
            accepted++;
        } else {
            l1[j2] = keep12; l2[j1] = keep21;
        }
    }
    return accepted;
}

/* Observed within-block pairs and the expected number for one frame; table[k] = E(pairs | k). */
void pair_totals(int n, const uint64_t *mask, uint64_t stat, int nb, const uint64_t *blocks, const double *table,
                 double *observed, double *expected) {
    double obs = 0, exp = 0;
    for (int r = 0; r < n; r++) {
        uint64_t m = mask[r];
        if (!m) continue;
        for (int b = 0; b < nb; b++) { int c = __builtin_popcountll(m & blocks[b]); obs += c * (c - 1) / 2; }
        exp += table[__builtin_popcountll(m & stat)];
    }
    *observed = obs; *expected = exp;
}
