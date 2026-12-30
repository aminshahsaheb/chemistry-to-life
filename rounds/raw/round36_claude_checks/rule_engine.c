/* Round 36: the per-state statistics of a conditional test, compiled, on top of the round-35 chain.
 *
 *     gcc -O3 -mpopcnt -shared -fPIC -o W/rule.so rule_engine.c
 *
 * The alignment rule is that of ../round35_claude_checks/conditional_engine.c, included unchanged. That file does not
 * apply the other condition of the S0 sets, no second copy of a primer site in the read; full_rule() and swap_full()
 * add it here (swap_full is swap_chain with that one call changed). Also added: R = observed / expected within-block pairs of section 5 of the PREREG for the three frames,
 * for both primary sets of one drawn matrix, and the number of pairs of identical reads among those with at least
 * min_k substitutions.
 */
#include <stdlib.h>
#include "../round35_claude_checks/conditional_engine.c"

/* Every place in the 74-letter product where substitutions in the window can write another primer site: the window
 * positions the site covers, those that must be substituted, and the letters they must then carry. */
#define SITES 160
static int n_sites;
static uint64_t site_cover[SITES], site_need[SITES];
static uint8_t site_letters[SITES][W];

void set_sites(int n, const uint64_t *cover, const uint64_t *need, const uint8_t *letters) {
    n_sites = n;
    memcpy(site_cover, cover, sizeof *cover * n);
    memcpy(site_need, need, sizeof *need * n);
    memcpy(site_letters, letters, (size_t)n * W);
}

static int second_site(uint64_t mask, const uint8_t *letters) {
    for (int s = 0; s < n_sites; s++) {
        if ((mask & site_cover[s]) != site_need[s]) continue;
        uint64_t m = site_need[s];
        for (; m; m &= m - 1)
            if (letters[__builtin_ctzll(m)] != site_letters[s][__builtin_ctzll(m)]) break;
        if (!m) return 1;
    }
    return 0;
}

int full_rule(uint64_t mask, const uint8_t *letters, const uint8_t *ref, int unique) {
    return !second_site(mask, letters) && admissible(mask, letters, ref, unique);
}

void select_full(int n, const uint64_t *mask, const uint8_t *letters, const uint8_t *ref, int unique, uint8_t *keep) {
    for (int r = 0; r < n; r++) keep[r] = (uint8_t)full_rule(mask[r], letters + (long)r * W, ref, unique);
}

long swap_full(long steps, int n_entries, int32_t *owner, uint8_t *pos, uint64_t *mask, uint8_t *letters,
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
        if (full_rule(m1, l1, ref, unique) && full_rule(m2, l2, ref, unique)) {
            mask[r1] = m1; mask[r2] = m2;
            owner[a] = r2; owner[b] = r1;
            accepted++;
        } else {
            l1[j2] = keep12; l2[j1] = keep21;
        }
    }
    return accepted;
}

/* blocks[f * W + i]: bit mask of block i of frame f (singletons included), nb[f] blocks; stat: columns counted. */
void frame_ratios(int n, const uint64_t *mask, const uint8_t *keep, uint64_t stat, const int *nb,
                  const uint64_t *blocks, double *ratio) {
    double count[W] = {0}, hist[W + 1] = {0}, weight[W];
    long kept = 0;
    int kmax = 0;
    for (int r = 0; r < n; r++) {
        if (keep && !keep[r]) continue;
        kept++;
        uint64_t m = mask[r] & stat;
        int k = __builtin_popcountll(m);
        hist[k] += 1;
        if (k > kmax) kmax = k;
        for (; m; m &= m - 1) count[__builtin_ctzll(m)] += 1;
    }
    for (int j = 0; j < W; j++) {
        double q = kept ? count[j] / kept : 0;
        if (q < 1e-6) q = 1e-6;
        if (q > 0.999) q = 0.999;
        weight[j] = q / (1 - q);
    }
    for (int f = 0; f < 3; f++) {
        static double d[W + 1][W + 1], e2[W + 1][W + 1];       /* [substitutions][pairs] */
        int tmax = 0;
        for (int b = 0; b < nb[f]; b++) {
            int s = __builtin_popcountll(blocks[f * W + b]);
            tmax += s * (s - 1) / 2;
        }
        for (int c = 0; c <= kmax; c++) memset(d[c], 0, sizeof(double) * (tmax + 1));
        d[0][0] = 1;
        for (int b = 0; b < nb[f]; b++) {
            double e[4] = {1, 0, 0, 0};
            int s = 0;
            for (uint64_t m = blocks[f * W + b]; m; m &= m - 1) {
                double x = weight[__builtin_ctzll(m)];
                s++;
                for (int c = s; c > 0; c--) e[c] += x * e[c - 1];
            }
            for (int c = 0; c <= kmax; c++) memset(e2[c], 0, sizeof(double) * (tmax + 1));
            for (int j = 0; j <= s && j <= kmax; j++) {
                int t = j * (j - 1) / 2;
                for (int c = 0; c + j <= kmax; c++)
                    for (int u = 0; u + t <= tmax; u++) e2[c + j][u + t] += e[j] * d[c][u];
            }
            for (int c = 0; c <= kmax; c++) memcpy(d[c], e2[c], sizeof(double) * (tmax + 1));
        }
        double observed = 0, expected = 0;
        for (int k = 0; k <= kmax; k++) {
            double total = 0, sum = 0;
            for (int t = 0; t <= tmax; t++) { total += d[k][t]; sum += t * d[k][t]; }
            if (total > 0) expected += hist[k] * sum / total;
        }
        for (int r = 0; r < n; r++) {
            if (keep && !keep[r]) continue;
            uint64_t m = mask[r];
            if (!m) continue;
            for (int b = 0; b < nb[f]; b++) {
                int c = __builtin_popcountll(m & blocks[f * W + b]);
                observed += c * (c - 1) / 2;
            }
        }
        ratio[f] = expected > 0 ? observed / expected : 0.0 / 0.0;
    }
}

typedef struct { uint64_t mask, code; } row_key;

static int by_key(const void *a, const void *b) {
    const row_key *x = a, *y = b;
    if (x->mask != y->mask) return x->mask < y->mask ? -1 : 1;
    return x->code < y->code ? -1 : x->code > y->code;
}

/* pairs of identical reads among those with min_k .. 32 substitutions */
static double identical_pairs(int n, const uint64_t *mask, const uint8_t *letters, int min_k, row_key *keys_) {
    int m_ = 0;
    for (int r = 0; r < n; r++) {
        int k = __builtin_popcountll(mask[r]);
        if (k < min_k || k > 32) continue;
        uint64_t code = 0;
        int shift = 0;
        for (uint64_t m = mask[r]; m; m &= m - 1, shift += 2)
            code |= (uint64_t)letters[(long)r * W + __builtin_ctzll(m)] << shift;
        keys_[m_].mask = mask[r];
        keys_[m_].code = code;
        m_++;
    }
    qsort(keys_, m_, sizeof *keys_, by_key);
    double pairs = 0;
    for (int i = 0, run = 1; i < m_; i++) {
        if (i + 1 < m_ && !by_key(keys_ + i, keys_ + i + 1)) { run++; continue; }
        pairs += 0.5 * run * (run - 1);
        run = 1;
    }
    return pairs;
}

/* set_sites() must have been called for this reference. Rows given: the S0-anchor reads. State 0 is the observed matrix, states 1..draws are chains from one hub (Besag and
 * Clifford 1989). Substitutions outside `movable` never move. ratios: (draws+1) x 2 sets (model, anchor) x 3 frames.
 * Returns the number of accepted moves over all legs. */
long run_states(int n, const uint64_t *mask0, const uint8_t *letters0, const uint8_t *ref, uint64_t stat,
                const int *nb, const uint64_t *blocks, uint64_t movable, double sweeps, int draws, uint64_t seed,
                int min_k, double *ratios, double *collisions, int *model_size) {
    int entries = 0;
    for (int r = 0; r < n; r++) entries += __builtin_popcountll(mask0[r] & movable);
    int32_t *owner = malloc(sizeof *owner * (entries + 1)), *hub_owner = malloc(sizeof *owner * (entries + 1));
    uint8_t *pos = malloc(entries + 1), *hub_pos = malloc(entries + 1);
    uint64_t *mask = malloc(sizeof *mask * n), *hub_mask = malloc(sizeof *mask * n);
    uint8_t *letters = malloc((size_t)n * W), *hub_letters = malloc((size_t)n * W), *keep = malloc(n);
    row_key *keys_ = malloc(sizeof *keys_ * n);
    int e = 0;
    for (int r = 0; r < n; r++)
        for (uint64_t m = mask0[r] & movable; m; m &= m - 1) { hub_owner[e] = r; hub_pos[e] = __builtin_ctzll(m); e++; }
    memcpy(hub_mask, mask0, sizeof *mask * n);
    memcpy(hub_letters, letters0, (size_t)n * W);
    long steps = (long)(sweeps * entries + 0.5), accepted = 0;
    for (int b = 0; b <= draws; b++) {
        const uint64_t *m = mask0;
        const uint8_t *l = letters0;
        if (b == 1)
            accepted += swap_full(steps, entries, hub_owner, hub_pos, hub_mask, hub_letters, ref, 0, &seed);
        if (b >= 1) {
            memcpy(owner, hub_owner, sizeof *owner * entries);
            memcpy(pos, hub_pos, entries);
            memcpy(mask, hub_mask, sizeof *mask * n);
            memcpy(letters, hub_letters, (size_t)n * W);
            accepted += swap_full(steps, entries, owner, pos, mask, letters, ref, 0, &seed);
            m = mask;
            l = letters;
        }
        int size = 0;
        for (int r = 0; r < n; r++) {
            keep[r] = (uint8_t)full_rule(m[r], l + (long)r * W, ref, 1);
            size += keep[r];
        }
        model_size[b] = size;
        frame_ratios(n, m, keep, stat, nb, blocks, ratios + b * 6);
        frame_ratios(n, m, NULL, stat, nb, blocks, ratios + b * 6 + 3);
        collisions[b] = identical_pairs(n, m, l, min_k, keys_);
    }
    free(owner); free(hub_owner); free(pos); free(hub_pos); free(mask); free(hub_mask); free(letters);
    free(hub_letters); free(keep); free(keys_);
    return accepted;
}
