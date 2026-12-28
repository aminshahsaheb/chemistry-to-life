/* Line-by-line translation of _edit_cost_ways in GPT's round32_open7b3_independent_check.py:
 * global unit-cost edit distance of each read to the reference and the number of optimal paths, capped at 2. */
#include <stdint.h>

void edit_cost_ways(const uint8_t *reads, int n, int L, const uint8_t *ref, int16_t *cost, uint8_t *many) {
    int16_t prev[256], cur[256];
    uint8_t prevw[256], curw[256];
    for (int r = 0; r < n; r++) {
        const uint8_t *read = reads + (long)r * L;
        for (int j = 0; j <= L; j++) { prev[j] = j; prevw[j] = 1; }
        for (int i = 1; i <= L; i++) {
            cur[0] = i; curw[0] = 1;
            for (int j = 1; j <= L; j++) {
                int d = prev[j - 1] + (read[j - 1] == ref[i - 1] ? 0 : 1);
                int u = prev[j] + 1;
                int l = cur[j - 1] + 1;
                int best = d, ways = 0;
                if (u < best) best = u;
                if (l < best) best = l;
                if (d == best) ways += prevw[j - 1];
                if (u == best) ways += prevw[j];
                if (l == best) ways += curw[j - 1];
                if (ways > 2) ways = 2;
                cur[j] = best; curw[j] = ways;
            }
            for (int j = 0; j <= L; j++) { prev[j] = cur[j]; prevw[j] = curw[j]; }
        }
        cost[r] = prev[L]; many[r] = prevw[L];
    }
}
