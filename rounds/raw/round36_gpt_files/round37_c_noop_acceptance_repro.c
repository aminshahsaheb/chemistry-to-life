/*
 * Round 37 regression reproducer for the accepted-no-op counter in
 * conditional_engine.c::swap_chain() and rule_engine.c::swap_full().
 *
 * Compile from the repository root:
 *   gcc -O2 -std=c11 -o /tmp/noop35 \
 *     rounds/raw/round35_claude_checks/conditional_engine.c \
 *     /mnt/data/round37_c_noop_acceptance_repro.c
 *   /tmp/noop35
 *
 *   gcc -O2 -std=c11 -DTEST_RULE_ENGINE -o /tmp/noop36 \
 *     rounds/raw/round36_claude_checks/rule_engine.c \
 *     /mnt/data/round37_c_noop_acceptance_repro.c
 *   /tmp/noop36
 *
 * The two reads each contain the same single substitution at the same
 * position. A selected pair therefore swaps identical letters: the matrix
 * cannot change, but the current C function increments `accepted`.
 */
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#ifdef TEST_RULE_ENGINE
extern long swap_full(long steps, int n_entries, int32_t *owner, uint8_t *pos,
                      uint64_t *mask, uint8_t *letters, const uint8_t *ref,
                      int unique, uint64_t *seed);
#define SWAP_FUNCTION swap_full
#define LABEL "swap_full"
#else
extern long swap_chain(long steps, int n_entries, int32_t *owner, uint8_t *pos,
                       uint64_t *mask, uint8_t *letters, const uint8_t *ref,
                       int unique, uint64_t *seed);
#define SWAP_FUNCTION swap_chain
#define LABEL "swap_chain"
#endif

int main(void) {
    enum { W = 45, L = 74, J = 7, STEPS = 10000 };
    int32_t owner[2] = {0, 1};
    uint8_t pos[2] = {J, J};
    uint64_t mask[2] = {UINT64_C(1) << J, UINT64_C(1) << J};
    uint8_t letters[2 * W] = {0};
    uint8_t ref[L] = {0};

    /* Both rows have exactly the same product letter at the occupied cell. */
    letters[J] = 1;
    letters[W + J] = 1;

    const uint64_t mask_before[2] = {mask[0], mask[1]};
    const uint8_t letters_before[2 * W] = {
        [J] = 1,
        [W + J] = 1
    };
    uint64_t seed = UINT64_C(0x123456789abcdef0);

    long accepted = SWAP_FUNCTION(STEPS, 2, owner, pos, mask, letters,
                                  ref, 0, &seed);
    int matrix_unchanged =
        memcmp(mask, mask_before, sizeof mask) == 0 &&
        memcmp(letters, letters_before, sizeof letters) == 0;

    printf("%s: accepted=%ld / %d; matrix_unchanged=%s\n",
           LABEL, accepted, STEPS, matrix_unchanged ? "YES" : "NO");

    /* A passing reproducer requires at least one counted move and no matrix change. */
    return (accepted > 0 && matrix_unchanged) ? 0 : 1;
}
