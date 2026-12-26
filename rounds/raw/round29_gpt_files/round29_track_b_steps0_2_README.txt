# Round 29 synthetic Track B test archive

This is a synthetic-only archive with the same nine relevant FASTA member paths as the published archive.
It contains 62 designed records (31 minus, 31 plus), copied into each matching synthetic processed file, plus
the two reference sequences. It is not the published archive and contains no real QT45 reads.

Archive size: 4540 bytes
Archive SHA-256: 84f98d7a96ac48acaaea255b45c3e976c3f8c4dc43cdc209ad3fdae205e05ca0
Reads TSV SHA-256: 1850acd0f26a2428744f2c2cc2f8ccef898b2f86e6cab5b648e9da916968a788
Expected-answer TSV SHA-256 (KEEP PRIVATE UNTIL track_b_03 IS PUSHED):
c49ad057a496c48f146ac810fa65692c7c1ba210c6c273c2574c38385903b3e4

To smoke-test Track B steps 0-2 on a machine with the repository checkout:
1. Run:
   python3 -I analysis/track_b_00_register.py round29_track_b_steps0_2_synthetic_archive.zip --out /tmp/round29-register
   Exit status 2 is expected: the synthetic archive does not match the published archive's MD5/SHA-256.
   The registration should still create the folder and record the hash findings.
2. Run:
   python3 -I analysis/track_b_02_sets.py round29_track_b_steps0_2_synthetic_archive.zip --registration /tmp/round29-register --out /tmp/round29-sets
   This uses the same registered archive and tests the aligner as called by the set builder.
3. Inspect memberships.tsv and sets.json. All values are synthetic. Do not interpret them as experimental results.

The archive and input table intentionally include exact repeats, overlapping RIGHT sites, invalid N inside and
outside the 74-nt D2 span, empty records, fuzzy primer sites, a compensating insertion/deletion with net span 74,
spans of 71, 72, 76 and 77, and 74-nt reads with >64 optimal alignments.
