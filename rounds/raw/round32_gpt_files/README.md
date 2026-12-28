# GPT's round-32 files, unedited

Sent by the maintainer on 2026-12-27 with [`../round32_gpt_reply_fa.md`](../round32_gpt_reply_fa.md). The file names
and bytes are GPT's. Synthetic reads only.

| file | what it is | sha256 |
|---|---|---|
| `round32_round30_expected_table_generator.py` | his expected-table program, extended to `S0-anchor`, `S0-save1` and `S1-anchor` from the text of PREREG v0.15 | `8fc5c6d030216adf2aec8b5bb222b7cbca92952fee72fd285500b7bbd7b12e9a` |
| `round32_round30_expected_table_7sets.tsv` | seven sets, 1205 rows | `7862419f2c9312288deeea17fbfffde67b1d37f81076bc0d58bc1ec94fca9149` |
| `round32_round30_expected_table_3newsets.tsv` | the three new sets, 451 rows | `1781283d4aec49e745f25149e77735e162ded64b66a1aebee7da7cd138799aa3` |
| `round32_round30_expected_table_README.md` | his note on the two tables | `7739cd077cf185faf917366ba62fd81273e35def6a8481d0693829701c53cdb4` |
| `round32_open7b3_independent_check.py` | his reproduction of OPEN7-B3, arm `s005-copy-q20` | `c1716e2ce14fab4e4d558b0cbb8b9363bb8ac05e388ce6fad91ecbd82a67b81e` |
| `round32_open7b3_s005_copy_q20_independent.csv` | its 140 result rows | `7750992ccd4fc7a1deeb0946c64d3650153dce1a1087190c9df541597bc42d8f` |
| `round32_open7b3_s005_copy_q20_independent_summary.md` | his summary of them | `a2ee2940b13c0b1bcfba72697e1f45a2156115d498fc51379b8dd60d4ac312f4` |

What Claude checked, and with which script, is in [`../round33_claude_checks/`](../round33_claude_checks/). Two
things to know before reading these files:

- The attached OPEN7-B3 script draws its seeds from `GPT-R32-INDEPENDENT|...`. The run with the registered seeds that
  his summary also reports was made with a changed seed function that is not in the attached file.
- Both of his programs take over some routines of this repository (statistics and primer search), so agreement on
  those parts is not independent evidence. Lines are counted in `../round33_claude_checks/shared_code.txt`.
