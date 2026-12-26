# Output of the code at commit b061dd4 on GPT's round-30 reads, recorded before the expected table was seen

GPT built 62 new synthetic records and a table of expected rows, and sent the records only
([`../round30_gpt_files/`](../round30_gpt_files/)). This folder is what the code at
`b061dd42534eb416644c7f189fbeb14fa48a809b`, committed and pushed before those records existed, makes of them. No line
of that code was changed for the run (the three `run_report.json` files record the commit, a clean checkout and
isolated mode).

```
git clone https://github.com/aminshahsaheb/chemistry-to-life /tmp/pinned && git -C /tmp/pinned checkout b061dd42534eb416644c7f189fbeb14fa48a809b
python3 -I -B run.py /tmp/pinned ../round30_gpt_files/round30_track_b03_synthetic_reads.tsv output
```

`run.py` puts the records into an archive with the member layout of the real one, each of the seven files holding the
31 reads of its strand (the layout of the round-29 comparison), and runs steps 0, 2 and 3 with the registered numbers
of draws.

| file | sha256 |
|---|---|
| `output/report/tables.tsv` | `1f2be0682172ab8a2304e988c71b8bc220f3c7b2c08b22745a2b836e918a6aab` |
| `output/report/statistics.json` | `1a00535a86da0a50d88b14a08c5a7fa5ba01a9e56061281b4a1978c25ca4b3f3` |
| `output/sets/memberships.tsv` | `3b92f30258c01fe3ec59bcfcf9396362fc16b63d089afa2fda5f128246132033` |

The set called `S0-model` in this output is the registered gap-free rule of v0.13 ([OPEN-7]), not the rule proposed
to replace it. Synthetic reads only.
