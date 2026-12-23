# Alignment classes for S2: specification for an independent implementation

Status: written in round 25 (2026-12-20) from PREREG v0.7 section 3 so that a second implementation can be
written from this text and the input vectors alone; revised in round 26 (2026-12-22, PREREG v0.9) after GPT
wrote and ran a second implementation from it (ledger C-146 to C-152). It defines what must be computed; it says
nothing about how. It contains no code and no expected output for any test vector; the two worked examples
(sections 5 and 7) are pairs that are not in the vector file.

What changed in round 26: the sentence about references shorter than 58 bases in section 6 was wrong and is
corrected; the input contract is written down (section 1); worked examples and the no-merge variant are added
(sections 5 and 7). The nine columns and the definition of the classes are unchanged, so an implementation that
agreed with the reference on the 200 vectors still does.

What changed in round 27 (2026-12-23, PREREG v0.10, after GPT's review of round 26): a deletion is a window event
when the deleted bases overlap the window, not only when it starts inside it (section 6); the input contract names
the byte-order mark and says how identifiers are compared, and the output may not replace the input or be left
half written (section 1); a second report over all optimal alignments is defined (section 9). The nine-column
output on the 200 vectors is unchanged, byte for byte; it cannot show the new deletion rule, section 9 can.

## 1. Task

For every line of a tab-separated input file with the columns `id`, `reference`, `read` (header line first),
compute the quantities of section 6 and write them to a tab-separated output file (section 7).

**Input contract.** UTF-8 text without a byte-order mark, tab separated. The first line is exactly `id`, `reference`, `read` separated by
single tabs. Every further line has exactly three non-empty fields and ends with a newline (a missing newline
after the last line is accepted; a carriage return is an error; an empty line is an error). `reference` and
`read` consist only of the upper-case letters `A`, `C`, `G`, `T`. An identifier is any non-empty string without a
tab, a carriage return or a newline. Identifiers are unique and are compared as exact strings: case matters, and
nothing is trimmed or normalised, so leading and trailing spaces belong to the identifier. A violation (invalid
UTF-8 included) stops the program with a message that names the line, and no output is written: no line is skipped
or repaired silently. The path of the output file is an argument of the program, not part of the specification. It
must not be the input file. The output is written completely or not at all (write a temporary file next to it,
then rename), so a failed run leaves an existing output file unchanged. A run is recorded together with the sha256
of the input file and of the output file.

## 2. Alignments and cost

A *global alignment* of a reference string R and a read string Q is a string `ops` over the four characters

- `=` a match column: consumes one base of R and one base of Q, the two bases are equal;
- `X` a mismatch column: consumes one base of each, the two bases differ;
- `I` an insertion column: consumes one base of Q and no base of R;
- `D` a deletion column: consumes one base of R and no base of Q;

that consumes all of R and all of Q (end to end, no free end gaps). Cost: `=` is 0, each of `X`, `I`, `D` is 1.
An alignment is *optimal* if its cost is the minimum over all alignments. Two different `ops` strings are two
different alignments, even if they give the same set of base pairs.

Let `n_opt` be the exact number of optimal alignments (never truncated).

## 3. Overflow

If `n_opt` is larger than 64, the read is an *overflow*: report `n_opt` and the overflow flag and nothing else
(section 7). If `n_opt` is 64 or less, everything in sections 4 to 6 is computed from all of the optimal
alignments.

## 4. Events

Walk an alignment from the left. Let `i` be the number of bases of R consumed so far (0-based index of the next
reference base) and `j` the number of bases of Q consumed so far.

- Every `X` column gives the event `('X', i, q)` where `q` is the base of Q in that column.
- Every maximal run of consecutive `D` columns gives one event `('D', i, s)` where `i` is the value before the
  run and `s` is the string of the deleted bases of R.
- Every maximal run of consecutive `I` columns gives one event `('I', i, s)` where `i` is the value before the
  run (the number of reference bases consumed before it, the *place* of the insertion) and `s` is the string
  of the inserted bases of Q.

The events of an alignment form an ordered list in the order in which they occur.

## 5. Shift classes

A *gap block* is a maximal run of consecutive `D` columns or of consecutive `I` columns in `ops`. Let the block
occupy the columns `s` up to but not including `e` (0-based), let `L = e - s`, let `a` be the number of bases of R
consumed before column `s` and `c` the number of bases of Q consumed before column `s`.

- The *block bases* are `R[a : a + L]` for a `D` block and `Q[c : c + L]` for an `I` block.
- **Left move.** Allowed if `s > 0` and column `s - 1` is a `=` column. Let `m` be the base of that match column
  (it equals `R[a - 1]` and `Q[c - 1]`). The move is allowed if the **last** block base equals `m`. The result is
  `ops[: s-1] + block + "=" + ops[e :]` (the block moves one column to the left, the match column to the right
  of it).
- **Right move.** Allowed if `e` is less than the length of `ops` and column `e` is a `=` column. Let `m` be the base
  of that match column (for a `D` block `R[a + L]`, for an `I` block `Q[c + L]`). The move is allowed if the
  **first** block base equals `m`. The result is `ops[: s] + "=" + block + ops[e+1 :]`.

Every move gives another valid alignment of R and Q of the same cost, so it is again an optimal alignment.
Moves never go across an `X` column or across a block of the other kind, and a block is always moved as a whole.

Build the graph whose vertices are the optimal alignments, with an edge between A and B whenever B results from A
by one move (a move that merges two blocks has no inverse single move, so use the **undirected** closure: an edge
exists if B follows from A or A follows from B). The **classes** are the connected components of this graph.
`n_class` is the number of classes. The full name is *gap-shift connectivity class* (the name proposed by GPT in
round 25); *class* and *shift class* are short forms.

A class can contain alignments with **different numbers of gap blocks**, and then also different event lists
(section 4). Worked example, not in the vector file: reference `AA`, read `AAAA` has six optimal alignments,
`==II`, `=II=`, `II==`, `=I=I`, `I=I=` and `I==I`, and they are **one** class, because `=I=I` becomes `==II` when
its first block is moved one column to the right (the two blocks merge). The class thus holds alignments with one
two-base insertion and alignments with two one-base insertions. Its representative is `II==`: the smallest member
under the order `I < D < X < =` (under plain ASCII order the smallest member would be `==II`, which is the second
order of section 7, not this one).

**No-merge variant (sensitivity only).** The same construction without the moves that merge two gap blocks into
one, that is, using only moves after which the number of gap blocks is unchanged (these moves always have an
inverse). For `AA` / `AAAA` it gives two classes, {`==II`, `=II=`, `II==`} and {`=I=I`, `I=I=`, `I==I`}. The number
of classes of this variant is reported next to the main definition as `n_class_nomerge`; it is **not** a column of
the output file of section 7 and no implementation has to compute it to agree with the vectors.

The **representative** of a class is its smallest member when `ops` strings are compared character by character
with the order `I < D < X < =`.

## 6. Quantities per read

- `n_opt`, `overflow` (0 or 1), `n_class`.
- Window events. The window is the reference positions 13 up to but not including 58 (0-based; a 74-nt
  reference has 45 window positions). For a given alignment, the *window events* are the events of its event list
  that satisfy:
  - `('X', i, q)`: `13 <= i < 58`;
  - `('D', i, s)`: the deleted reference positions `i` to `i + len(s) - 1` include a window position, that is
    `i < 58` and `i + len(s) > 13` (until round 26 only `i` was tested);
  - `('I', i, s)`: `lo <= i <= hi`, where `(lo, hi)` is an insertion range, inclusive at both ends.
  An event is kept or left out as a whole; it is not cut at the window end.
- The four counts below look at the representatives only. They measure how many different window-event lists the
  **classes** have, not how much the alignments **inside** a class differ; section 9 looks at every alignment.
- For each of four insertion ranges, count the number of **distinct** window-event lists among the
  representatives of all classes (two lists are the same if they are equal as ordered lists of events):

  | column | insertion range (lo, hi) |
  |---|---|
  | `n_class_window` | (13, 58) |
  | `n_class_window_internal` | (14, 57) |
  | `n_class_window_start` | (13, 57) |
  | `n_class_window_end` | (14, 58) |

  There is no special case for short references: the window events follow from the rules above. They are empty
  for every alignment, and the four counts are 1, only when the reference has fewer than 13 bases (a reference of
  13 bases can have an insertion at place 13, which is inside every range of the table). An earlier version of
  this text said "shorter than 58"; that was wrong (GPT, round 25).
- Two further sensitivities are computed by the pipeline report and are **not** columns of the output file of
  section 7: `n_class_window_start_only` with the insertion range (13, 13) and `n_class_window_end_only` with the
  insertion range (58, 58). `X` and `D` events follow the main window rule in both.
- The representative of every class (section 5), as an `ops` string.

## 7. Output file

Tab-separated, one header line, then one line per input line in the input order, each line ending with a newline.
Header:

```
id	n_opt	overflow	n_class	n_class_window	n_class_window_internal	n_class_window_start	n_class_window_end	representatives
```

For a read that is not an overflow: the id, `n_opt`, `0`, `n_class`, the four window counts, and the
representatives of all classes **sorted as plain strings in ASCII order** (so `=` sorts before `D`, `D` before
`I`, `I` before `X`; this is not the order of section 5) and joined with `|`.

Worked example of the line format and of the order of the representatives, not in the vector file: reference `AT`,
read `TA` gives three classes, each with one alignment, and the line `id`, `3`, `0`, `3`, `1`, `1`, `1`, `1`,
`D=I|I=D|XX` (all separated by tabs; the order `=` < `D` < `I` < `X` is the ASCII order). Reference `AA`, read
`AAAA` gives `id`, `6`, `0`, `1`, `1`, `1`, `1`, `1`, `II==`.

For an overflow read: the id, `n_opt`, `1`, and six empty fields (the remaining six columns are empty, so the line
ends with six tab characters after the `1`).

## 8. Notes for the reviewer

- Several `ops` strings can describe the same base pairing; they are different alignments here.
- Optimal alignments are many for repeats: counting by dynamic programming first, enumerating only when
  `n_opt <= 64`, is enough.
- A class label is a representation of an equivalence class of alignments of two strings. It is **not** the place
  where a molecular event happened, and two different classes are not proof of two different events (GPT,
  round 24). The wording "alignments that differ only in the place of a gap" is **not** accurate: merge moves link
  alignments with different numbers of gap blocks (section 5, GPT round 25).

## 9. Boundary report (all optimal alignments)

A representative is a name for a class, not the place of an event: in a repeat, some members of one class can have
an edit inside the window and others outside it. This second output looks at **all** optimal alignments of a read.
It does not change the classes, usability, or the file of section 7.

For one alignment let its *window events* be those of section 6 with the insertion range (13, 58), and its
*weight* the number of columns of `ops` that edit a window unit, with `i` as in section 4 taken before the column:
`X` columns with `13 <= i < 58`, `D` columns with `13 <= i < 58`, and `I` columns with `13 <= i <= 58`.

Output: tab-separated, one header line, one line per input line in input order, each ending with a newline.

```
id	overflow	n_window_lists	events_min	events_max	w_min	w_max	touch_any	touch_all	boundary_sensitive
```

- `overflow`: 1 when `n_opt` is larger than 64; the eight following fields are then empty.
- `n_window_lists`: number of distinct window-event lists over all optimal alignments.
- `events_min`, `events_max`: smallest and largest number of window events in one alignment.
- `w_min`, `w_max`: smallest and largest weight over all optimal alignments.
- `touch_any`: 1 if at least one optimal alignment has a window event, else 0. `touch_all`: 1 if every one does.
- `boundary_sensitive`: 1 if some class holds two alignments of different weight, else 0. Moving a gap block
  inside the window, or merging two blocks inside it, does not change the weight; only an edit that crosses a
  window end does.
