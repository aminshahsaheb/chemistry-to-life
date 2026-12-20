# Alignment classes for S2: specification for an independent implementation

Status: written in round 25 (2026-12-20) from PREREG v0.7 section 3 so that a second implementation can be
written from this text and the input vectors alone. It defines what must be computed; it says nothing about
how. It deliberately contains no code and no expected output.

## 1. Task

For every line of a tab-separated input file with the columns `id`, `reference`, `read` (header line first),
compute the quantities of section 6 and write them to a tab-separated output file (section 7).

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
`n_class` is the number of classes.

The **representative** of a class is its smallest member when `ops` strings are compared character by character
with the order `I < D < X < =`.

## 6. Quantities per read

- `n_opt`, `overflow` (0 or 1), `n_class`.
- Window events. The window is the reference positions 13 up to but not including 58 (0-based; a 74-nt
  reference has 45 window positions). For a given representative, the *window events* are the events of its event list that satisfy: for `X` and `D`
  events, `13 <= i < 58` (decided by the value of `i` of the event, that is the start of a deletion block);
  for `I` events, `lo <= i <= hi`, where `(lo, hi)` is an insertion range, inclusive at both ends.
- For each of four insertion ranges, count the number of **distinct** window-event lists among the
  representatives of all classes (two lists are the same if they are equal as ordered lists of events):

  | column | insertion range (lo, hi) |
  |---|---|
  | `n_class_window` | (13, 58) |
  | `n_class_window_internal` | (14, 57) |
  | `n_class_window_start` | (13, 57) |
  | `n_class_window_end` | (14, 58) |

  For references shorter than 58 bases the window events of every alignment are empty, so these four counts are 1.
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

For an overflow read: the id, `n_opt`, `1`, and six empty fields (the remaining six columns are empty, so the line
ends with six tab characters after the `1`).

## 8. Notes for the reviewer

- Several `ops` strings can describe the same base pairing; they are different alignments here.
- Optimal alignments are many for repeats: counting by dynamic programming first, enumerating only when
  `n_opt <= 64`, is enough.
- A class label is a representation of an equivalence class of alignments of two strings. It is **not** the place
  where a molecular event happened, and two different classes are not proof of two different events (GPT,
  round 24).
