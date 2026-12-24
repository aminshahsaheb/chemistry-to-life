#!/usr/bin/env python3
"""Independent, standard-library implementation of ALIGNMENT_SPEC.md section 9.

Usage:
    python3 -I round28_boundary_report_independent.py INPUT.tsv OUTPUT.tsv

INPUT.tsv follows section 1 of ALIGNMENT_SPEC.md. OUTPUT.tsv follows section 9.
The script does not import the repository or any third-party package. It reports
SHA-256 hashes and a compact run record as JSON on stdout after a successful run.
"""

import argparse
import hashlib
import json
import os
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

LIMIT = 64
WINDOW = (13, 58)  # 0-based reference coordinates; insertion places are inclusive.
HEADER_IN = "id\treference\tread"
HEADER_OUT = (
    "id\toverflow\tn_window_lists\tevents_min\tevents_max\t"
    "w_min\tw_max\ttouch_any\ttouch_all\tboundary_sensitive"
)


class InputError(ValueError):
    pass


def _line_error(line_number, message):
    raise InputError(f"line {line_number}: {message}")


def read_vectors(path):
    """Strictly read the three-column UTF-8/TSV contract in ALIGNMENT_SPEC section 1."""
    raw = Path(path).read_bytes()
    if raw.startswith(b"\xef\xbb\xbf"):
        _line_error(1, "UTF-8 byte-order mark is not allowed")
    try:
        text = raw.decode("utf-8", errors="strict")
    except UnicodeDecodeError as exc:
        line_number = raw[:exc.start].count(b"\n") + 1
        _line_error(line_number, "input is not valid UTF-8")

    if "\r" in text:
        line_number = text[:text.index("\r")].count("\n") + 1
        _line_error(line_number, "carriage return is not allowed")

    lines = text.split("\n")
    if text.endswith("\n"):
        lines.pop()  # The final newline terminates the last record; it is not an empty row.
    if not lines or lines[0] != HEADER_IN:
        _line_error(1, f"header must be exactly {HEADER_IN!r}")

    vectors = []
    seen_ids = set()
    for line_number, line in enumerate(lines[1:], start=2):
        if line == "":
            _line_error(line_number, "empty line is not allowed")
        fields = line.split("\t")
        if len(fields) != 3:
            _line_error(line_number, "expected exactly three tab-separated fields")
        identifier, reference, read = fields
        if not identifier:
            _line_error(line_number, "identifier must not be empty")
        if identifier in seen_ids:
            _line_error(line_number, f"duplicate identifier {identifier!r}")
        seen_ids.add(identifier)
        if not reference or any(base not in "ACGT" for base in reference):
            _line_error(line_number, "reference must be a non-empty A/C/G/T string")
        if not read or any(base not in "ACGT" for base in read):
            _line_error(line_number, "read must be a non-empty A/C/G/T string")
        vectors.append((identifier, reference, read))
    return raw, vectors


def optimum(reference, read):
    """Return the exact edit cost, exact number of optimal ops strings, and DP cost matrix."""
    n, m = len(reference), len(read)
    cost = [[0] * (m + 1) for _ in range(n + 1)]
    count = [[1] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        cost[i][0], count[i][0] = i, 1
    for j in range(m + 1):
        cost[0][j], count[0][j] = j, 1
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            candidates = (
                (cost[i - 1][j - 1] + (reference[i - 1] != read[j - 1]), count[i - 1][j - 1]),
                (cost[i - 1][j] + 1, count[i - 1][j]),
                (cost[i][j - 1] + 1, count[i][j - 1]),
            )
            best = min(item[0] for item in candidates)
            cost[i][j] = best
            count[i][j] = sum(item[1] for item in candidates if item[0] == best)
    return cost[n][m], count[n][m], cost


def optimal_alignments(reference, read, cost_matrix):
    """Enumerate all optimal ops strings; callers must check the exact count <= LIMIT first."""
    out = []

    def backtrack(i, j, reverse_ops):
        if i == 0 and j == 0:
            out.append("".join(reversed(reverse_ops)))
            return
        if i > 0 and j > 0:
            diagonal = cost_matrix[i - 1][j - 1] + (reference[i - 1] != read[j - 1])
            if diagonal == cost_matrix[i][j]:
                op = "=" if reference[i - 1] == read[j - 1] else "X"
                backtrack(i - 1, j - 1, reverse_ops + [op])
        if i > 0 and cost_matrix[i - 1][j] + 1 == cost_matrix[i][j]:
            backtrack(i - 1, j, reverse_ops + ["D"])
        if j > 0 and cost_matrix[i][j - 1] + 1 == cost_matrix[i][j]:
            backtrack(i, j - 1, reverse_ops + ["I"])

    backtrack(len(reference), len(read), [])
    return out


def alignment_events(reference, read, ops):
    """Return ordered X/D/I events, with gap runs represented as single events."""
    result = []
    i = j = p = 0
    while p < len(ops):
        op = ops[p]
        if op == "=":
            i += 1
            j += 1
            p += 1
        elif op == "X":
            result.append(("X", i, read[j]))
            i += 1
            j += 1
            p += 1
        else:
            q = p
            while q < len(ops) and ops[q] == op:
                q += 1
            length = q - p
            if op == "D":
                result.append(("D", i, reference[i:i + length]))
                i += length
            else:
                result.append(("I", i, read[j:j + length]))
                j += length
            p = q
    return tuple(result)


def window_events(events):
    """Apply section 6's main window-event rule (whole events; insertion places 13..58 inclusive)."""
    lo, hi = WINDOW
    kept = []
    for kind, i, bases in events:
        if kind == "X":
            keep = lo <= i < hi
        elif kind == "D":
            keep = i < hi and i + len(bases) > lo
        else:  # insertion
            keep = lo <= i <= hi
        if keep:
            kept.append((kind, i, bases))
    return tuple(kept)


def window_weight(ops):
    """Count edited ops columns whose reference coordinate/place belongs to the window (section 9)."""
    lo, hi = WINDOW
    weight = 0
    i = j = 0
    for op in ops:
        if op == "=":
            i += 1
            j += 1
        elif op == "X":
            if lo <= i < hi:
                weight += 1
            i += 1
            j += 1
        elif op == "D":
            if lo <= i < hi:
                weight += 1
            i += 1
        elif op == "I":
            if lo <= i <= hi:
                weight += 1
            j += 1
        else:
            raise AssertionError(f"unexpected ops character: {op!r}")
    return weight


def gap_runs(ops):
    """Return (start, end, kind) for each maximal insertion/deletion block."""
    result = []
    p = 0
    while p < len(ops):
        if ops[p] in "ID":
            q = p
            while q < len(ops) and ops[q] == ops[p]:
                q += 1
            result.append((p, q, ops[p]))
            p = q
        else:
            p += 1
    return result


def consumed_before(ops, upto):
    prefix = ops[:upto]
    reference_bases = sum(op in "=XD" for op in prefix)
    read_bases = sum(op in "=XI" for op in prefix)
    return reference_bases, read_bases


def shift_block(reference, read, ops, run, direction):
    """Shift one whole gap block by one column if the aligned strings remain identical."""
    start, end, kind = run
    length = end - start
    ref_pos, read_pos = consumed_before(ops, start)

    if direction < 0:
        if start == 0 or ops[start - 1] != "=":
            return None
        match_base = reference[ref_pos - 1] if kind == "D" else read[read_pos - 1]
        last_block_base = reference[ref_pos + length - 1] if kind == "D" else read[read_pos + length - 1]
        if match_base != last_block_base:
            return None
        return ops[:start - 1] + ops[start:end] + "=" + ops[end:]

    if end >= len(ops) or ops[end] != "=":
        return None
    match_base = reference[ref_pos + length] if kind == "D" else read[read_pos + length]
    first_block_base = reference[ref_pos] if kind == "D" else read[read_pos]
    if match_base != first_block_base:
        return None
    return ops[:start] + "=" + ops[start:end] + ops[end + 1:]


def neighbours(reference, read, ops):
    result = []
    for run in gap_runs(ops):
        for direction in (-1, 1):
            shifted = shift_block(reference, read, ops, run, direction)
            if shifted is not None:
                result.append(shifted)
    return result


def shift_classes(reference, read, alignments):
    """Connected components of the undirected one-column gap-block-shift graph."""
    parent = {ops: ops for ops in alignments}

    def find(item):
        while parent[item] != item:
            parent[item] = parent[parent[item]]
            item = parent[item]
        return item

    for ops in alignments:
        for adjacent in neighbours(reference, read, ops):
            if adjacent not in parent:
                raise RuntimeError("a permitted gap-block shift left the set of optimal alignments")
            root_a = find(ops)
            root_b = find(adjacent)
            if root_a != root_b:
                parent[root_a] = root_b

    components = {}
    for ops in alignments:
        components.setdefault(find(ops), []).append(ops)
    return list(components.values())


def boundary_row(identifier, reference, read):
    _, n_opt, cost_matrix = optimum(reference, read)
    if n_opt > LIMIT:
        return f"{identifier}\t1" + "\t" * 8 + "\n"

    alignments = optimal_alignments(reference, read, cost_matrix)
    if len(alignments) != n_opt:
        raise RuntimeError("dynamic-programming alignment count did not match enumeration")

    event_lists = [window_events(alignment_events(reference, read, ops)) for ops in alignments]
    weights = {ops: window_weight(ops) for ops in alignments}
    components = shift_classes(reference, read, alignments)

    n_window_lists = len(set(event_lists))
    events_min = min(len(items) for items in event_lists)
    events_max = max(len(items) for items in event_lists)
    w_min = min(weights.values())
    w_max = max(weights.values())
    touch_any = int(any(event_lists))
    touch_all = int(all(event_lists))
    boundary_sensitive = int(any(len({weights[ops] for ops in component}) > 1 for component in components))

    values = (identifier, 0, n_window_lists, events_min, events_max, w_min, w_max,
              touch_any, touch_all, boundary_sensitive)
    return "\t".join(str(value) for value in values) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description="Independent ALIGNMENT_SPEC section 9 boundary report")
    parser.add_argument("input", help="strict id/reference/read TSV")
    parser.add_argument("output", help="section 9 TSV output; must differ from input")
    args = parser.parse_args(argv)

    input_path = Path(args.input).expanduser().resolve(strict=True)
    output_path = Path(args.output).expanduser().resolve(strict=False)
    if input_path == output_path or (output_path.exists() and os.path.samefile(input_path, output_path)):
        parser.error("output path must not be the input file")
    if not output_path.parent.is_dir():
        parser.error("output directory must already exist")

    input_bytes, vectors = read_vectors(input_path)
    input_sha256 = hashlib.sha256(input_bytes).hexdigest()
    script_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

    fd, temporary_name = tempfile.mkstemp(prefix="." + output_path.name + ".", suffix=".tmp",
                                          dir=str(output_path.parent))
    temporary_path = Path(temporary_name)
    output_digest = hashlib.sha256()
    try:
        with os.fdopen(fd, "wb") as handle:
            header = (HEADER_OUT + "\n").encode("utf-8")
            handle.write(header)
            output_digest.update(header)
            for identifier, reference, read in vectors:
                line = boundary_row(identifier, reference, read).encode("utf-8")
                handle.write(line)
                output_digest.update(line)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary_path, output_path)
    except Exception:
        try:
            temporary_path.unlink()
        except FileNotFoundError:
            pass
        raise

    run_record = {
        "script_sha256": script_sha256,
        "input_sha256": input_sha256,
        "output_sha256": output_digest.hexdigest(),
        "records": len(vectors),
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    print(json.dumps(run_record, sort_keys=True))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except InputError as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(2)
