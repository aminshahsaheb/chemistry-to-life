"""How much of GPT's statistic code is the repository's. Parses both files; runs neither.

    python3 -I shared_code.py HIS.py REPO.py [HIS_NAME=REPO_NAME ...]

Functions of the same name are compared, and the pairs named on the command line. Lines are compared after the
docstring is dropped and each line is normalised by the parser; a renamed variable therefore counts as a different line,
so the counts are a lower bound of what was taken over.
"""
import ast, difflib, sys


def functions(path):
    tree = ast.parse(open(path, encoding="utf-8").read())
    out = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            body = node.body[1:] if node.body and isinstance(node.body[0], ast.Expr) and \
                isinstance(node.body[0].value, ast.Constant) else node.body
            out[node.name] = ([a.arg for a in node.args.args],
                              "\n".join(ast.unparse(s) for s in body).splitlines())
    return out


his, mine = functions(sys.argv[1]), functions(sys.argv[2])
pairs = [(n, n) for n in sorted(set(his) & set(mine))] + [tuple(a.split("=")) for a in sys.argv[3:]]
for name, other in pairs:
    (a1, b1), (a2, b2) = his[name], mine[other]
    same = sum(m.size for m in difflib.SequenceMatcher(None, [x.strip() for x in b1], [x.strip() for x in b2],
                                                       autojunk=False).get_matching_blocks())
    print(f"{name if name == other else name + ' = ' + other:34s} parameters {'same' if a1 == a2 else 'differ'}; "
          f"{same} of {len(b1)} code lines of his are lines of the repository function ({len(b2)} lines)")
