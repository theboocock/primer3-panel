"""TSV on stdin, TSV on stdout.

Input columns: amplicon_id, template, target_start, target_len.
Output: one row per candidate pair, with the header primer3_panel.COLS.

A separate process rather than a library call because the usual caller is R, and
primer3-py is a compiled extension with no R binding.
"""

from __future__ import annotations

import sys

from . import COLS, design


def main(argv: list[str] | None = None) -> int:
    rows = [l.rstrip('\n').split('\t') for l in sys.stdin if l.strip()]
    if not rows:
        sys.stderr.write("primer3-panel: empty input\n")
        return 1

    hdr, rows = rows[0], rows[1:]
    ix = {c: i for i, c in enumerate(hdr)}
    missing = [c for c in ('amplicon_id', 'template', 'target_start', 'target_len')
               if c not in ix]
    if missing:
        sys.stderr.write("primer3-panel: input is missing column(s): "
                         + ", ".join(missing) + "\n")
        return 1

    out = [COLS]
    for r in rows:
        out.extend(design(r[ix['amplicon_id']], r[ix['template']],
                          int(r[ix['target_start']]), int(r[ix['target_len']])))
    sys.stdout.write('\n'.join('\t'.join(x) for x in out) + '\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
