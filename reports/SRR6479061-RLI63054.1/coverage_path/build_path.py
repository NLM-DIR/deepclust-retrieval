#!/usr/bin/env python3
"""Extract a coverage-prioritized, non-repeating path from a GFA graph."""
import argparse
from collections import defaultdict
from pathlib import Path


def opposite(node):
    return node[0], '-' if node[1] == '+' else '+'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--gfa', required=True)
    parser.add_argument('--start', required=True, help='oriented node, e.g. 162+')
    parser.add_argument('--end', required=True, help='oriented node, e.g. 665+')
    parser.add_argument('--fasta', required=True)
    parser.add_argument('--name', required=True, help='FASTA record identifier')
    parser.add_argument('--source-path-gfa', help='optional GFA of the selected original segments')
    args = parser.parse_args()
    seq, depth, links = {}, {}, defaultdict(list)
    for line in Path(args.gfa).read_text().splitlines():
        fields = line.split('\t')
        if fields[0] == 'S':
            tags = [x[5:] for x in fields[3:] if x.startswith('DP:f:')]
            if len(tags) != 1 or fields[2] == '*':
                raise ValueError('Missing depth or sequence for segment ' + fields[1])
            seq[fields[1]], depth[fields[1]] = fields[2].upper(), float(tags[0])
        elif fields[0] == 'L':
            a, b = (fields[1], fields[2]), (fields[3], fields[4])
            cigar = fields[5]
            if not cigar.endswith('M') or not cigar[:-1].isdigit():
                raise ValueError('Unsupported overlap ' + cigar)
            n = int(cigar[:-1])
            links[a].append((b, n))
            links[opposite(b)].append((opposite(a), n))
    start, end = (args.start[:-1], args.start[-1]), (args.end[:-1], args.end[-1])
    if any(x[1] not in '+-' or x[0] not in seq for x in (start, end)):
        raise ValueError('Invalid start or end node')
    # Depth-first search tries higher-depth neighbors first; backtracking is
    # allowed only when the chosen branch cannot reach the requested end.
    def reachable(node, blocked):
        todo, seen = [node], set()
        while todo:
            current = todo.pop()
            if current == end: return True
            if current in seen or current[0] in blocked: continue
            seen.add(current)
            todo.extend(n for n, _ in links[current])
        return False

    def profile(node, blocked, remaining=16):
        if not remaining or node == end: return ()
        blocked = blocked | {node[0]}
        viable = [n for n, _ in links[node] if n[0] not in blocked and reachable(n, blocked)]
        if not viable: return ()
        best = max(depth[n[0]] for n in viable)
        return (best,) + max(profile(n, blocked, remaining-1) for n in viable if depth[n[0]] == best)

    def ordered(node, blocked):
        choices = [(n, ov) for n, ov in links[node] if n[0] not in blocked]
        grouped = defaultdict(list)
        for item in choices: grouped[depth[item[0][0]]].append(item)
        result = []
        for score in sorted(grouped, reverse=True):
            items = grouped[score]
            if len(items) > 1:
                items = [item for item in items if reachable(item[0], blocked)]
                if len(items) > 1:
                    ranked = [(profile(n, blocked), (n, ov)) for n, ov in items]
                    if len({x[0] for x in ranked}) != len(ranked):
                        raise ValueError('Coverage still tied after looking ahead from ' + str(node))
                    items = [item for _, item in sorted(ranked, reverse=True)]
            result.extend(items)
        return iter(result)

    path, used, overlaps = [start], {start[0]}, []
    iters = [ordered(start, used)]
    while iters and path[-1] != end:
        try:
            node, overlap = next(iters[-1])
        except StopIteration:
            used.remove(path.pop()[0]); iters.pop()
            if overlaps: overlaps.pop()
            continue
        if node[0] in used:
            continue
        path.append(node); used.add(node[0]); overlaps.append(overlap)
        iters.append(ordered(node, used))
    if not path or path[-1] != end:
        raise ValueError('No non-repeating path connects the selected ends')
    table = str.maketrans('ACGTN', 'TGCAN')
    def orient(node):
        s = seq[node[0]]
        return s if node[1] == '+' else s.translate(table)[::-1]
    assembled = orient(path[0])
    for node, overlap in zip(path[1:], overlaps):
        s = orient(node)
        if overlap and assembled[-overlap:] != s[:overlap]:
            raise ValueError('Sequence mismatch at segment ' + node[0])
        assembled += s[overlap:]
    with open(args.fasta, 'w') as f:
        f.write('>' + args.name + '\n')
        for i in range(0, len(assembled), 80): f.write(assembled[i:i+80] + '\n')
    if args.source_path_gfa:
        with open(args.source_path_gfa, 'w') as f:
            f.write('H\tVN:Z:1.0\n')
            for node in path:
                f.write(f'S\t{node[0]}\t{seq[node[0]]}\tDP:f:{depth[node[0]]}\n')
            for a, b, n in zip(path, path[1:], overlaps):
                f.write(f'L\t{a[0]}\t{a[1]}\t{b[0]}\t{b[1]}\t{n}M\n')
            f.write('P\tcoverage_path\t' + ','.join(n+s for n, s in path) + '\t*\n')
    print('selected segments:', len(path), 'nucleotides:', len(assembled))
    print('minimum node depth:', min(depth[node[0]] for node in path))


if __name__ == '__main__':
    main()
