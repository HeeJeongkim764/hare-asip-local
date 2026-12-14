"""Newick 읽기/가지치기/쓰기, 거리 기반 NJ, 외군 뿌리 내리기, 블록 부트스트랩 지지도.

주의: 여기의 NJ 나무는 '개체 수준 유전자형 거리' 나무다. phasing 없이 만든 것이므로
대립유전자(haplotype) 계통수라고 부르지 않는다. 최종 국소 계통수는 서버에서 IQ-TREE2로
(PHYLIP 파일 자동 생성) 다시 추정한다.
"""
from __future__ import annotations

import re

import numpy as np


class Node:
    def __init__(self, name="", length=None, children=None, label=""):
        self.name, self.length, self.label = name, length, label
        self.children = children or []

    def is_tip(self):
        return not self.children

    def tips(self):
        return [self.name] if self.is_tip() else [t for c in self.children for t in c.tips()]

    @property
    def support(self):
        try:
            return float(self.label)
        except (TypeError, ValueError):
            return None


def parse_newick(text):
    text = re.sub(r"\[[^\]]*\]", "", text.strip())  # [] 주석 제거
    text = text.rstrip(";").strip()
    i = 0

    def read_label():
        nonlocal i
        if i < len(text) and text[i] in "'\"":
            q = text[i]
            j = text.index(q, i + 1)
            lab = text[i + 1:j]
            i = j + 1
            return lab
        j = i
        while j < len(text) and text[j] not in ",():;":
            j += 1
        lab = text[i:j].strip()
        i = j
        return lab

    def read_length():
        nonlocal i
        if i < len(text) and text[i] == ":":
            i += 1
            j = i
            while j < len(text) and text[j] not in ",();":
                j += 1
            val = text[i:j].strip()
            i = j
            try:
                return float(val)
            except ValueError:
                return None
        return None

    def node():
        nonlocal i
        if text[i] == "(":
            i += 1
            kids = [node()]
            while text[i] == ",":
                i += 1
                kids.append(node())
            if text[i] != ")":
                raise ValueError(f"Newick 괄호 오류 (위치 {i})")
            i += 1
            lab = read_label()
            return Node(label=lab, length=read_length(), children=kids)
        name = read_label()
        return Node(name=name, length=read_length())

    root = node()
    return root


def to_newick(n, support=True):
    def rec(x):
        if x.is_tip():
            s = x.name
        else:
            s = "(" + ",".join(rec(c) for c in x.children) + ")"
            if support and x.label:
                s += str(x.label)
        if x.length is not None:
            s += f":{x.length:.6g}"
        return s
    return rec(n) + ";"


def prune(n, keep):
    """keep에 없는 tip을 지우고 자식 하나만 남은 노드를 접는다."""
    keep = set(keep)

    def rec(x):
        if x.is_tip():
            return x if x.name in keep else None
        kids = [k for k in (rec(c) for c in x.children) if k is not None]
        if not kids:
            return None
        if len(kids) == 1:
            k = kids[0]
            if x.length is not None and k.length is not None:
                k.length += x.length
            return k
        x.children = kids
        return x
    out = rec(n)
    if out is None:
        raise ValueError("남는 taxon이 없습니다")
    return out


def rename(n, mapping):
    if n.is_tip():
        n.name = mapping.get(n.name, n.name)
    for c in n.children:
        rename(c, mapping)
    return n


def neighbor_joining(dist, names):
    """표준 NJ. 결과는 무뿌리 인접 리스트 {node: {nbr: length}}, tip은 0..n-1."""
    d = np.array(dist, float)
    n = len(names)
    if n < 3:
        raise ValueError("NJ에는 3개 이상 taxon이 필요합니다")
    active = list(range(n))
    adj = {i: {} for i in range(n)}
    nxt = n
    D = {(a, b): d[a, b] for a in range(n) for b in range(n)}
    while len(active) > 3:
        r = len(active)
        tot = {a: sum(D[a, b] for b in active if b != a) for a in active}
        best, bi, bj = None, None, None
        for x in range(r):
            for y in range(x + 1, r):
                a, b = active[x], active[y]
                q = (r - 2) * D[a, b] - tot[a] - tot[b]
                if best is None or q < best:
                    best, bi, bj = q, a, b
        la = 0.5 * D[bi, bj] + (tot[bi] - tot[bj]) / (2 * (r - 2))
        lb = D[bi, bj] - la
        u = nxt
        nxt += 1
        adj[u] = {bi: max(la, 0.0), bj: max(lb, 0.0)}
        adj[bi][u] = max(la, 0.0)
        adj[bj][u] = max(lb, 0.0)
        for k in active:
            if k not in (bi, bj):
                D[u, k] = D[k, u] = 0.5 * (D[bi, k] + D[bj, k] - D[bi, bj])
        D[u, u] = 0.0
        active = [k for k in active if k not in (bi, bj)] + [u]
    a, b, c = active
    u = nxt
    la = 0.5 * (D[a, b] + D[a, c] - D[b, c])
    lb = D[a, b] - la
    lc = D[a, c] - la
    adj[u] = {a: max(la, 0), b: max(lb, 0), c: max(lc, 0)}
    for k, l in adj[u].items():
        adj[k][u] = l
    return adj


def root_adjacency(adj, names, outgroup):
    """외군 tip의 가지 중간에 뿌리를 둔 Node 트리."""
    og = names.index(outgroup)
    (nbr, length), = adj[og].items()

    def build(node, parent, blen):
        kids = [build(k, node, l) for k, l in adj[node].items() if k != parent]
        if not kids:
            return Node(name=names[node], length=blen)
        return Node(length=blen, children=kids)
    root = Node(children=[Node(name=outgroup, length=length / 2), build(nbr, og, length / 2)])
    return root


def clades(n):
    """뿌리 있는 트리의 내부 clade(tip 이름 frozenset) 목록. 뿌리 전체와 tip 하나짜리는 제외."""
    allt = frozenset(n.tips())
    out = []

    def rec(x):
        if x.is_tip():
            return frozenset([x.name])
        s = frozenset().union(*[rec(c) for c in x.children])
        if 1 < len(s) < len(allt):
            out.append((x, s))
        return s
    rec(n)
    return out


def nj_tree_with_support(Dblk, Cblk, names, outgroup, n_boot=200, seed=1):
    """블록별 거리 합으로 NJ 트리 + 블록 부트스트랩 clade 지지도(%)."""
    def dist_from(w):
        Dsum = np.tensordot(w, Dblk, axes=1)
        Csum = np.tensordot(w, Cblk, axes=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            d = Dsum / Csum
        if np.isnan(d[~np.eye(len(names), dtype=bool)]).any():
            return None
        np.fill_diagonal(d, 0)
        return d

    nb = Dblk.shape[0]
    d0 = dist_from(np.ones(nb))
    if d0 is None:
        raise ValueError("공통으로 호출된 위치가 없는 개체 쌍이 있습니다")
    tree = root_adjacency(neighbor_joining(d0, names), names, outgroup)
    main = clades(tree)
    rng = np.random.default_rng(seed)
    hits = np.zeros(len(main))
    done = 0
    for _ in range(n_boot):
        w = rng.multinomial(nb, np.ones(nb) / nb).astype(float)
        d = dist_from(w)
        if d is None:
            continue
        bt = root_adjacency(neighbor_joining(d, names), names, outgroup)
        bset = {s for _, s in clades(bt)}
        hits += [s in bset for _, s in main]
        done += 1
    for (node, s), h in zip(main, hits):
        node.label = f"{100 * h / done:.0f}" if done else ""
    return tree, d0, done


def reroot(tree, outgroup):
    """무뿌리로 쓰인 종 계통수(예: ASTRAL)를 외군 가지에서 다시 뿌리 내린다.
    내부 노드 label(지지도)은 '가지'의 속성으로 옮겨 다닌다."""
    if outgroup not in tree.tips():
        raise ValueError(f"외군 {outgroup}이(가) 나무에 없음")
    nodes, adj, edge = [], {}, {}

    def build(x, parent):
        i = len(nodes)
        nodes.append(x)
        adj[i] = []
        if parent is not None:
            adj[i].append(parent)
            adj[parent].append(i)
            edge[frozenset((i, parent))] = (x.length, x.label if not x.is_tip() else "")
        for c in x.children:
            build(c, i)
    build(tree, None)
    if len(adj[0]) == 2:  # 이분 뿌리 → 가지 하나로 합침
        a, b = adj[0]
        la, sa = edge.pop(frozenset((0, a)))
        lb, sb = edge.pop(frozenset((0, b)))
        adj[a].remove(0)
        adj[b].remove(0)
        adj[a].append(b)
        adj[b].append(a)
        tot = None if la is None and lb is None else (la or 0) + (lb or 0)
        edge[frozenset((a, b))] = (tot, sa or sb)
        adj[0] = []
    og = next(i for i, x in enumerate(nodes) if x.is_tip() and x.name == outgroup)
    nbr = adj[og][0]
    length, _ = edge[frozenset((og, nbr))]

    def make(i, parent):
        kids = [make(k, i) for k in adj[i] if k != parent]
        ln, lab = edge[frozenset((i, parent))]
        if not kids:
            return Node(name=nodes[i].name, length=ln)
        return Node(length=ln, label=lab, children=kids)
    half = None if length is None else length / 2
    inner = make(nbr, og)
    inner.length = half
    return Node(children=[Node(name=outgroup, length=half), inner])


def layout(n, use_lengths=False):
    """그리기용 좌표: 각 노드 (x, y). tip은 y=0..k-1, x는 깊이."""
    coords = {}
    tips = []

    def depth(x, d):
        step = (x.length or 0.0) if use_lengths else 1.0
        xx = d + (step if x is not n else 0.0)
        if x.is_tip():
            coords[id(x)] = [xx, len(tips)]
            tips.append(x)
        else:
            for c in x.children:
                depth(c, xx)
            ys = [coords[id(c)][1] for c in x.children]
            coords[id(x)] = [xx, (min(ys) + max(ys)) / 2]
    depth(n, 0.0)
    if not use_lengths:  # cladogram: tip을 오른쪽 끝에 정렬
        maxx = max(coords[id(t)][0] for t in tips)
        for t in tips:
            coords[id(t)][0] = maxx
    return coords, tips
