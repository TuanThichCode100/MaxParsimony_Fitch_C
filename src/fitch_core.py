"""Core Maximum Parsimony & Fitch algorithm module (Python stdlib only).

Shared as the single source of truth by Jupyter Notebook experiments,
automated tests, and the static web app running Python via Pyodide.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations
import json
import re
from typing import Any

GAP_POLICIES = ("STRICT_ACGT", "DROP_GAPS", "GAP_AS_5TH")
STATE_ORDER = ("A", "C", "G", "T", "-")
_STATE_RANK = {ch: idx for idx, ch in enumerate(STATE_ORDER)}
_LABEL_RE = re.compile(r"^[A-Za-z0-9_]+$")
_INF = 10**9


class FitchError(ValueError):
    """Structured domain error carrying a deterministic error code."""

    def __init__(self, code: str, message: str, details: dict[str, Any] | None = None) -> None:
        self.code = code
        self.message = message
        self.details = details or {}
        super().__init__(f"[{code}] {message}")


@dataclass
class Node:
    id: str
    name: str
    is_leaf: bool
    children: list["Node"] = field(default_factory=list)
    branch_length: float | None = None
    parent_id: str | None = None


def _allowed_symbols(gap_policy: str) -> set[str]:
    if gap_policy not in GAP_POLICIES:
        raise FitchError("INVALID_POLICY", f"Unsupported gap policy: {gap_policy}")
    if gap_policy == "STRICT_ACGT":
        return {"A", "C", "G", "T"}
    return {"A", "C", "G", "T", "-"}


def _sort_states(states: set[str] | list[str]) -> list[str]:
    return sorted(states, key=lambda ch: _STATE_RANK[ch])


def parse_fasta_or_dict(raw: str | dict[str, str]) -> dict[str, str]:
    """Parse FASTA text or simple 'LABEL SEQ' lines into a taxon->sequence mapping."""
    if isinstance(raw, dict):
        return {str(k).strip(): str(v).strip() for k, v in raw.items()}

    text = raw.strip()
    if not text:
        return {}

    lines = [ln.strip() for ln in text.replace("\r\n", "\n").replace("\r", "\n").split("\n")]
    lines = [ln for ln in lines if ln]

    if lines[0].startswith(">"):
        seqs: dict[str, str] = {}
        current_label: str | None = None
        chunks: list[str] = []
        for ln in lines:
            if ln.startswith(">"):
                if current_label is not None:
                    seqs[current_label] = "".join(chunks)
                current_label = ln[1:].strip().split()[0] if ln[1:].strip() else ""
                chunks = []
            else:
                chunks.append(ln.replace(" ", ""))
        if current_label is not None:
            seqs[current_label] = "".join(chunks)
        return seqs

    # Fallback: whitespace-separated "LABEL SEQUENCE" lines (as on Slide 3)
    seqs = {}
    for ln in lines:
        parts = ln.split()
        if len(parts) == 1:
            seqs[parts[0]] = ""
        else:
            seqs[parts[0]] = "".join(parts[1:])
    return seqs


def prepare_alignment(
    seqs: dict[str, str], gap_policy: str = "STRICT_ACGT"
) -> tuple[dict[str, str], list[int]]:
    """Validate alignment per Lab11 Slide 9 rules and apply gap policy.

    Returns (filtered_seqs, kept_1based_positions).
    """
    allowed = _allowed_symbols(gap_policy)
    if len(seqs) < 2:
        raise FitchError(
            "TOO_FEW_SEQUENCES",
            f"Cần ít nhất 2 trình tự để xây dựng cây, hiện chỉ có {len(seqs)}.",
        )

    # Steps 2-4 checked in ascending label order, Step 5 (length equality) last.
    for label in sorted(seqs.keys()):
        seq = seqs[label]
        if not label or not _LABEL_RE.match(label):
            raise FitchError(
                "BAD_LABEL",
                f"Nhãn '{label}' không hợp lệ (chỉ cho phép [A-Za-z0-9_]+).",
                {"label": label},
            )
        if len(seq) == 0:
            raise FitchError(
                "EMPTY_SEQUENCE",
                f"Trình tự của nhãn '{label}' đang bị rỗng.",
                {"label": label},
            )
        for pos0, ch in enumerate(seq):
            if ch not in allowed:
                raise FitchError(
                    "INVALID_SYMBOL",
                    f"Ký tự '{ch}' tại nhãn '{label}', vị trí {pos0 + 1} không hợp lệ với policy {gap_policy}.",
                    {"label": label, "site_1based": pos0 + 1, "symbol": ch},
                )

    lengths = {len(s) for s in seqs.values()}
    if len(lengths) != 1:
        raise FitchError(
            "UNEQUAL_LENGTH",
            "Các trình tự chưa có cùng độ dài sau khi gióng hàng.",
            {"lengths": {k: len(v) for k, v in seqs.items()}},
        )

    total_len = next(iter(lengths))
    if gap_policy == "DROP_GAPS":
        kept_indices = [
            idx for idx in range(total_len) if all(seq[idx] != "-" for seq in seqs.values())
        ]
        if not kept_indices:
            raise FitchError(
                "EMPTY_SEQUENCE",
                "Mọi cột đều chứa gap '-' nên không còn vị trí nào sau khi áp dụng DROP_GAPS.",
            )
        filtered = {label: "".join(seq[idx] for idx in kept_indices) for label, seq in seqs.items()}
        return filtered, [idx + 1 for idx in kept_indices]

    return dict(seqs), list(range(1, total_len + 1))


def site_pattern(seqs: dict[str, str], k: int) -> dict[str, str]:
    """Extract 0-based site k as {label: state} sorted by taxon label."""
    if not seqs:
        raise FitchError("TOO_FEW_SEQUENCES", "Tập trình tự đang rỗng.")
    length = len(next(iter(seqs.values())))
    if not isinstance(k, int) or k < 0 or k >= length:
        raise FitchError(
            "BAD_SITE",
            f"Chỉ số vị trí k={k} (vị trí 1-based {k + 1 if isinstance(k, int) else k}) nằm ngoài [0, {length}).",
            {"k": k, "length": length},
        )
    return {label: seqs[label][k] for label in sorted(seqs.keys())}


def classify_site(states: dict[str, str]) -> str:
    """Classify a column into CONSERVED, UNINFORMATIVE, or INFORMATIVE."""
    counts: dict[str, int] = {}
    for st in states.values():
        counts[st] = counts.get(st, 0) + 1
    if len(counts) == 1:
        return "CONSERVED"
    if sum(1 for c in counts.values() if c >= 2) >= 2:
        return "INFORMATIVE"
    return "UNINFORMATIVE"


def parse_newick(newick: str) -> Node:
    """Parse a Newick string (branch lengths ignored after syntax check) into a Node tree."""
    text = newick.strip()
    if not text:
        raise FitchError("BAD_NEWICK", "Chuỗi cây Newick đang rỗng.")
    if text.endswith(";"):
        text = text[:-1].strip()
    if not text or ";" in text:
        raise FitchError("BAD_NEWICK", "Cú pháp dấu chấm phẩy ';' trong Newick không hợp lệ.")

    pos = 0
    n = len(text)
    uid = 0

    def skip_ws() -> None:
        nonlocal pos
        while pos < n and text[pos].isspace():
            pos += 1

    def read_token_until(stop_chars: str) -> str:
        nonlocal pos
        start = pos
        while pos < n and text[pos] not in stop_chars and not text[pos].isspace():
            pos += 1
        return text[start:pos]

    def read_optional_branch_length() -> float | None:
        nonlocal pos
        skip_ws()
        if pos < n and text[pos] == ":":
            pos += 1
            skip_ws()
            raw_num = read_token_until(",();")
            if not raw_num:
                raise FitchError("BAD_NEWICK", "Thiếu giá trị độ dài nhánh sau dấu ':'.")
            try:
                return float(raw_num)
            except ValueError as exc:
                raise FitchError("BAD_NEWICK", f"Độ dài nhánh không phải số hợp lệ: '{raw_num}'.") from exc
        return None

    def parse_subtree() -> Node:
        nonlocal pos, uid
        skip_ws()
        if pos >= n:
            raise FitchError("BAD_NEWICK", "Kết thúc chuỗi Newick đột ngột.")

        if text[pos] == "(":
            pos += 1
            children: list[Node] = []
            while True:
                children.append(parse_subtree())
                skip_ws()
                if pos >= n:
                    raise FitchError("BAD_NEWICK", "Thiếu dấu đóng ngoặc ')' trong Newick.")
                if text[pos] == ",":
                    pos += 1
                    continue
                if text[pos] == ")":
                    pos += 1
                    break
                raise FitchError("BAD_NEWICK", f"Ký tự không mong đợi '{text[pos]}' trong Newick.")
            skip_ws()
            name = read_token_until(",():;")
            bl = read_optional_branch_length()
            uid += 1
            return Node(id=name or f"_n{uid}", name=name, is_leaf=False, children=children, branch_length=bl)

        name = read_token_until(",():;")
        if not name:
            raise FitchError("BAD_NEWICK", "Nhãn lá trong Newick không được để trống.")
        bl = read_optional_branch_length()
        uid += 1
        return Node(id=name, name=name, is_leaf=True, children=[], branch_length=bl)

    root = parse_subtree()
    skip_ws()
    if pos != n:
        raise FitchError("BAD_NEWICK", f"Cú pháp Newick dư thừa bắt đầu từ '{text[pos:]}'.")
    return root


def _walk_dfs(root: Node) -> list[Node]:
    nodes: list[Node] = []
    stack = [root]
    while stack:
        cur = stack.pop()
        nodes.append(cur)
        for ch in reversed(cur.children):
            stack.append(ch)
    return nodes


def check_fitch_tree(root: Node, labels: set[str]) -> None:
    """Validate rooted binary tree, unique valid node names, and leaf label match."""
    all_nodes = _walk_dfs(root)
    for node in all_nodes:
        if not node.is_leaf and len(node.children) != 2:
            raise FitchError(
                "NOT_BINARY",
                f"Nút trong '{node.name or node.id}' có {len(node.children)} con (cây Fitch yêu cầu nhị phân có gốc đúng 2 con/nút).",
                {"node": node.name or node.id, "num_children": len(node.children)},
            )

    seen_names: set[str] = set()
    leaf_names: set[str] = set()
    for node in all_nodes:
        if node.is_leaf:
            if not node.name or not _LABEL_RE.match(node.name) or node.name in seen_names:
                raise FitchError(
                    "BAD_NODE_NAME",
                    f"Tên lá '{node.name}' không hợp lệ hoặc bị trùng lặp.",
                    {"node": node.name},
                )
            seen_names.add(node.name)
            leaf_names.add(node.name)
        elif node.name:
            if not _LABEL_RE.match(node.name) or node.name in seen_names:
                raise FitchError(
                    "BAD_NODE_NAME",
                    f"Tên nút trong '{node.name}' không hợp lệ hoặc bị trùng lặp.",
                    {"node": node.name},
                )
            seen_names.add(node.name)

    if leaf_names != labels:
        missing = sorted(labels - leaf_names)
        extra = sorted(leaf_names - labels)
        raise FitchError(
            "LEAF_MISMATCH",
            f"Tập lá của cây không khớp nhãn dữ liệu (thiếu: {missing}, dư: {extra}).",
            {"missing": missing, "extra": extra},
        )

    # Assign deterministic readable IDs for unnamed internal nodes and populate parent_id.
    auto_idx = 1
    root.parent_id = None
    for node in all_nodes:
        if node.name:
            node.id = node.name
        else:
            if node is root and "R" not in seen_names:
                node.id = "R"
                seen_names.add("R")
            else:
                while f"I{auto_idx}" in seen_names:
                    auto_idx += 1
                node.id = f"I{auto_idx}"
                seen_names.add(node.id)
                auto_idx += 1
    for node in all_nodes:
        for ch in node.children:
            ch.parent_id = node.id


def postorder(root: Node) -> list[Node]:
    order: list[Node] = []

    def visit(node: Node) -> None:
        for ch in node.children:
            visit(ch)
        order.append(node)

    visit(root)
    return order


def preorder(root: Node) -> list[Node]:
    order: list[Node] = []

    def visit(node: Node) -> None:
        order.append(node)
        for ch in node.children:
            visit(ch)

    visit(root)
    return order


def to_annotated_newick(root: Node, assignment: dict[str, str] | None = None) -> str:
    """Serialize tree to Newick, optionally appending reconstructed states."""
    def fmt(node: Node) -> str:
        label = node.id
        if assignment and label in assignment:
            label = f"{label}_{assignment[label]}"
        if node.is_leaf:
            return label
        inner = ",".join(fmt(ch) for ch in node.children)
        return f"({inner}){label}"

    return fmt(root) + ";"


def _run_preorder_pass(
    pre_nodes: list[Node],
    sets: dict[str, set[str]],
    root_state_override: str | None = None,
) -> tuple[dict[str, str], list[dict[str, Any]], list[dict[str, str]]]:
    assignment: dict[str, str] = {}
    steps: list[dict[str, Any]] = []
    mutated_edges: list[dict[str, str]] = []

    for node in pre_nodes:
        s_v = _sort_states(sets[node.id])
        if node.parent_id is None:
            if root_state_override is not None:
                if root_state_override not in sets[node.id]:
                    raise FitchError(
                        "INVALID_SYMBOL",
                        f"Trạng thái gốc '{root_state_override}' không thuộc tập S_root={s_v}.",
                    )
                chosen = root_state_override
                reason = "ROOT_OVERRIDE"
            else:
                chosen = s_v[0]
                reason = "ROOT_MIN"
            assignment[node.id] = chosen
            steps.append(
                {
                    "phase": "PREORDER",
                    "node_id": node.id,
                    "is_leaf": node.is_leaf,
                    "parent_id": None,
                    "parent_state": None,
                    "fitch_set": s_v,
                    "chosen": chosen,
                    "reason": reason,
                    "edge_changed": False,
                }
            )
            continue

        parent_state = assignment[node.parent_id]
        if parent_state in sets[node.id]:
            chosen = parent_state
            reason = "KEEP_PARENT"
        else:
            chosen = s_v[0]
            reason = "MIN_SET"

        changed = chosen != parent_state
        assignment[node.id] = chosen
        if changed:
            mutated_edges.append(
                {"parent_id": node.parent_id, "child_id": node.id, "from": parent_state, "to": chosen}
            )
        steps.append(
            {
                "phase": "PREORDER",
                "node_id": node.id,
                "is_leaf": node.is_leaf,
                "parent_id": node.parent_id,
                "parent_state": parent_state,
                "fitch_set": s_v,
                "chosen": chosen,
                "reason": reason,
                "edge_changed": changed,
            }
        )

    return assignment, steps, mutated_edges


def _enumerate_optimal_ties(
    pre_nodes: list[Node],
    sets: dict[str, set[str]],
    root: Node,
    limit: int = 12,
) -> list[dict[str, Any]]:
    """Enumerate distinct optimal ancestral state assignments (tie-breaks)."""
    solutions: list[dict[str, str]] = []

    def backtrack(idx: int, current: dict[str, str]) -> None:
        if len(solutions) >= limit:
            return
        if idx == len(pre_nodes):
            solutions.append(dict(current))
            return
        node = pre_nodes[idx]
        s_v = _sort_states(sets[node.id])
        if node.parent_id is None:
            choices = s_v
        else:
            p_state = current[node.parent_id]
            choices = [p_state] if p_state in sets[node.id] else s_v
        for ch in choices:
            current[node.id] = ch
            backtrack(idx + 1, current)
            del current[node.id]

    backtrack(0, {})

    alternatives: list[dict[str, Any]] = []
    for idx, assign in enumerate(solutions):
        muts = [
            {
                "parent_id": node.parent_id,
                "child_id": node.id,
                "from": assign[node.parent_id],
                "to": assign[node.id],
            }
            for node in pre_nodes
            if node.parent_id is not None and assign[node.parent_id] != assign[node.id]
        ]
        r_state = assign[root.id]
        alternatives.append(
            {
                "index": idx,
                "label": f"Gốc {root.id} = {r_state}" + (" (Mặc định A<C<G<T)" if idx == 0 else f" (Phương án hòa #{idx + 1})"),
                "root_state": r_state,
                "assignment": assign,
                "mutated_edges": muts,
                "mutated_edges_count": len(muts),
                "annotated_newick": to_annotated_newick(root, assign),
            }
        )
    return alternatives


def fitch_site_trace(
    root: Node,
    leaf_states: dict[str, str],
    gap_policy: str = "STRICT_ACGT",
    root_state_override: str | None = None,
) -> dict[str, Any]:
    """Run 2-pass Fitch algorithm on one site and emit complete step-by-step trace."""
    allowed = _allowed_symbols(gap_policy)
    for label, st in sorted(leaf_states.items()):
        if st not in allowed:
            raise FitchError(
                "INVALID_SYMBOL",
                f"Trạng thái '{st}' tại lá '{label}' không hợp lệ với policy {gap_policy}.",
            )
    check_fitch_tree(root, set(leaf_states.keys()))

    post_nodes = postorder(root)
    pre_nodes = preorder(root)

    sets: dict[str, set[str]] = {}
    post_steps: list[dict[str, Any]] = []
    score = 0
    first_internal_idx = 0
    found_internal = False

    for step_idx, node in enumerate(post_nodes):
        if node.is_leaf:
            sets[node.id] = {leaf_states[node.name]}
            post_steps.append(
                {
                    "step": step_idx,
                    "phase": "POSTORDER",
                    "node_id": node.id,
                    "is_leaf": True,
                    "left_id": None,
                    "right_id": None,
                    "left_set": [],
                    "right_set": [],
                    "operation": "LEAF",
                    "result_set": _sort_states(sets[node.id]),
                    "delta_score": 0,
                    "cumulative_score": score,
                }
            )
        else:
            if not found_internal:
                first_internal_idx = step_idx
                found_internal = True
            left, right = node.children
            inter = sets[left.id] & sets[right.id]
            if inter:
                sets[node.id] = inter
                op = "INTERSECTION"
                delta = 0
            else:
                sets[node.id] = sets[left.id] | sets[right.id]
                op = "UNION"
                delta = 1
                score += 1
            post_steps.append(
                {
                    "step": step_idx,
                    "phase": "POSTORDER",
                    "node_id": node.id,
                    "is_leaf": False,
                    "left_id": left.id,
                    "right_id": right.id,
                    "left_set": _sort_states(sets[left.id]),
                    "right_set": _sort_states(sets[right.id]),
                    "operation": op,
                    "result_set": _sort_states(sets[node.id]),
                    "delta_score": delta,
                    "cumulative_score": score,
                }
            )

    assignment, pre_steps, mutated_edges = _run_preorder_pass(
        pre_nodes, sets, root_state_override=root_state_override
    )

    ties = _enumerate_optimal_ties(pre_nodes, sets, root)
    nodes_meta = [
        {
            "id": n.id,
            "name": n.name,
            "is_leaf": n.is_leaf,
            "children": [c.id for c in n.children],
            "parent_id": n.parent_id,
        }
        for n in pre_nodes
    ]

    return {
        "root_id": root.id,
        "site_class": classify_site(leaf_states),
        "score": score,
        "sets": {nid: _sort_states(s) for nid, s in sets.items()},
        "assignment": assignment,
        "postorder_steps": post_steps,
        "preorder_steps": pre_steps,
        "first_internal_step_index": first_internal_idx,
        "mutated_edges": mutated_edges,
        "mutated_edges_count": len(mutated_edges),
        "tie_alternatives": ties,
        "has_ties": len(ties) > 1,
        "annotated_newick": to_annotated_newick(root, assignment),
        "nodes": nodes_meta,
        "postorder_ids": [n.id for n in post_nodes],
        "preorder_ids": [n.id for n in pre_nodes],
    }


def parsimony_score(
    root: Node, seqs: dict[str, str], gap_policy: str = "STRICT_ACGT"
) -> dict[str, Any]:
    """Compute per-site and total Fitch parsimony score on a rooted binary tree."""
    filtered_seqs, kept_1based = prepare_alignment(seqs, gap_policy=gap_policy)
    check_fitch_tree(root, set(filtered_seqs.keys()))
    orig_len = len(next(iter(seqs.values())))
    kept_set = set(kept_1based)
    dropped_1based = [idx for idx in range(1, orig_len + 1) if idx not in kept_set]

    site_rows: list[dict[str, Any]] = []
    total_score = 0
    lower_bound = 0
    class_counts = {"CONSERVED": 0, "UNINFORMATIVE": 0, "INFORMATIVE": 0}

    for k in range(len(kept_1based)):
        pattern = site_pattern(filtered_seqs, k)
        s_class = classify_site(pattern)
        class_counts[s_class] += 1
        r_k = len(set(pattern.values()))
        lower_bound += r_k - 1
        trace = fitch_site_trace(root, pattern, gap_policy=gap_policy)
        total_score += trace["score"]
        site_rows.append(
            {
                "filtered_index_1based": k + 1,
                "original_site_1based": kept_1based[k],
                "pattern": "".join(pattern[lbl] for lbl in sorted(pattern.keys())),
                "states": pattern,
                "site_class": s_class,
                "distinct_states": r_k,
                "min_possible": r_k - 1,
                "score": trace["score"],
                "has_ties": trace["has_ties"],
            }
        )

    return {
        "total_score": total_score,
        "lower_bound": lower_bound,
        "homoplasy_steps": total_score - lower_bound,
        "num_sites_kept": len(kept_1based),
        "kept_sites_1based": kept_1based,
        "dropped_sites_1based": dropped_1based,
        "class_counts": class_counts,
        "sites": site_rows,
        "gap_policy": gap_policy,
    }


def best_trees(
    trees: dict[str, str], seqs: dict[str, str], gap_policy: str = "STRICT_ACGT"
) -> dict[str, Any]:
    """Score all candidate trees and return (min_score, sorted tied best names)."""
    if not trees:
        raise FitchError("BAD_NEWICK", "Cần ít nhất một cây ứng viên để so sánh.")

    rankings: list[dict[str, Any]] = []
    for name, nwk in trees.items():
        root = parse_newick(nwk)
        res = parsimony_score(root, seqs, gap_policy=gap_policy)
        rankings.append(
            {
                "name": name,
                "newick": nwk,
                "score": res["total_score"],
                "homoplasy_steps": res["homoplasy_steps"],
                "lower_bound": res["lower_bound"],
            }
        )

    rankings.sort(key=lambda item: (item["score"], item["name"]))
    min_score = rankings[0]["score"]
    best_names = sorted(item["name"] for item in rankings if item["score"] == min_score)
    return {
        "min_score": min_score,
        "best_names": best_names,
        "is_unique": len(best_names) == 1,
        "rankings": rankings,
    }


def sankoff_zero_one_score(
    root: Node, seqs: dict[str, str], gap_policy: str = "STRICT_ACGT"
) -> int:
    """Independent Sankoff dynamic programming verifier with uniform 0/1 substitution cost."""
    filtered_seqs, _ = prepare_alignment(seqs, gap_policy=gap_policy)
    check_fitch_tree(root, set(filtered_seqs.keys()))
    alphabet = STATE_ORDER if gap_policy == "GAP_AS_5TH" else ("A", "C", "G", "T")
    post_nodes = postorder(root)
    num_sites = len(next(iter(filtered_seqs.values())))
    total = 0

    for k in range(num_sites):
        pattern = site_pattern(filtered_seqs, k)
        dp: dict[str, dict[str, int]] = {}
        for node in post_nodes:
            if node.is_leaf:
                obs = pattern[node.name]
                dp[node.id] = {s: (0 if s == obs else _INF) for s in alphabet}
            else:
                left, right = node.children
                dp[node.id] = {}
                for s in alphabet:
                    c_left = min(dp[left.id][x] + (0 if x == s else 1) for x in alphabet)
                    c_right = min(dp[right.id][y] + (0 if y == s else 1) for y in alphabet)
                    dp[node.id][s] = c_left + c_right
        total += min(dp[root.id].values())
    return total


def all_rooted_trees_for_5_taxa(labels: list[str]) -> list[tuple[str, str]]:
    """Generate all 15 distinct unrooted 5-leaf topologies as rooted Newick strings."""
    ordered = sorted(labels)
    if len(ordered) != 5:
        raise FitchError("TOO_FEW_SEQUENCES", "Hàm sinh 15 cây yêu cầu đúng 5 nhãn taxon.")
    taxa_set = set(ordered)
    seen: set[tuple[tuple[str, str], tuple[str, str]]] = set()
    trees: list[tuple[str, str]] = []

    for p1 in combinations(ordered, 2):
        rem = sorted(taxa_set - set(p1))
        for p2 in combinations(rem, 2):
            canon = tuple(sorted([tuple(sorted(p1)), tuple(sorted(p2))]))
            if canon in seen:
                continue
            seen.add(canon)
            c = next(iter(taxa_set - set(p1) - set(p2)))
            (a, b), (d, e) = canon
            split_name = f"{a}{b}|{d}{e}"
            nwk = f"(({a},{b}),({c},({d},{e})));"
            trees.append((split_name, nwk))
    return sorted(trees, key=lambda item: item[0])


def grade_quiz_step(
    trace: dict[str, Any],
    step_index: int,
    user_set: list[str] | None = None,
    user_op: str | None = None,
    user_assign: str | None = None,
    phase: str = "POSTORDER",
) -> dict[str, Any]:
    """Grade one student interaction step in Quiz Mode with Vietnamese explanation."""
    if phase == "POSTORDER":
        step = trace["postorder_steps"][step_index]
        expected_set = step["result_set"]
        expected_op = step["operation"]
        got_set = _sort_states(set(user_set or []))
        set_ok = got_set == expected_set
        op_ok = user_op == expected_op
        correct = set_ok and op_ok
        op_vi = "Giao (∩, +0)" if expected_op == "INTERSECTION" else "Hợp (∪, +1)"
        explanation = (
            f"Tại nút {step['node_id']}: hai con {step['left_id']}={{{','.join(step['left_set'])}}} "
            f"và {step['right_id']}={{{','.join(step['right_set'])}}} có giao "
            f"{'khác rỗng' if expected_op == 'INTERSECTION' else 'bằng rỗng'}, nên thực hiện {op_vi} "
            f"thu được S_{step['node_id']} = {{{','.join(expected_set)}}}."
        )
        return {
            "correct": correct,
            "set_ok": set_ok,
            "op_ok": op_ok,
            "expected_set": expected_set,
            "expected_op": expected_op,
            "explanation": explanation,
        }

    step = trace["preorder_steps"][step_index]
    expected_state = step["chosen"]
    correct = user_assign == expected_state
    if step["parent_id"] is None:
        reason_vi = (
            f"Nút gốc {step['node_id']} có S={{{','.join(step['fitch_set'])}}}; "
            f"theo quy tắc tie A < C < G < T, chọn trạng thái nhỏ nhất là {expected_state}."
        )
    elif step["reason"] == "KEEP_PARENT":
        reason_vi = (
            f"Cha {step['parent_id']} mang {step['parent_state']} ∈ S_{step['node_id']}={{{','.join(step['fitch_set'])}}}, "
            f"nên giữ nguyên {expected_state} (0 thay đổi)."
        )
    else:
        reason_vi = (
            f"Cha {step['parent_id']} mang {step['parent_state']} ∉ S_{step['node_id']}={{{','.join(step['fitch_set'])}}}, "
            f"nên chọn min(S) = {expected_state} (+1 thay đổi trên cạnh)."
        )
    return {
        "correct": correct,
        "expected_assign": expected_state,
        "explanation": reason_vi,
    }


def web_api_run(payload_json: str) -> str:
    """Single JSON bridge called by the browser via Pyodide."""
    try:
        req = json.loads(payload_json)
        action = req.get("action", "analyze")
        gap_policy = req.get("gap_policy", "STRICT_ACGT")
        seqs = parse_fasta_or_dict(req["alignment"])
        filtered_seqs, kept_1based = prepare_alignment(seqs, gap_policy=gap_policy)

        if action == "grade_quiz":
            root1 = parse_newick(req["tree1"])
            site_1based = int(req.get("site_1based", 1))
            if site_1based not in kept_1based:
                raise FitchError("BAD_SITE", f"Vị trí {site_1based} không nằm trong danh sách vị trí hợp lệ.")
            k = kept_1based.index(site_1based)
            trace = fitch_site_trace(
                root1,
                site_pattern(filtered_seqs, k),
                gap_policy=gap_policy,
                root_state_override=req.get("root_state_override"),
            )
            grade = grade_quiz_step(
                trace,
                step_index=int(req["step_index"]),
                user_set=req.get("user_set"),
                user_op=req.get("user_op"),
                user_assign=req.get("user_assign"),
                phase=req.get("phase", "POSTORDER"),
            )
            return json.dumps({"ok": True, "grade": grade}, ensure_ascii=False)

        root1 = parse_newick(req["tree1"])
        t1_analysis = parsimony_score(root1, seqs, gap_policy=gap_policy)

        site_1based = int(req.get("site_1based", kept_1based[0]))
        k = kept_1based.index(site_1based) if site_1based in kept_1based else 0
        trace1 = fitch_site_trace(
            root1,
            site_pattern(filtered_seqs, k),
            gap_policy=gap_policy,
            root_state_override=req.get("root_state_override"),
        )

        t2_analysis = None
        trace2 = None
        tree2_nwk = (req.get("tree2") or "").strip()
        if tree2_nwk:
            root2 = parse_newick(tree2_nwk)
            t2_analysis = parsimony_score(root2, seqs, gap_policy=gap_policy)
            trace2 = fitch_site_trace(root2, site_pattern(filtered_seqs, k), gap_policy=gap_policy)

        return json.dumps(
            {
                "ok": True,
                "filtered_alignment": filtered_seqs,
                "active_site_1based": kept_1based[k],
                "tree1_analysis": t1_analysis,
                "tree2_analysis": t2_analysis,
                "site_trace": trace1,
                "site_trace_tree2": trace2,
            },
            ensure_ascii=False,
        )
    except FitchError as err:
        return json.dumps(
            {"ok": False, "error": {"code": err.code, "message": err.message, "details": err.details}},
            ensure_ascii=False,
        )
    except Exception as err:  # noqa: BLE001
        return json.dumps(
            {"ok": False, "error": {"code": "INTERNAL_ERROR", "message": str(err), "details": {}}},
            ensure_ascii=False,
        )
