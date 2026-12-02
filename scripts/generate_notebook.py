"""Generate notebooks/Lab11_Gr3_C.ipynb cleanly with nbformat."""

from __future__ import annotations

from pathlib import Path
import nbformat as nbf

ROOT = Path(__file__).resolve().parents[1]
NB_PATH = ROOT / "notebooks" / "Lab11_Gr3_C.ipynb"


def build_notebook() -> nbf.NotebookNode:
    nb = nbf.v4.new_notebook()
    cells = [
        nbf.v4.new_markdown_cell(
            """# MAT3390 – Lab11 (Hướng C · Nhóm Gr3): Xây Dựng Dữ Liệu, Triển Khai & Kiểm Chứng Thuật Toán Fitch

- **Hướng thực hành:** Hướng C – Ứng dụng tương tác minh họa thuật toán Fitch từng bước (`web/` + Pyodide)
- **Nhóm:** Gr3 (3 thành viên)
- **Vai trò của Notebook:**
  1. Nạp và chuẩn hóa dữ liệu chuẩn **D1–D3** (§4.1) cùng bộ dữ liệu thật từ NCBI **D4 – 6 chủng Coronavirus vùng Spike** (`data/d4_coronavirus_spike.fasta`).
  2. Chạy lõi thuật toán dùng chung `src/fitch_core.py`, minh họa từng bước vị trí 5 trên `T1`, khảo sát trường hợp hòa tổ tiên, so sánh điểm cây ứng viên và duyệt vét cạn 15 cây 5 lá.
  3. Kiểm chứng độc lập từ **3 nguồn**: `Fitch` tự cài (`src/fitch_core.py`) ↔ `Sankoff` chi phí 0/1 ↔ `Biopython ParsimonyScorer`.
  4. Xuất `data/presets.json` (nạp tức thì cho Web tĩnh GitHub Pages) và `deliverables/Lab11_Gr3_TestPack.json` (gói 5 trường hợp kiểm thử chéo §4.3)."""
        ),
        nbf.v4.new_code_cell(
            """import copy
import io
import json
from pathlib import Path
import sys

import Bio
from Bio import Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import ParsimonyScorer
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path.cwd().parent if Path.cwd().name == "notebooks" else Path.cwd()
sys.path.insert(0, str(ROOT / "src"))
import fitch_core as fc

print("Python:", sys.version.split()[0])
print("Biopython:", Bio.__version__)
print("Project root:", ROOT)"""
        ),
        nbf.v4.new_markdown_cell(
            """## 1. Dữ liệu chuẩn (D1–D3) và dữ liệu thật NCBI (D4 – Coronavirus Spike)"""
        ),
        nbf.v4.new_code_cell(
            """D1_SEQS = {
    "A": "ATGTCTACGTAAAGAGCCAA",
    "B": "ATGTATAGGTAAAGTGCCAC",
    "C": "ATGAACACCACAGCTGCTAA",
    "D": "ATGTCCCGCACTGCAGCTAA",
    "E": "ATGTCCCGCACTGCAGGTAC",
}
D1_TREES = {
    "T1": "((A:0.10,B:0.20)X:0.30,(C:0.25,(D:0.05,E:0.15)W:0.10)Y:0.20)R;",
    "UPGMA": "((A:2,B:2)N2:3.5,(C:3.5,(D:1,E:1)N1:2.5)N3:2)N4;",
    "T3": "((A:0.10,C:0.25):0.30,(B:0.20,(D:0.05,E:0.15):0.10):0.20);",
    "T4": "((A,B),((C,D),E));",
    "T5": "((A,(B,C)),(D,E));",
}

D2_SEQS = {
    "A": "ATGCTACG",
    "B": "ATGCTGCG",
    "C": "ATGATACG",
    "D": "ATCATACG",
    "E": "ATCATATG",
}
D2_TREES = {
    "T1": "((A,B),(C,(D,E)));",
    "UPGMA_Tie1": "((A,B),((C,D),E));",
    "UPGMA_Tie2": "(((A,C),B),(D,E));",
}

D3_LSV_SEQS = {"X1": "CAA", "X2": "CAA", "X3": "CGA", "X4": "TGA"}
D3_LSV_TREES = {
    "T_12_34": "((X1,X2),(X3,X4));",
    "T_13_24": "((X1,X3),(X2,X4));",
    "T_14_32": "((X1,X4),(X3,X2));",
}

D3_LESK_SEQS = {"S1": "ATCG", "S2": "ATGG", "S3": "TCCA", "S4": "TTCA"}
D3_LESK_TREES = {
    "T_12_34": "((S1,S2),(S3,S4));",
    "T_13_24": "((S1,S3),(S2,S4));",
    "T_14_23": "((S1,S4),(S2,S3));",
}

D3_COMPEV_SEQS = {
    "Chimp": "ACGTAGGCCT",
    "Human": "ATGTAAGACT",
    "Seal": "TCGAGAGCAC",
    "Whale": "TCGAAAGCAT",
}
D3_COMPEV_TREES = {
    "T_Primate_Marine": "((Chimp,Human),(Seal,Whale));",
    "T_Split": "((Chimp,Seal),(Human,Whale));",
}

d4_meta = json.loads((ROOT / "data" / "d4_metadata.json").read_text(encoding="utf-8"))
D4_SEQS = fc.parse_fasta_or_dict((ROOT / "data" / "d4_coronavirus_spike.fasta").read_text(encoding="utf-8"))
D4_TREES = d4_meta["candidate_trees"]

print("D4 strains:", list(D4_SEQS.keys()), "| length:", len(next(iter(D4_SEQS.values()))))
pd.DataFrame(d4_meta["strains"])[["label", "accession", "sequence"]]"""
        ),
        nbf.v4.new_markdown_cell(
            """## 2. Phân loại vị trí và minh họa thuật toán Fitch từng bước (Vị trí 5 trên T1)"""
        ),
        nbf.v4.new_code_cell(
            """t1_res = fc.parsimony_score(fc.parse_newick(D1_TREES["T1"]), D1_SEQS)
print("D1 phân loại 20 vị trí:", t1_res["class_counts"])
print("D1 chặn dưới Σ(r_k - 1):", t1_res["lower_bound"], "| P(T1):", t1_res["total_score"], "| Bước homoplasy:", t1_res["homoplasy_steps"])

site5_trace = fc.fitch_site_trace(fc.parse_newick(D1_TREES["T1"]), fc.site_pattern(D1_SEQS, 4))
print("\\n--- Bước 1 (Hậu thứ tự) vị trí 5 trên T1 ---")
display(pd.DataFrame([s for s in site5_trace["postorder_steps"] if not s["is_leaf"]])[
    ["node_id", "left_id", "left_set", "right_id", "right_set", "operation", "result_set", "delta_score", "cumulative_score"]
])

print("--- Bước 2 (Tiền thứ tự) và hai phương án hòa gốc ---")
display(pd.DataFrame(site5_trace["tie_alternatives"])[["index", "label", "mutated_edges_count", "annotated_newick"]])"""
        ),
        nbf.v4.new_markdown_cell(
            """## 3. So sánh cây ứng viên, vét cạn 15 cây 5 lá & biểu đồ điểm từng vị trí"""
        ),
        nbf.v4.new_code_cell(
            """d1_best = fc.best_trees(D1_TREES, D1_SEQS)
print("D1 best_trees:", (d1_best["min_score"], d1_best["best_names"]))
display(pd.DataFrame(d1_best["rankings"])[["name", "score", "lower_bound", "homoplasy_steps"]])

trees_15 = dict(fc.all_rooted_trees_for_5_taxa(["A", "B", "C", "D", "E"]))
d1_15 = fc.best_trees(trees_15, D1_SEQS)
d2_15 = fc.best_trees(trees_15, D2_SEQS)
print("D1 vét cạn 15 cây:", (d1_15["min_score"], d1_15["best_names"]))
print("D2 vét cạn 15 cây:", (d2_15["min_score"], d2_15["best_names"]))

# Biểu đồ cột T1 vs T3 trên 20 vị trí của D1 (đối chiếu Slide 20)
t3_res = fc.parsimony_score(fc.parse_newick(D1_TREES["T3"]), D1_SEQS)
sites_x = [s["original_site_1based"] for s in t1_res["sites"]]
scores_t1 = [s["score"] for s in t1_res["sites"]]
scores_t3 = [s["score"] for s in t3_res["sites"]]

fig, ax = plt.subplots(figsize=(10, 3.8), dpi=120)
width = 0.38
ax.bar([x - width / 2 for x in sites_x], scores_t1, width=width, color="#0F766E", label=f"T1 (P = {t1_res['total_score']})")
ax.bar([x + width / 2 for x in sites_x], scores_t3, width=width, color="#D97706", label=f"T3 (P = {t3_res['total_score']})")
ax.set_xticks(sites_x)
ax.set_yticks([0, 1, 2])
ax.set_xlabel("Vị trí (1-based)")
ax.set_ylabel("Điểm parsimony vị trí")
ax.set_title("So sánh điểm parsimony từng vị trí trên D1: T1 (19) vs T3 (25)")
ax.legend()
ax.grid(axis="y", linestyle="--", alpha=0.35)
plt.tight_layout()
plt.show()"""
        ),
        nbf.v4.new_markdown_cell(
            """## 4. Khảo sát dữ liệu thật D4 (Coronavirus NCBI) dưới 3 chính sách Gap Policy"""
        ),
        nbf.v4.new_code_cell(
            """try:
    fc.prepare_alignment(D4_SEQS, gap_policy="STRICT_ACGT")
except fc.FitchError as err:
    print("Policy STRICT_ACGT trên D4 (chứa gap):", err.code, "->", err.message)

for pol in ("DROP_GAPS", "GAP_AS_5TH"):
    bt = fc.best_trees(D4_TREES, D4_SEQS, gap_policy=pol)
    best_detail = fc.parsimony_score(fc.parse_newick(D4_TREES[bt["best_names"][0]]), D4_SEQS, gap_policy=pol)
    print(f"\\nPolicy = {pol} | Số cột giữ lại = {best_detail['num_sites_kept']} | Phân loại = {best_detail['class_counts']} | Chặn dưới = {best_detail['lower_bound']}")
    print("  Cây tối ưu:", (bt["min_score"], bt["best_names"]))
    display(pd.DataFrame(bt["rankings"])[["name", "score", "lower_bound", "homoplasy_steps"]])"""
        ),
        nbf.v4.new_markdown_cell(
            """## 5. Kiểm chứng độc lập 3 nguồn: Fitch (tự cài) ↔ Sankoff (0/1) ↔ Biopython `ParsimonyScorer`"""
        ),
        nbf.v4.new_code_cell(
            """def biopython_parsimony_score(newick: str, seqs: dict[str, str], drop_gaps: bool = False) -> int:
    work_seqs = seqs
    if drop_gaps:
        work_seqs, _ = fc.prepare_alignment(seqs, gap_policy="DROP_GAPS")
    tree = copy.deepcopy(Phylo.read(io.StringIO(newick), "newick"))
    # Biopython ParsimonyScorer gọi root_at_midpoint(), sẽ lỗi UnboundLocalError nếu nhánh không có độ dài.
    for cl in tree.find_clades():
        if cl.branch_length is None:
            cl.branch_length = 1.0
    aln = MultipleSeqAlignment([SeqRecord(Seq(s), id=k) for k, s in work_seqs.items()])
    return int(ParsimonyScorer().get_score(tree, aln))


verification_rows = []
checks = [
    ("D1", D1_SEQS, D1_TREES, "STRICT_ACGT", False),
    ("D2", D2_SEQS, D2_TREES, "STRICT_ACGT", False),
    ("D3_LSV", D3_LSV_SEQS, D3_LSV_TREES, "STRICT_ACGT", False),
    ("D3_Lesk", D3_LESK_SEQS, D3_LESK_TREES, "STRICT_ACGT", False),
    ("D3_ComPev2", D3_COMPEV_SEQS, D3_COMPEV_TREES, "STRICT_ACGT", False),
    ("D4_Corona_DROP_GAPS", D4_SEQS, D4_TREES, "DROP_GAPS", True),
]
for ds_name, seqs, trees, pol, drop_g in checks:
    for t_name, nwk in trees.items():
        root = fc.parse_newick(nwk)
        f_val = fc.parsimony_score(root, seqs, gap_policy=pol)["total_score"]
        s_val = fc.sankoff_zero_one_score(root, seqs, gap_policy=pol)
        b_val = biopython_parsimony_score(nwk, seqs, drop_gaps=drop_g)
        assert f_val == s_val == b_val, f"Mismatch at {ds_name}/{t_name}"
        verification_rows.append(
            {
                "dataset": ds_name,
                "tree": t_name,
                "fitch_core": f_val,
                "sankoff_01": s_val,
                "biopython": b_val,
                "match": f_val == s_val == b_val,
            }
        )

verify_df = pd.DataFrame(verification_rows)
print(f"Đã kiểm chứng khớp 100% trên {len(verify_df)} cặp (Dataset x Cây)!")
verify_df"""
        ),
        nbf.v4.new_markdown_cell(
            """## 6. Xuất `data/presets.json` cho Web tĩnh & `deliverables/Lab11_Gr3_TestPack.json` (§4.3)"""
        ),
        nbf.v4.new_code_cell(
            """preset_specs = [
    {
        "id": "D1",
        "title": "D1 – 5 mẫu virus A–E (20 nt chuẩn học phần)",
        "subtitle": "Dữ liệu neo Lab11 §4.1: T1 = UPGMA = 19; vị trí 5 (CAACC) minh họa hòa gốc A/C.",
        "gap_policy": "STRICT_ACGT",
        "default_site_1based": 5,
        "tree1_name": "T1",
        "tree1": D1_TREES["T1"],
        "tree2_name": "T3",
        "tree2": D1_TREES["T3"],
        "candidate_trees": D1_TREES,
        "alignment": D1_SEQS,
    },
    {
        "id": "D2",
        "title": "D2 – 5 chuỗi 8 nt (UPGMA bị hòa ở Bài 10)",
        "subtitle": "Parsimony phân biệt được T1 (P=4) so với hai cây UPGMA đồng hạng khoảng cách (P=5).",
        "gap_policy": "STRICT_ACGT",
        "default_site_1based": 6,
        "tree1_name": "T1",
        "tree1": D2_TREES["T1"],
        "tree2_name": "UPGMA_Tie1",
        "tree2": D2_TREES["UPGMA_Tie1"],
        "candidate_trees": D2_TREES,
        "alignment": D2_SEQS,
    },
    {
        "id": "D3_LSV",
        "title": "D3 – LSV Hình 6.11 (X1..X4)",
        "subtitle": "Ví dụ giáo trình LSV (3 cây điểm 2, 3, 3).",
        "gap_policy": "STRICT_ACGT",
        "default_site_1based": 2,
        "tree1_name": "T_12_34",
        "tree1": D3_LSV_TREES["T_12_34"],
        "tree2_name": "T_13_24",
        "tree2": D3_LSV_TREES["T_13_24"],
        "candidate_trees": D3_LSV_TREES,
        "alignment": D3_LSV_SEQS,
    },
    {
        "id": "D3_Lesk",
        "title": "D3 – Lesk tr.254 (4 trình tự)",
        "subtitle": "Ví dụ giáo trình Lesk Ch.5.",
        "gap_policy": "STRICT_ACGT",
        "default_site_1based": 3,
        "tree1_name": "T_12_34",
        "tree1": D3_LESK_TREES["T_12_34"],
        "tree2_name": "T_13_24",
        "tree2": D3_LESK_TREES["T_13_24"],
        "candidate_trees": D3_LESK_TREES,
        "alignment": D3_LESK_SEQS,
    },
    {
        "id": "D3_ComPev2",
        "title": "D3 – Com&Pev2 Fig. 7.27 (Chimp, Human, Seal, Whale)",
        "subtitle": "Ví dụ giáo trình Compeau & Pevzner Ch.7 (10 nt).",
        "gap_policy": "STRICT_ACGT",
        "default_site_1based": 4,
        "tree1_name": "T_Primate_Marine",
        "tree1": D3_COMPEV_TREES["T_Primate_Marine"],
        "tree2_name": "T_Split",
        "tree2": D3_COMPEV_TREES["T_Split"],
        "candidate_trees": D3_COMPEV_TREES,
        "alignment": D3_COMPEV_SEQS,
    },
    {
        "id": "D4_Corona_DROP",
        "title": "D4 – Coronavirus NCBI Spike (Policy: DROP_GAPS)",
        "subtitle": "6 chủng thật từ NCBI (28 nt NTD Δ69–70 + RBD); bỏ cột có gap giữ 22 vị trí, T_Alpha_Omicron hòa T_Wuhan_Alpha tại P=9.",
        "gap_policy": "DROP_GAPS",
        "default_site_1based": 14,
        "tree1_name": "T_Alpha_Omicron",
        "tree1": D4_TREES["T_Alpha_Omicron"],
        "tree2_name": "T_Wuhan_Alpha",
        "tree2": D4_TREES["T_Wuhan_Alpha"],
        "candidate_trees": D4_TREES,
        "alignment": D4_SEQS,
    },
    {
        "id": "D4_Corona_5TH",
        "title": "D4 – Coronavirus NCBI Spike (Policy: GAP_AS_5TH)",
        "subtitle": "Coi gap '-' là trạng thái thứ 5 (28 vị trí): gap Δ69–70 phá thế hòa và tách điểm T_Alpha_Omicron (20) vs T_Wuhan_Alpha (26).",
        "gap_policy": "GAP_AS_5TH",
        "default_site_1based": 3,
        "tree1_name": "T_Alpha_Omicron",
        "tree1": D4_TREES["T_Alpha_Omicron"],
        "tree2_name": "T_Wuhan_Alpha",
        "tree2": D4_TREES["T_Wuhan_Alpha"],
        "candidate_trees": D4_TREES,
        "alignment": D4_SEQS,
    },
]

presets_out = []
for p in preset_specs:
    payload = {
        "action": "analyze",
        "tree1": p["tree1"],
        "tree2": p["tree2"],
        "alignment": p["alignment"],
        "gap_policy": p["gap_policy"],
        "site_1based": p["default_site_1based"],
    }
    precomputed = json.loads(fc.web_api_run(json.dumps(payload)))
    assert precomputed["ok"], f"Preset {p['id']} failed: {precomputed}"
    presets_out.append({**p, "precomputed": precomputed})

bundle = {
    "presets": presets_out,
    "verification_table": verification_rows,
    "d1_15_trees": d1_15["rankings"],
    "d2_15_trees": d2_15["rankings"],
}
presets_path = ROOT / "data" / "presets.json"
presets_path.write_text(json.dumps(bundle, indent=2, ensure_ascii=False) + "\\n", encoding="utf-8")

# Gói kiểm thử 5 trường hợp theo §4.3 để trao đổi chéo với nhóm khác hướng
test_pack = {
    "group": "Gr3",
    "track": "C",
    "policy": {
        "rooted_binary": True,
        "tie_state_order": "A < C < G < T (< - when GAP_AS_5TH)",
        "tie_rule": "Root picks min(S_root); non-root keeps a[parent] if in S_v else min(S_v).",
        "gap_policies": ["STRICT_ACGT", "DROP_GAPS", "GAP_AS_5TH"],
    },
    "cases": [
        {
            "case_id": "TC01_Anchor_D1_T1",
            "category": "Giá trị neo chuẩn (§4.2)",
            "description": "D1 (5 virus A-E, 20 nt) trên cây T1; kiểm tra P(T1)=19 và chi tiết vị trí 5 (CAACC).",
            "gap_policy": "STRICT_ACGT",
            "tree": D1_TREES["T1"],
            "alignment": D1_SEQS,
            "site_1based": 5,
            "expected": {
                "status": "OK",
                "total_score": 19,
                "site_score": 2,
                "site_sets": {"X": ["A", "C"], "W": ["C"], "Y": ["A", "C"], "R": ["A", "C"]},
                "default_assignment": {"R": "A", "X": "A", "Y": "A", "W": "C"},
            },
        },
        {
            "case_id": "TC02_Tie_Ancestral_Assignment",
            "category": "Trường hợp hòa nhiều cách gán tối ưu",
            "description": "Bẫy LSV tr.117 trên 3 lá ((a,b)ab,c)root với a=A, b=C, c=G: S_root={A,C,G}, tổng 4 cách gán tối ưu ((A,A), (C,C), (G,A), (G,C)) đều có số cạnh đổi = 2.",
            "gap_policy": "STRICT_ACGT",
            "tree": "((a,b)ab,c)root;",
            "alignment": {"a": "A", "b": "C", "c": "G"},
            "site_1based": 1,
            "expected": {
                "status": "OK",
                "total_score": 2,
                "num_tie_alternatives": 4,
                "default_assignment": {"root": "A", "ab": "A", "a": "A", "b": "C", "c": "G"},
            },
        },
        {
            "case_id": "TC03_Tie_Multi_Tree_D2_UPGMA",
            "category": "Trường hợp hòa nhiều cây / phân biệt với UPGMA",
            "description": "D2 (5 chuỗi 8 nt): hai cây UPGMA bị hòa ở Bài 10 cùng cho điểm 5, trong khi T1 đạt cực tiểu duy nhất 4.",
            "gap_policy": "STRICT_ACGT",
            "trees": D2_TREES,
            "alignment": D2_SEQS,
            "expected": {
                "status": "OK",
                "scores": {"T1": 4, "UPGMA_Tie1": 5, "UPGMA_Tie2": 5},
                "best_trees": [4, ["T1"]],
            },
        },
        {
            "case_id": "TC04_Real_D4_Coronavirus_GapPolicy",
            "category": "Dữ liệu thật NCBI D4 có homoplasy & gap",
            "description": "6 chủng Coronavirus vùng Spike (28 nt): minh họa đổi cây tối ưu giữa DROP_GAPS (hòa 9) và GAP_AS_5TH (T_Alpha_Omicron = 20).",
            "gap_policy": "GAP_AS_5TH",
            "tree": D4_TREES["T_Alpha_Omicron"],
            "alignment": D4_SEQS,
            "site_1based": 3,
            "expected": {
                "status": "OK",
                "total_score_GAP_AS_5TH": 20,
                "total_score_DROP_GAPS": 9,
            },
        },
        {
            "case_id": "TC05_Invalid_Unrooted_Tree_Error",
            "category": "Dữ liệu/cây không hợp lệ (§4.3 bắt buộc)",
            "description": "Cây gốc giả 3 con U1 = (A,B,(C,(D,E)W)Y)X; từ Slide 12 phải báo lỗi NOT_BINARY, không tự sửa cây.",
            "gap_policy": "STRICT_ACGT",
            "tree": "(A,B,(C,(D,E)W)Y)X;",
            "alignment": D1_SEQS,
            "expected": {
                "status": "ERROR",
                "error_code": "NOT_BINARY",
            },
        },
    ],
}

tp_path = ROOT / "deliverables" / "Lab11_Gr3_TestPack.json"
tp_path.parent.mkdir(parents=True, exist_ok=True)
tp_path.write_text(json.dumps(test_pack, indent=2, ensure_ascii=False) + "\\n", encoding="utf-8")
print("Exported:", presets_path, "and", tp_path)"""
        ),
    ]
    nb["cells"] = cells
    NB_PATH.parent.mkdir(parents=True, exist_ok=True)
    nbf.write(nb, NB_PATH)
    print(f"Wrote {NB_PATH}")


if __name__ == "__main__":
    build_notebook()
