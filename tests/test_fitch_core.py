import copy
import io
import json
import sys
from pathlib import Path

import pytest
from Bio import Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import ParsimonyScorer
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import fitch_core as fc  # noqa: E402


D1_SEQS = {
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

D3_LSV_SEQS = {
    "X1": "CAA",
    "X2": "CAA",
    "X3": "CGA",
    "X4": "TGA",
}

D3_LESK_SEQS = {
    "S1": "ATCG",
    "S2": "ATGG",
    "S3": "TCCA",
    "S4": "TTCA",
}

D3_COMPEV_SEQS = {
    "Chimp": "ACGTAGGCCT",
    "Human": "ATGTAAGACT",
    "Seal": "TCGAGAGCAC",
    "Whale": "TCGAAAGCAT",
}


def biopython_score(newick: str, seqs: dict[str, str]) -> int:
    tree = copy.deepcopy(Phylo.read(io.StringIO(newick), "newick"))
    # Biopython ParsimonyScorer calls tree.root_at_midpoint(), which fails if branch_length is None.
    for clade in tree.find_clades():
        if clade.branch_length is None:
            clade.branch_length = 1.0
    aln = MultipleSeqAlignment(
        [SeqRecord(Seq(seq), id=label) for label, seq in seqs.items()]
    )
    scorer = ParsimonyScorer()
    return int(scorer.get_score(tree, aln))


def test_d1_site5_anchor_and_tie_alternatives():
    root = fc.parse_newick(D1_TREES["T1"])
    fc.check_fitch_tree(root, set(D1_SEQS.keys()))
    site5 = fc.site_pattern(D1_SEQS, 4)  # 1-based site 5 -> 0-based index 4
    assert site5 == {"A": "C", "B": "A", "C": "A", "D": "C", "E": "C"}

    trace = fc.fitch_site_trace(root, site5)
    assert trace["score"] == 2
    assert trace["sets"]["X"] == ["A", "C"]
    assert trace["sets"]["W"] == ["C"]
    assert trace["sets"]["Y"] == ["A", "C"]
    assert trace["sets"]["R"] == ["A", "C"]

    # Default tie rule A < C < G < T assigns R -> A
    assert trace["assignment"]["R"] == "A"
    assert trace["assignment"]["X"] == "A"
    assert trace["assignment"]["Y"] == "A"
    assert trace["assignment"]["W"] == "C"
    assert trace["mutated_edges_count"] == 2

    # Tie exploration: choosing root state C must keep score == 2
    trace_c = fc.fitch_site_trace(root, site5, root_state_override="C")
    assert trace_c["score"] == 2
    assert trace_c["assignment"]["R"] == "C"
    assert trace_c["assignment"]["X"] == "C"
    assert trace_c["assignment"]["Y"] == "C"
    assert trace_c["assignment"]["W"] == "C"
    assert trace_c["mutated_edges_count"] == 2
    assert len(trace["tie_alternatives"]) >= 2


def test_d1_scores_site_classes_and_best_trees():
    res = fc.best_trees(D1_TREES, D1_SEQS)
    assert res["min_score"] == 19
    assert res["best_names"] == ["T1", "UPGMA"]

    scores_by_name = {item["name"]: item["score"] for item in res["rankings"]}
    assert scores_by_name == {
        "T1": 19,
        "UPGMA": 19,
        "T4": 21,
        "T5": 24,
        "T3": 25,
    }

    t1_res = fc.parsimony_score(fc.parse_newick(D1_TREES["T1"]), D1_SEQS)
    assert t1_res["total_score"] == 19
    assert t1_res["lower_bound"] == 15
    assert t1_res["homoplasy_steps"] == 4
    classes = [s["site_class"] for s in t1_res["sites"]]
    assert [i + 1 for i, c in enumerate(classes) if c == "CONSERVED"] == [1, 2, 3, 16, 19]
    assert [i + 1 for i, c in enumerate(classes) if c == "UNINFORMATIVE"] == [4, 17]
    assert [i + 1 for i, c in enumerate(classes) if c == "INFORMATIVE"] == [
        5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 18, 20
    ]


def test_exhaustive_15_trees_d1_and_d2_and_d3_anchors():
    trees_15 = dict(fc.all_rooted_trees_for_5_taxa(["A", "B", "C", "D", "E"]))
    assert len(trees_15) == 15

    d1_all = fc.best_trees(trees_15, D1_SEQS)
    assert d1_all["min_score"] == 19
    assert d1_all["best_names"] == ["AB|DE"]

    d2_all = fc.best_trees(trees_15, D2_SEQS)
    assert d2_all["min_score"] == 4
    assert d2_all["best_names"] == ["AB|DE"]

    # UPGMA ties on D2 both score 5
    for tie_nwk in ["((A,B),((C,D),E));", "(((A,C),B),(D,E));"]:
        score = fc.parsimony_score(fc.parse_newick(tie_nwk), D2_SEQS)["total_score"]
        assert score == 5

    # D3 LSV Fig 6.11
    lsv_trees = {
        "T_12_34": "((X1,X2),(X3,X4));",
        "T_13_24": "((X1,X3),(X2,X4));",
        "T_14_32": "((X1,X4),(X3,X2));",
    }
    lsv_scores = [
        fc.parsimony_score(fc.parse_newick(nwk), D3_LSV_SEQS)["total_score"]
        for nwk in lsv_trees.values()
    ]
    assert lsv_scores == [2, 3, 3]


def test_cross_check_with_sankoff_and_biopython():
    # D1 5 candidate trees
    for name, nwk in D1_TREES.items():
        root = fc.parse_newick(nwk)
        f_score = fc.parsimony_score(root, D1_SEQS)["total_score"]
        s_score = fc.sankoff_zero_one_score(root, D1_SEQS)
        b_score = biopython_score(nwk, D1_SEQS)
        assert f_score == s_score == b_score, f"Mismatch on D1 {name}"

    # All 15 trees on D1 and D2
    for name, nwk in fc.all_rooted_trees_for_5_taxa(["A", "B", "C", "D", "E"]):
        root = fc.parse_newick(nwk)
        for seqs in (D1_SEQS, D2_SEQS):
            f_score = fc.parsimony_score(root, seqs)["total_score"]
            s_score = fc.sankoff_zero_one_score(root, seqs)
            b_score = biopython_score(nwk, seqs)
            assert f_score == s_score == b_score, f"Mismatch on 15-tree {name}"

    # D3 LSV, Lesk, Com&Pev2
    d3_cases = [
        (D3_LSV_SEQS, ["((X1,X2),(X3,X4));", "((X1,X3),(X2,X4));", "((X1,X4),(X3,X2));"]),
        (D3_LESK_SEQS, ["((S1,S2),(S3,S4));", "((S1,S3),(S2,S4));"]),
        (D3_COMPEV_SEQS, ["((Chimp,Human),(Seal,Whale));", "((Chimp,Seal),(Human,Whale));"]),
    ]
    for seqs, nwks in d3_cases:
        for nwk in nwks:
            root = fc.parse_newick(nwk)
            assert (
                fc.parsimony_score(root, seqs)["total_score"]
                == fc.sankoff_zero_one_score(root, seqs)
                == biopython_score(nwk, seqs)
            )


def test_invariants_reroot_and_lsv_p117_trap():
    # Slide 12: 4 rootings of the same unrooted tree all score 19 on D1
    rootings = [
        "((A,B)X,(C,(D,E)W)Y)R;",
        "(A,(B,(C,(D,E))));",
        "((D,E),(C,(A,B)));",
        "(E,(D,(C,(A,B))));",
    ]
    for nwk in rootings:
        res = fc.parsimony_score(fc.parse_newick(nwk), D1_SEQS)
        assert res["total_score"] == 19

    # Slide 21 / Review Focus #2: LSV p.117 trap ((a,b),c) with a=A, b=C, c=G
    trap_tree = fc.parse_newick("((a,b)ab,c)root;")
    trap_states = {"a": "A", "b": "C", "c": "G"}
    trace = fc.fitch_site_trace(trap_tree, trap_states)
    assert trace["score"] == 2
    assert trace["mutated_edges_count"] == 2
    for r_state in trace["sets"]["root"]:
        alt = fc.fitch_site_trace(trap_tree, trap_states, root_state_override=r_state)
        assert alt["score"] == 2
        assert alt["mutated_edges_count"] == 2


def test_error_codes_alignment_and_site():
    with pytest.raises(fc.FitchError) as e1:
        fc.prepare_alignment({"A": "ACGT"})
    assert e1.value.code == "TOO_FEW_SEQUENCES"

    # Ascending label check order: "B-bad" vs "Z" empty -> BAD_LABEL on B-bad first,
    # and BAD_LABEL checked before UNEQUAL_LENGTH
    with pytest.raises(fc.FitchError) as e2:
        fc.prepare_alignment({"Z": "ACG", "B-bad": "A"})
    assert e2.value.code == "BAD_LABEL"

    with pytest.raises(fc.FitchError) as e3:
        fc.prepare_alignment({"A": "", "B": "ACGT"})
    assert e3.value.code == "EMPTY_SEQUENCE"

    with pytest.raises(fc.FitchError) as e4:
        fc.prepare_alignment({"A": "AcGT", "B": "ACGT"})
    assert e4.value.code == "INVALID_SYMBOL"

    with pytest.raises(fc.FitchError) as e5:
        fc.prepare_alignment({"A": "AC-T", "B": "ACGT"}, gap_policy="STRICT_ACGT")
    assert e5.value.code == "INVALID_SYMBOL"

    with pytest.raises(fc.FitchError) as e6:
        fc.prepare_alignment({"A": "ACGT", "B": "ACG"})
    assert e6.value.code == "UNEQUAL_LENGTH"

    with pytest.raises(fc.FitchError) as e7:
        fc.site_pattern({"A": "ACGT", "B": "ACGT"}, 4)
    assert e7.value.code == "BAD_SITE"

    with pytest.raises(fc.FitchError) as e8:
        fc.site_pattern({"A": "ACGT", "B": "ACGT"}, -1)
    assert e8.value.code == "BAD_SITE"


def test_error_codes_newick_and_review_focus():
    for bad_nwk in ["", "(A,B;", "((A,B),C", "(A,B)extra)R;"]:
        with pytest.raises(fc.FitchError) as exc:
            fc.parse_newick(bad_nwk)
        assert exc.value.code == "BAD_NEWICK"

    # Review Focus #1: unrooted 3-child root U1 from Slide 12
    with pytest.raises(fc.FitchError) as e_bin:
        root = fc.parse_newick("(A,B,(C,(D,E)W)Y)X;")
        fc.check_fitch_tree(root, {"A", "B", "C", "D", "E"})
    assert e_bin.value.code == "NOT_BINARY"

    # Review Focus #3: unnamed internal nodes allowed, duplicate explicit names rejected
    t4_root = fc.parse_newick("((A,B),((C,D),E));")
    fc.check_fitch_tree(t4_root, {"A", "B", "C", "D", "E"})

    with pytest.raises(fc.FitchError) as e_dup:
        dup_root = fc.parse_newick("((A,B)X,(C,(D,E)X)Y)R;")
        fc.check_fitch_tree(dup_root, {"A", "B", "C", "D", "E"})
    assert e_dup.value.code == "BAD_NODE_NAME"

    with pytest.raises(fc.FitchError) as e_bad_name:
        bad_name_root = fc.parse_newick("((A,B)X-1,(C,(D,E)W)Y)R;")
        fc.check_fitch_tree(bad_name_root, {"A", "B", "C", "D", "E"})
    assert e_bad_name.value.code == "BAD_NODE_NAME"

    with pytest.raises(fc.FitchError) as e_leaf:
        leaf_root = fc.parse_newick("((A,B),(C,(D,F)));")
        fc.check_fitch_tree(leaf_root, {"A", "B", "C", "D", "E"})
    assert e_leaf.value.code == "LEAF_MISMATCH"


def test_gap_policies_and_fasta_whitespace():
    # Review Focus #5: multiline FASTA with CRLF and blank lines, missing trailing semicolon in Newick
    fasta = ">A\r\nAC-\r\nGT\r\n\r\n>B\r\nAC-\r\nGC\r\n>C\r\nAT-\r\nTT\r\n>D\r\nAT-\r\nTC\r\n"
    seqs = fc.parse_fasta_or_dict(fasta)
    assert seqs == {"A": "AC-GT", "B": "AC-GC", "C": "AT-TT", "D": "AT-TC"}

    root = fc.parse_newick("((A,B),(C,D))")  # no trailing semicolon allowed cleanly
    fc.check_fitch_tree(root, set(seqs.keys()))

    dropped = fc.parsimony_score(root, seqs, gap_policy="DROP_GAPS")
    assert dropped["kept_sites_1based"] == [1, 2, 4, 5]
    assert dropped["dropped_sites_1based"] == [3]
    assert dropped["total_score"] == 4

    # With an informative gap column
    gap_seqs = {"A": "A-G", "B": "A-G", "C": "ATG", "D": "ATG"}
    drop_res = fc.parsimony_score(root, gap_seqs, gap_policy="DROP_GAPS")
    fifth_res = fc.parsimony_score(root, gap_seqs, gap_policy="GAP_AS_5TH")
    assert drop_res["total_score"] == 0
    assert fifth_res["total_score"] == 1


def test_quiz_grading_and_web_api_run():
    root = fc.parse_newick(D1_TREES["T1"])
    site5 = fc.site_pattern(D1_SEQS, 4)
    trace = fc.fitch_site_trace(root, site5)

    # Step 1 postorder check for X: {C} and {A} -> {A,C}, UNION
    ok_grade = fc.grade_quiz_step(trace, step_index=trace["first_internal_step_index"], user_set=["C", "A"], user_op="UNION")
    assert ok_grade["correct"] is True

    wrong_grade = fc.grade_quiz_step(trace, step_index=trace["first_internal_step_index"], user_set=["A"], user_op="INTERSECTION")
    assert wrong_grade["correct"] is False

    # web_api_run roundtrip
    payload = {
        "action": "analyze",
        "tree1": D1_TREES["T1"],
        "tree2": D1_TREES["T3"],
        "alignment": D1_SEQS,
        "gap_policy": "STRICT_ACGT",
        "site_1based": 5,
    }
    resp = json.loads(fc.web_api_run(json.dumps(payload)))
    assert resp["ok"] is True
    assert resp["tree1_analysis"]["total_score"] == 19
    assert resp["tree2_analysis"]["total_score"] == 25
    assert resp["site_trace"]["score"] == 2

    bad_payload = {
        "action": "analyze",
        "tree1": "(A,B,(C,(D,E)W)Y)X;",
        "alignment": D1_SEQS,
        "gap_policy": "STRICT_ACGT",
        "site_1based": 5,
    }
    bad_resp = json.loads(fc.web_api_run(json.dumps(bad_payload)))
    assert bad_resp["ok"] is False
    assert bad_resp["error"]["code"] == "NOT_BINARY"


def test_deliverable_testpack_5_cases():
    tp_path = Path(__file__).resolve().parents[1] / "deliverables" / "Lab11_Gr3_TestPack.json"
    tp = json.loads(tp_path.read_text(encoding="utf-8"))
    assert len(tp["cases"]) == 5

    for tc in tp["cases"]:
        exp = tc["expected"]
        if exp["status"] == "ERROR":
            res = json.loads(
                fc.web_api_run(
                    json.dumps(
                        {
                            "action": "analyze",
                            "tree1": tc["tree"],
                            "alignment": tc["alignment"],
                            "gap_policy": tc["gap_policy"],
                        }
                    )
                )
            )
            assert res["ok"] is False
            assert res["error"]["code"] == exp["error_code"]
        elif "trees" in tc:
            scores = {}
            for name, nwk in tc["trees"].items():
                res = json.loads(
                    fc.web_api_run(
                        json.dumps(
                            {
                                "action": "analyze",
                                "tree1": nwk,
                                "alignment": tc["alignment"],
                                "gap_policy": tc["gap_policy"],
                            }
                        )
                    )
                )
                assert res["ok"] is True
                scores[name] = res["tree1_analysis"]["total_score"]
            assert scores == exp["scores"]
        else:
            res = json.loads(
                fc.web_api_run(
                    json.dumps(
                        {
                            "action": "analyze",
                            "tree1": tc["tree"],
                            "alignment": tc["alignment"],
                            "gap_policy": tc["gap_policy"],
                            "site_1based": tc.get("site_1based", 1),
                        }
                    )
                )
            )
            assert res["ok"] is True
            if tc["case_id"] == "TC01_Anchor_D1_T1":
                assert res["tree1_analysis"]["total_score"] == exp["total_score"]
                assert res["site_trace"]["score"] == exp["site_score"]
            elif tc["case_id"] == "TC02_Tie_Ancestral_Assignment":
                assert res["site_trace"]["score"] == exp["total_score"]
                assert len(res["site_trace"]["tie_alternatives"]) == exp["num_tie_alternatives"]
            elif tc["case_id"] == "TC04_Real_D4_Coronavirus_GapPolicy":
                assert res["tree1_analysis"]["total_score"] == exp["total_score_GAP_AS_5TH"]
                drop_res = json.loads(
                    fc.web_api_run(
                        json.dumps(
                            {
                                "action": "analyze",
                                "tree1": tc["tree"],
                                "alignment": tc["alignment"],
                                "gap_policy": "DROP_GAPS",
                            }
                        )
                    )
                )
                assert drop_res["tree1_analysis"]["total_score"] == exp["total_score_DROP_GAPS"]
