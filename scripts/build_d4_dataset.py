"""Build the curated authentic D4 Coronavirus Spike dataset from NCBI sequences."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from Bio.Align import PairwiseAligner

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import fitch_core as fc  # noqa: E402

STRAINS = [
    ("Wuhan", "NC_045512.2", "SARS-CoV-2 Wuhan-Hu-1 (RefSeq)"),
    ("Alpha", "OL461702.1", "SARS-CoV-2 Alpha B.1.1.7 (human/MEX/ZAC_0977/2021)"),
    ("Delta", "OR323381.1", "SARS-CoV-2 Delta B.1.617.2 (human/FRA/IHUCOVID-050339/2021)"),
    ("Omicron", "PP847536.1", "SARS-CoV-2 Omicron BA.1 (human/FRA/IHUCOVID-101532/2022)"),
    ("RaTG13", "MN996532.2", "Bat coronavirus RaTG13 (complete genome)"),
    ("SARS_CoV", "NC_004718.3", "SARS coronavirus Tor2 (RefSeq)"),
]


def load_ncbi_records(scratch_dir: Path) -> dict[str, dict]:
    records: dict[str, dict] = {}
    for fname in ("ncbi_refs.json", "ncbi_variants.json", "ncbi_alpha_human.json"):
        path = scratch_dir / fname
        if not path.exists():
            continue
        for item in json.loads(path.read_text(encoding="utf-8")):
            header_acc = item.get("header", "").split()[0].lstrip(">")
            acc = header_acc or item.get("accession", "")
            records[acc] = item
    return records


def extract_mapped_window(
    records: dict[str, dict], start0: int, end0: int, flank: int = 80
) -> dict[str, str]:
    """Align a flanked Wuhan reference window against each genome, then slice [start0:end0]."""
    wuhan = records["NC_045512.2"]["sequence"]
    pad_start = max(0, start0 - flank)
    pad_end = min(len(wuhan), end0 + flank)
    ref_padded = wuhan[pad_start:pad_end]
    target_start = start0 - pad_start
    target_end = end0 - pad_start

    aligner = PairwiseAligner(
        mode="local",
        match_score=2,
        mismatch_score=-1,
        open_gap_score=-3,
        extend_gap_score=-1,
    )
    mapped: dict[str, str] = {}
    for label, acc, _ in STRAINS:
        if acc == "NC_045512.2":
            mapped[label] = wuhan[start0:end0]
            continue
        seq = records[acc]["sequence"]
        aln = aligner.align(ref_padded, seq)[0]
        r_al, q_al = aln[0], aln[1]
        r_nongap = r_al.replace("-", "")
        offset = ref_padded.find(r_nongap)
        if offset < 0:
            raise RuntimeError(f"Could not map {label} ({acc}) onto {start0}..{end0}")
        proj = ["-"] * len(ref_padded)
        ri = offset
        for rc, qc in zip(r_al, q_al):
            if rc != "-":
                proj[ri] = qc
                ri += 1
        mapped[label] = "".join(proj[target_start:target_end])
    return mapped


def build_curated_d4(records: dict[str, dict]) -> tuple[dict[str, str], dict]:
    b_ntd = extract_mapped_window(records, 21762, 21772)   # 10 nt spanning Δ69-70 (21765-21770)
    b_rbd1 = extract_mapped_window(records, 22990, 23015)  # 25 nt: S477N, T478K, E484A, SARS-CoV indel
    b_rbd2 = extract_mapped_window(records, 23059, 23069)  # 10 nt spanning N501Y (23063)

    candidates = {
        "CONTIGUOUS_RBD_22989_23018": extract_mapped_window(records, 22988, 23018),
        "CONTIGUOUS_RBD_23045_23074": extract_mapped_window(records, 23044, 23074),
        "SPIKE_HV69_RBD_28NT": {
            k: b_ntd[k][:8] + b_rbd1[k][:10] + b_rbd2[k][:10] for k in b_ntd
        },
        "SPIKE_RBD_27NT": {
            k: b_rbd1[k][:17] + b_rbd2[k] for k in b_rbd1
        },
    }
    return candidates["SPIKE_HV69_RBD_28NT"], candidates


def write_d4_files(records: dict[str, dict]) -> None:
    seqs, _ = build_curated_d4(records)
    out_fasta = ROOT / "data" / "d4_coronavirus_spike.fasta"
    out_meta = ROOT / "data" / "d4_metadata.json"
    out_fasta.parent.mkdir(parents=True, exist_ok=True)

    fasta_lines = []
    strain_meta = []
    for label, acc, desc in STRAINS:
        fasta_lines.append(f">{label} {acc} | {desc}")
        fasta_lines.append(seqs[label])
        strain_meta.append(
            {
                "label": label,
                "accession": acc,
                "description": desc,
                "ncbi_header": records[acc].get("header", ""),
                "sequence": seqs[label],
            }
        )
    out_fasta.write_text("\n".join(fasta_lines) + "\n", encoding="utf-8")

    meta = {
        "dataset_id": "D4",
        "title": "6 chủng Coronavirus – Vùng Spike (NTD Δ69–70 + RBD S477N/T478K + RBD N501Y)",
        "reference_accession": "NC_045512.2",
        "length": len(next(iter(seqs.values()))),
        "blocks_1based_on_NC_045512_2": [
            {"name": "Spike NTD Δ69-70", "ref_start": 21763, "ref_end": 21770, "cols": "1..8"},
            {"name": "Spike RBD 477-479 (S477N/T478K)", "ref_start": 22991, "ref_end": 23000, "cols": "9..18"},
            {"name": "Spike RBD 500-502 (N501Y)", "ref_start": 23060, "ref_end": 23069, "cols": "19..28"},
        ],
        "candidate_trees": {
            "T_Alpha_Omicron": "((((Alpha,Omicron),Delta),Wuhan),(RaTG13,SARS_CoV));",
            "T_Wuhan_Alpha": "((((Wuhan,Alpha),Delta),Omicron),(RaTG13,SARS_CoV));",
            "T_Delta_Omicron": "((((Delta,Omicron),Alpha),Wuhan),(RaTG13,SARS_CoV));",
            "T_StarOut": "((((Wuhan,Delta),Alpha),Omicron),(RaTG13,SARS_CoV));",
        },
        "strains": strain_meta,
    }
    out_meta.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Wrote {out_fasta} and {out_meta}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--scratch",
        default=r"C:\Users\ADMIN\.gemini\antigravity\brain\64c808c0-dd4c-4724-8306-3fc57589be52\scratch",
    )
    parser.add_argument("--inspect", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    records = load_ncbi_records(Path(args.scratch))
    if args.write:
        write_d4_files(records)
    _, candidates = build_curated_d4(records)

    trees = {
        "T_Alpha_Omicron": "((((Alpha,Omicron),Delta),Wuhan),(RaTG13,SARS_CoV));",
        "T_Delta_Omicron": "((((Delta,Omicron),Alpha),Wuhan),(RaTG13,SARS_CoV));",
        "T_Wuhan_Alpha": "((((Wuhan,Alpha),Delta),Omicron),(RaTG13,SARS_CoV));",
        "T_StarOut": "((((Wuhan,Delta),Alpha),Omicron),(RaTG13,SARS_CoV));",
    }

    if args.inspect:
        for cname, seqs in candidates.items():
            print(f"\n=== {cname} (len={len(next(iter(seqs.values())))}) ===")
            for lbl, seq in seqs.items():
                print(f"  {lbl:10s}: {seq}")
            for pol in ("DROP_GAPS", "GAP_AS_5TH"):
                bt = fc.best_trees(trees, seqs, gap_policy=pol)
                sample_res = fc.parsimony_score(
                    fc.parse_newick(trees[bt["best_names"][0]]), seqs, gap_policy=pol
                )
                print(
                    f"  [{pol}] kept={sample_res['num_sites_kept']}, "
                    f"classes={sample_res['class_counts']}, lb={sample_res['lower_bound']}, "
                    f"best={bt['best_names']}@{bt['min_score']}, "
                    f"scores={{ {[(r['name'], r['score']) for r in bt['rankings']]} }}"
                )


if __name__ == "__main__":
    main()
