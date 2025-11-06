# classify_atp1a1_isoforms_noblast.py
# - BLAST 불필요: Biopython pairwise2 + BLOSUM62 전역정렬 점수로 α1a/α1b 분류
# - 입력: results/<gene>/<FW|EU|SW>/*.fasta   (다운로더 출력)
# - 출력: classified/<gene>/<FW|EU|SW>/<ATP1A1a|ATP1A1b|unknown>/*.fasta
#         + classification_report.csv, MEGA용 합본 FASTA 3종
#
# 필요: Biopython (pairwise2, SubsMat), Python 3.8+

import os, re, csv
from pathlib import Path
from typing import List, Tuple, Dict
from Bio import SeqIO
from Bio import pairwise2
from Bio.SubsMat import MatrixInfo as mat

# ===== 사용자 설정 =====
GENE           = "ATP1A1"                         # 분석 유전자 폴더명
INPUT_ROOT     = Path("results")                  # 다운로더 출력 루트
OUTPUT_ROOT    = Path("classified")               # 분류 결과 루트

REF_A1A_FASTA  = Path("ref/ATP1A1/refs_a1a.fasta")# ★ α1a 참조 묶음 (여러 종 포함)
REF_A1B_FASTA  = Path("ref/ATP1A1/refs_a1b.fasta")# ★ α1b 참조 묶음 (여러 종 포함)

# 분류 파라미터(필요시 조정)
MARGIN         = 0.08    # α1a/α1b 정규화 점수 차이 임계(8%)
MIN_LEN        = 600     # 후보 최소 길이(aa) — 너무 짧으면 unknown
MAX_LEN        = 1400    # 후보 최대 길이(aa)
MIN_DOM_FRAC   = 0.60    # 대략적 길이/보존 필터(정렬 커버리지 대용; 전처리용)

# 정렬 파라미터(전역 정렬)
MATRIX         = mat.blosum62
GAP_OPEN       = -10.0
GAP_EXTEND     = -0.5

# =======================

def read_fasta(faa: Path) -> List[SeqIO.SeqRecord]:
    return list(SeqIO.parse(str(faa), "fasta"))

def clean_seq(seq: str) -> str:
    # 아미노산 이외 문자는 제거/치환
    return re.sub(r'[^A-Z]', '', seq.upper().replace('U','C').replace('B','D').replace('Z','E').replace('J','L').replace('O','K'))

def load_refs(path: Path) -> List[str]:
    if not path.exists():
        raise FileNotFoundError(f"참조 FASTA 없음: {path}")
    seqs = []
    for rec in read_fasta(path):
        s = clean_seq(str(rec.seq))
        if len(s) >= MIN_LEN and len(s) <= MAX_LEN:
            seqs.append(s)
    if not seqs:
        raise ValueError(f"참조 FASTA에서 유효한 서열이 없음: {path}")
    return seqs

def norm_score(score: float, qlen: int, rlen: int) -> float:
    # 길이 편향 보정: 정렬 점수를 max(qlen, rlen)로 나눠 정규화
    denom = max(qlen, rlen)
    return score / denom if denom > 0 else 0.0

def best_norm_score_to_refs(query_seq: str, ref_seqs: List[str]) -> Tuple[float, Dict]:
    """query_seq를 모든 참조와 전역정렬하여 가장 높은 '정규화 점수' 반환"""
    q = clean_seq(query_seq)
    qlen = len(q)
    best = -1e9
    best_meta = {}
    for idx, r in enumerate(ref_seqs):
        rlen = len(r)
        # 너무 길이 차이가 심하면 스킵(대략적 필터)
        if qlen < MIN_LEN or qlen > MAX_LEN: 
            continue
        if max(qlen, rlen) == 0:
            continue
        # pairwise2 globalds (BLOSUM62, gap penalties)
        aln = pairwise2.align.globalds(q, r, MATRIX, GAP_OPEN, GAP_EXTEND, one_alignment_only=True, score_only=False)
        if not aln:
            continue
        score = aln[0].score
        nscore = norm_score(score, qlen, rlen)
        if nscore > best:
            # coverage 근사: 정렬 길이 / max(길이들)
            align_q, align_r, a_start, a_end, _ = aln[0]
            alen = len(align_q)  # gap 포함 길이
            cov = min(alen, max(qlen, rlen)) / max(qlen, rlen)
            best = nscore
            best_meta = {
                "ref_index": idx,
                "raw_score": score,
                "norm_score": nscore,
                "qlen": qlen,
                "rlen": rlen,
                "cov": cov
            }
    return (best if best != -1e9 else 0.0), best_meta

def gather_candidates(input_root: Path, gene: str):
    base = input_root / gene
    for habitat in ["FW", "EU", "SW"]:
        sub = base / habitat
        if not sub.exists(): 
            continue
        for faa in sub.glob("*.fasta"):
            yield faa, habitat

def normalize_header(rec: SeqIO.SeqRecord, habitat: str, label: str) -> SeqIO.SeqRecord:
    sp = rec.id.split()[0]
    sp = re.sub(r'[^A-Za-z0-9_]+', '_', sp)
    rec.id = f"{sp}|{habitat}|{label}"
    rec.description = ""
    return rec

def main():
    # 출력 준비
    out_root = OUTPUT_ROOT / GENE
    (out_root / "FW").mkdir(parents=True, exist_ok=True)
    (out_root / "EU").mkdir(parents=True, exist_ok=True)
    (out_root / "SW").mkdir(parents=True, exist_ok=True)
    for hab in ["FW","EU","SW"]:
        for lb in ["ATP1A1a","ATP1A1b","ATP1A1_unknown"]:
            (out_root / hab / lb).mkdir(parents=True, exist_ok=True)

    # MEGA 합본 초기화
    mega_paths = {
        "ATP1A1a": out_root / "MEGA_ATP1A1a.fasta",
        "ATP1A1b": out_root / "MEGA_ATP1A1b.fasta",
        "ATP1A1_unknown": out_root / "MEGA_ATP1A1_unknown.fasta",
    }
    for p in mega_paths.values():
        if p.exists(): p.unlink()

    # CSV 리포트 준비
    report_csv = out_root / "classification_report.csv"
    w = csv.writer(open(report_csv, "w", newline="", encoding="utf-8"))
    w.writerow(["file","habitat","label",
                "bestA_norm","bestA_cov","bestB_norm","bestB_cov",
                "qlen","note"])

    # 참조 로드
    ref_a1a = load_refs(REF_A1A_FASTA)
    ref_a1b = load_refs(REF_A1B_FASTA)

    # 후보 순회
    for faa_path, habitat in gather_candidates(INPUT_ROOT, GENE):
        try:
            recs = read_fasta(faa_path)
            if not recs:
                w.writerow([str(faa_path), habitat, "ERROR", "", "", "", "", "", "no records"])
                continue
            rec = recs[0]
            qseq = clean_seq(str(rec.seq))
            qlen = len(qseq)

            # 대략적 품질 필터
            if qlen < MIN_LEN or qlen > MAX_LEN:
                label = "ATP1A1_unknown"
                # 저장
                out_path = out_root / habitat / label / faa_path.name
                SeqIO.write(normalize_header(rec, habitat, label), str(out_path), "fasta")
                with open(mega_paths[label], "a") as fmega:
                    SeqIO.write(normalize_header(rec, habitat, label), fmega, "fasta")
                w.writerow([str(faa_path), habitat, label, "", "", "", "", qlen, "length filter"])
                print(f"⚠️ {faa_path.name}: length={qlen} → unknown")
                continue

            # α1a/α1b 참조와 정렬 점수 산출
            bestA, metaA = best_norm_score_to_refs(qseq, ref_a1a)
            bestB, metaB = best_norm_score_to_refs(qseq, ref_a1b)

            # 분류 결정
            if bestA==0 and bestB==0:
                label = "ATP1A1_unknown"
            elif bestA >= bestB * (1 + MARGIN):
                label = "ATP1A1a"
            elif bestB >= bestA * (1 + MARGIN):
                label = "ATP1A1b"
            else:
                label = "ATP1A1_unknown"

            # 저장
            out_path = out_root / habitat / label / faa_path.name
            SeqIO.write(normalize_header(rec, habitat, label), str(out_path), "fasta")
            with open(mega_paths[label], "a") as fmega:
                SeqIO.write(normalize_header(rec, habitat, label), fmega, "fasta")

            covA = f"{metaA['cov']:.2f}" if metaA else ""
            covB = f"{metaB['cov']:.2f}" if metaB else ""
            w.writerow([str(faa_path), habitat, label,
                        f"{bestA:.4f}" if bestA else "",
                        covA,
                        f"{bestB:.4f}" if bestB else "",
                        covB,
                        qlen, ""])
            print(f"✅ {faa_path.name}: {habitat} → {label} (A={bestA:.3f}, B={bestB:.3f})")

        except Exception as e:
            w.writerow([str(faa_path), habitat, "ERROR", "", "", "", "", "", str(e)])
            print(f"⚠️ 실패: {faa_path.name} → {e}")

    print("\n--- 완료 ---")
    print(f"CSV: {report_csv}")
    print(f"MEGA FASTA: {mega_paths['ATP1A1a'].name}, {mega_paths['ATP1A1b'].name}, {mega_paths['ATP1A1_unknown'].name}")
    print(f"출력: {out_root}/<FW|EU|SW>/<라벨>/")
    
if __name__ == "__main__":
    main()
