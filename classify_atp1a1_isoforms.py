import os, re, csv, shutil, subprocess
from pathlib import Path
from Bio import SeqIO

# ===== 사용자 설정 =====
GENE           = "ATP1A1"                 # 분석할 유전자 폴더명
INPUT_ROOT     = Path("results")          # 다운로더 출력 루트
OUTPUT_ROOT    = Path("classified")       # 분류 결과 루트

REF_A1A_FASTA  = Path("ref/ATP1A1/refs_a1a.fasta")   # ★ 바꿔 넣기: α1a 참조 묶음
REF_A1B_FASTA  = Path("ref/ATP1A1/refs_a1b.fasta")   # ★ 바꿔 넣기: α1b 참조 묶음

BLASTP      = r"C:\Program Files\NCBI\blast-2.15.0+\bin\blastp.exe"
MAKEBLASTDB = r"C:\Program Files\NCBI\blast-2.15.0+\bin\makeblastdb.exe"

MARGIN         = 0.08   # a/b bitscore 비교시 우세 판정 임계(8%)
MIN_COV        = 0.60   # 커버리지(align length / max(slen, qlen)) 최소
MIN_IDENT      = 30.0   # %
MAX_EVALUE     = 1e-5

OUTFMT = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore slen qlen"
# =======================

def run(cmd: str) -> str:
    r = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"[CMD 실패]\n{cmd}\n-----\n{r.stderr}")
    return r.stdout

def ensure_blastdb(faa: Path, db_prefix: Path):
    db_ok = any((db_prefix.with_suffix(".pin").exists(),
                 db_prefix.with_suffix(".psq").exists(),
                 db_prefix.with_suffix(".phr").exists()))
    if not db_ok:
        print(f"[makeblastdb] {faa} → {db_prefix}")
        run(f'"{MAKEBLASTDB}" -in "{faa}" -dbtype prot -out "{db_prefix}"')

def blast_besthit(db_prefix: Path, query_faa: Path):
    cmd = f'"{BLASTP}" -query "{query_faa}" -db "{db_prefix}" -outfmt "{OUTFMT}" -max_target_seqs 5 -evalue {MAX_EVALUE}'
    out = run(cmd)

    best = None
    best_bits = -1.0
    for ln in out:
        cols = ln.split('\t')
        if len(cols) < 14: 
            continue
        qseqid, sseqid = cols[0], cols[1]
        pident   = float(cols[2])
        length   = int(cols[3])
        evalue   = float(cols[10])
        bitscore = float(cols[11])
        slen     = int(cols[12])
        qlen     = int(cols[13])
        cov = length / max(slen, qlen)
        if evalue <= MAX_EVALUE and pident >= MIN_IDENT and cov >= MIN_COV:
            if bitscore > best_bits:
                best_bits = bitscore
                best = {
                    "qseqid": qseqid, "sseqid": sseqid,
                    "pident": pident, "length": length,
                    "evalue": evalue, "bitscore": bitscore,
                    "slen": slen, "qlen": qlen, "cov": cov
                }
    return best  # 없으면 None

def classify_fasta(faa_path: Path, db_a: Path, db_b: Path):
    hit_a = blast_besthit(db_a, faa_path)
    hit_b = blast_besthit(db_b, faa_path)

    if not hit_a and not hit_b:
        return "ATP1A1_unknown", hit_a, hit_b

    if hit_a and not hit_b:
        return "ATP1A1a", hit_a, hit_b
    if hit_b and not hit_a:
        return "ATP1A1b", hit_a, hit_b

    a_bits = hit_a["bitscore"]; b_bits = hit_b["bitscore"]
    if a_bits >= b_bits * (1 + MARGIN):
        return "ATP1A1a", hit_a, hit_b
    elif b_bits >= a_bits * (1 + MARGIN):
        return "ATP1A1b", hit_a, hit_b
    else:
        return "ATP1A1_unknown", hit_a, hit_b

def normalize_header_and_write(src_faa: Path, dst_faa: Path, label: str, habitat: str):
    recs = list(SeqIO.parse(str(src_faa), "fasta"))
    if not recs:
        return
    rec = recs[0]
    # 파일명으로 종명 추출 (네 다운로더가 Species_GENE.fasta 형식)
    sp = src_faa.stem
    # 안전한 헤더로 정규화
    safe_sp = re.sub(r'[^A-Za-z0-9_]+', '_', sp)
    rec.id = f"{safe_sp}|{habitat}|{label}"
    rec.description = ""
    dst_faa.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(rec, str(dst_faa), "fasta")

def gather_candidate_fastas(input_root: Path, gene: str):
    """results/<gene>/<FW|EU|SW>/*.fasta 경로들을 (faa_path, habitat)로 yield"""
    gene_dir = input_root / gene
    if not gene_dir.exists():
        raise FileNotFoundError(f"입력 폴더가 없습니다: {gene_dir}")
    for habitat in ["FW", "EU", "SW"]:
        sub = gene_dir / habitat
        if not sub.exists(): 
            continue
        for faa in sub.glob("*.fasta"):
            yield faa, habitat

def main():
    # BLAST DB 준비
    workdir = OUTPUT_ROOT / "_db"
    workdir.mkdir(parents=True, exist_ok=True)
    db_a = workdir / "ref_a1a"
    db_b = workdir / "ref_a1b"
    ensure_blastdb(REF_A1A_FASTA, db_a)
    ensure_blastdb(REF_A1B_FASTA, db_b)

    # 출력 구조 준비
    out_gene_root = OUTPUT_ROOT / GENE
    report_csv = out_gene_root / "classification_report.csv"
    mega_concat = {
        "ATP1A1a": out_gene_root / "MEGA_ATP1A1a.fasta",
        "ATP1A1b": out_gene_root / "MEGA_ATP1A1b.fasta",
        "ATP1A1_unknown": out_gene_root / "MEGA_ATP1A1_unknown.fasta"
    }
    out_gene_root.mkdir(parents=True, exist_ok=True)
    # 기존 합본 파일 지우고 새로 생성
    for p in mega_concat.values():
        if p.exists(): p.unlink()

    # CSV 헤더
    with open(report_csv, "w", newline="", encoding="utf-8") as fcsv:
        w = csv.writer(fcsv)
        w.writerow([
            "file", "habitat", "label",
            "a_bitscore", "a_cov", "a_pident",
            "b_bitscore", "b_cov", "b_pident",
            "note"
        ])

        # 후보 순회
        for faa_path, habitat in gather_candidate_fastas(INPUT_ROOT, GENE):
            try:
                label, hit_a, hit_b = classify_fasta(faa_path, db_a, db_b)

                # 분류 결과 저장 경로: classified/<gene>/<habitat>/<label>/file.fasta
                out_faa = OUTPUT_ROOT / GENE / habitat / label / faa_path.name
                normalize_header_and_write(faa_path, out_faa, label, habitat)

                # MEGA용 합본에도 append
                with open(mega_concat[label], "a", encoding="utf-8") as fmega:
                    for rec in SeqIO.parse(str(out_faa), "fasta"):
                        SeqIO.write(rec, fmega, "fasta")

                a_bits = f"{hit_a['bitscore']:.1f}" if hit_a else ""
                a_cov  = f"{hit_a['cov']:.2f}" if hit_a else ""
                a_pid  = f"{hit_a['pident']:.1f}" if hit_a else ""
                b_bits = f"{hit_b['bitscore']:.1f}" if hit_b else ""
                b_cov  = f"{hit_b['cov']:.2f}" if hit_b else ""
                b_pid  = f"{hit_b['pident']:.1f}" if hit_b else ""

                w.writerow([str(faa_path), habitat, label, a_bits, a_cov, a_pid, b_bits, b_cov, b_pid, ""])
                print(f"✅ {faa_path.name}: {habitat} → {label}")

            except Exception as e:
                w.writerow([str(faa_path), habitat, "ERROR", "", "", "", "", "", "", str(e)])
                print(f"⚠️ 실패: {faa_path.name} → {e}")

    print("\n--- 완료 ---")
    print(f"CSV 리포트: {report_csv}")
    print(f"합본 FASTA: {mega_concat['ATP1A1a'].name}, {mega_concat['ATP1A1b'].name}, {mega_concat['ATP1A1_unknown'].name}")
    print(f"출력 폴더: {OUTPUT_ROOT / GENE} (FW/EU/SW별 & 라벨별 정리)")

if __name__ == "__main__":
    main()
