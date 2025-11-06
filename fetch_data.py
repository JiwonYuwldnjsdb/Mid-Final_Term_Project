from Bio import Entrez, SeqIO
import os, time, re

Entrez.email = "ts24059@ts.hs.kr"

RATE_LIMIT = 0.4
RETRIES = 3
RETRY_WAIT = 2

def esearch_ids(query, db="protein", retmax=50):
    for k in range(RETRIES):
        try:
            h = Entrez.esearch(db=db, term=query, retmax=retmax)
            rec = Entrez.read(h); h.close()
            return rec.get("IdList", [])
        except Exception as e:
            print(f"⚠️ 검색 실패({k+1}/{RETRIES}): {query} → {e}")
            time.sleep(RETRY_WAIT)
    return []

def efetch_best_fasta(ids, db="protein"):
    best, best_len, best_ref = None, -1, -1
    for _id in ids:
        try:
            h = Entrez.efetch(db=db, id=_id, rettype="fasta", retmode="text")
            rec = SeqIO.read(h, "fasta"); h.close()
            is_ref = 1 if re.match(r'^(N[MP]|X[MP]|Y[PW]|N[MR]|X[MR])_', rec.id) else 0
            L = len(rec.seq)
            if (is_ref, L) > (best_ref, best_len):
                best, best_ref, best_len = rec, is_ref, L
        except Exception as e:
            print(f"⚠️ 다운로드 실패 ID={_id}: {e}")
        time.sleep(RATE_LIMIT)
    return best

def fetch_one_species(species, gene, habitat, db, query_format, out_root="results"):
    out_dir = os.path.join(out_root, gene, habitat)
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{species.replace(' ', '_')}_{gene}.fasta")

    if os.path.isfile(out_path):
        print(f"↩️ Skip(이미 있음): {out_path}")
        return True

    query = query_format.format(species=species)
    ids = esearch_ids(query, db=db)
    if not ids:
        print(f"🚫 {species} ({gene}) 검색 결과 없음")
        with open("failed_log.txt", "a", encoding="utf-8") as f:
            f.write(f"{species},{gene},{habitat},no_result,{db}\n")
        return False

    rec = efetch_best_fasta(ids, db=db)
    if rec is None:
        print(f"🚫 {species} ({gene}) 다운로드 실패")
        with open("failed_log.txt", "a", encoding="utf-8") as f:
            f.write(f"{species},{gene},{habitat},download_fail,{db}\n")
        return False

    rec.id = f"{species.replace(' ', '_')}|{habitat}|{gene}"
    rec.description = f"{species} {gene} ({habitat})"
    SeqIO.write(rec, out_path, "fasta")
    print(f"✅ 저장 완료: {out_path}")
    time.sleep(RATE_LIMIT)
    return True

FW = [  # Freshwater species (담수어)
    "Danio rerio",               # 제브라피시
    "Cyprinus carpio",           # 잉어
    "Carassius auratus",         # 금붕어
    "Oncorhynchus mykiss",       # 무지개송어
    "Misgurnus anguillicaudatus",# 미꾸리
    "Labeo rohita",              # 로후 — 남아시아 담수
    "Ctenopharyngodon idella",   # 풀잉어
    "Pangasianodon hypophthalmus",  # 메콩메기 — 열대 담수
    "Oreochromis niloticus",     # 나일틸라피아 — 담수-기수
    "Ictalurus punctatus"       # 채널메기 — 북미 담수
]

EU = [  # euryhaline species (광염성)
    "Oryzias latipes",           # 메다카
    "Gasterosteus aculeatus",    # 세줄가시고기 — 북태평양
    "Mugil cephalus",            # 숭어
    "Scatophagus argus",         # 범돔
    "Fundulus heteroclitus",     # 킬리피쉬
    "Boleophthalmus pectinirostris",  # 진흙망둑
    "Oreochromis mossambicus",   # 모잠비크틸라피아
    "Chanos chanos",             # 방가스 (Milkfish)
    "Lates calcarifer",          # 염분전이형 해산어
    "Dicentrarchus labrax"
]

SW = [  # Seawater species (해수어)
    "Takifugu rubripes",         # 복어
    "Paralichthys olivaceus",    # 넙치
    "Pagrus major",              # 참돔
    "Scomber japonicus",         # 고등어
    "Seriola dumerili",          # 잿방어 — 태평양 분포
    "Acanthopagrus latus",       # 황감성돔
    "Seriola lalandi",           # 노란꼬리방어
    "Larimichthys crocea",       # 대황어
    "Trachinotus ovatus",        # 골든 폼파노 — 남중국해~서태평양
    "Cololabis saira"            # 꽁치 — 북태평양 회유성
]


def main():
    gene_name = "ATP1A1"
    db        = "protein"
    
    query_format = (
        "ATPase subunit alpha-1 {species} NOT isoform NOT variant NOT partial"
    )

    groups = [("FW", FW), ("EU", EU), ("SW", SW)]

    print(f"\n🧬 유전자: {gene_name} | DB: {db}")
    for habitat, species_list in groups:
        print(f"\n🌊 서식지 그룹: {habitat} ({len(species_list)}종)")
        for sp in species_list:
            fetch_one_species(sp, gene_name, habitat, db, query_format)

if __name__ == "__main__":
    main()
