#!/usr/bin/env python3
"""
GenoMiner — aggregate public annotation for a gene or variant.

Input is explicit (rsID, HGVS / genomic, gene + protein change, or gene only)
so a protein or HGVS query is not sent through the rsID endpoint.

Sources:
- Ensembl VEP (consequence, SIFT, PolyPhen, AlphaMissense, CADD, SpliceAI)
- gnomAD (frequency and gene constraint)
- UniProt, GTEx, STRING
- ClinVar (closest record, plus other variants sorted by pathogenicity)
- HPO terms via Ensembl phenotype associations
- OMIM (cross-references always; full text when an API key is set)
- AlphaGenome Atlas (precomputed scores when the package and API key are set)
"""

from __future__ import annotations

import argparse
import csv
import html as html_mod
import io
import json
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any, Callable, Dict, List, Optional, Tuple
from urllib.parse import quote

import requests

HEADERS = {"User-Agent": "GenoMiner/1.1 (research tool)"}
TIMEOUT = (6, 22)
VEP_TIMEOUT = (6, 35)

AA1 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
    "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val",
}
AA3 = {v: k for k, v in AA1.items()}

CONFIG_PATH = os.path.join(os.path.expanduser("~"), ".genominer", "config.json")


def load_config() -> Dict[str, str]:
    try:
        with open(CONFIG_PATH, encoding="utf-8") as f:
            data = json.load(f)
        return data if isinstance(data, dict) else {}
    except Exception:
        return {}


def save_config(data: Dict[str, str]) -> None:
    os.makedirs(os.path.dirname(CONFIG_PATH), exist_ok=True)
    with open(CONFIG_PATH, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)
    try:
        os.chmod(CONFIG_PATH, 0o600)
    except Exception:
        pass


def get_json(url: str, params: Optional[Dict] = None, timeout=TIMEOUT, retries: int = 0) -> Optional[Any]:
    last_error = None
    for attempt in range(retries + 1):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=timeout)
            if r.status_code == 429 and attempt < retries:
                time.sleep(1.0 * (attempt + 1))
                continue
            r.raise_for_status()
            return r.json()
        except Exception as e:
            last_error = e
            if attempt < retries:
                time.sleep(0.8 * (attempt + 1))
                continue
            print(f"  [Warning] {url}: {last_error}", file=sys.stderr)
            return None
    return None


def post_json(url: str, payload: Dict, timeout=TIMEOUT) -> Optional[Any]:
    try:
        r = requests.post(
            url, json=payload, headers={**HEADERS, "Content-Type": "application/json", "Accept": "application/json"},
            timeout=timeout,
        )
        r.raise_for_status()
        return r.json()
    except Exception as e:
        print(f"  [Warning] POST {url}: {e}", file=sys.stderr)
        return None


class Query:
    def __init__(
        self,
        mode: str,
        label: str,
        rsid: Optional[str] = None,
        hgvs: Optional[str] = None,
        gene: Optional[str] = None,
        protein: Optional[str] = None,
        partner: Optional[str] = None,
    ):
        self.mode = mode
        self.label = label
        self.rsid = rsid
        self.hgvs = hgvs
        self.gene = gene
        self.protein = protein
        self.partner = partner.strip() if partner else None


def normalize_protein(raw: Optional[str]) -> Tuple[Optional[str], Optional[str], Optional[int]]:
    """Return (one-letter, three-letter, position) for a protein change."""
    if not raw:
        return None, None, None
    s = re.sub(r"^p\.", "", raw.strip(), flags=re.I)
    m = re.fullmatch(r"([A-Z])(\d+)([A-Z*X])", s)
    if m:
        a, pos, b = m.groups()
        b1 = "*" if b in "*X" else b
        b3 = "Ter" if b1 == "*" else AA1.get(b, b)
        return f"{a}{pos}{b1}", f"{AA1.get(a, a)}{pos}{b3}", int(pos)
    m = re.fullmatch(r"([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|\*)", s)
    if m:
        a3, pos, b3 = m.groups()
        a = AA3.get(a3, a3[0])
        b = "*" if b3 in ("Ter", "*") else AA3.get(b3, b3[0])
        return f"{a}{pos}{b}", f"{a3}{pos}{'Ter' if b == '*' else b3}", int(pos)
    m = re.search(r"(\d+)", s)
    return s, s, int(m.group(1)) if m else None


def parse_genomic(text: str) -> Optional[Tuple[str, int, str, str]]:
    s = text.strip()
    s = re.sub(r"^chr", "", s, flags=re.I)
    patterns = [
        r"([0-9]+|X|Y|MT|M):g\.(\d+)([ACGT]+)>([ACGT]+)",
        r"([0-9]+|X|Y|MT|M):(\d+):([ACGT]+)>([ACGT]+)",
        r"([0-9]+|X|Y|MT|M):(\d+):([ACGT]+):([ACGT]+)",
        r"([0-9]+|X|Y|MT|M)-(\d+)-([ACGT]+)-([ACGT]+)",
    ]
    for pat in patterns:
        m = re.fullmatch(pat, s, flags=re.I)
        if m:
            chrom, pos, ref, alt = m.groups()
            chrom = "M" if chrom.upper() == "MT" else chrom.upper()
            return chrom, int(pos), ref.upper(), alt.upper()
    return None


def parse_auto(text: str, partner: Optional[str] = None) -> Query:
    text = (text or "").strip()
    if re.fullmatch(r"rs\d+", text, flags=re.I):
        return Query("rsid", text, rsid=text, partner=partner)
    if parse_genomic(text) or re.search(r":[cgnp]\.", text, flags=re.I):
        return Query("hgvs", text, hgvs=text, partner=partner)
    m = re.match(
        r"^([A-Za-z][A-Za-z0-9\-]*)\s+(?:p\.)?([A-Za-z*][A-Za-z0-9*]+)$",
        text,
    )
    if m and re.search(r"\d", m.group(2)):
        gene, protein = m.group(1), m.group(2)
        return Query("protein", text, gene=gene, protein=protein, partner=partner)
    if re.fullmatch(r"[A-Za-z][A-Za-z0-9\-.]{0,30}", text):
        return Query("gene", text, gene=text, partner=partner)
    return Query("hgvs", text, hgvs=text, partner=partner)


def make_query(
    mode: str,
    text: str = "",
    gene: Optional[str] = None,
    protein: Optional[str] = None,
    partner: Optional[str] = None,
) -> Query:
    mode = (mode or "auto").lower()
    if mode == "auto":
        return parse_auto(text, partner)
    if mode == "rsid":
        rs = text.strip()
        if not re.fullmatch(r"rs\d+", rs, flags=re.I):
            raise ValueError("Enter an rsID like rs121913529.")
        return Query("rsid", rs, rsid=rs, partner=partner)
    if mode == "hgvs":
        hgvs = text.strip()
        if not hgvs:
            raise ValueError("Enter an HGVS or genomic change (for example NM_004333.6:c.1799T>A).")
        return Query("hgvs", hgvs, hgvs=hgvs, partner=partner)
    if mode == "protein":
        gene = (gene or "").strip()
        protein = (protein or "").strip()
        if not gene or not protein:
            raise ValueError("Enter both a gene symbol and a protein change (for example BRAF and V600E).")
        label = f"{gene} p.{protein}"
        return Query("protein", label, gene=gene, protein=protein, partner=partner)
    if mode == "gene":
        gene = (gene or text or "").strip()
        if not gene:
            raise ValueError("Enter a gene symbol.")
        return Query("gene", gene, gene=gene, partner=partner)
    raise ValueError(f"Unknown input mode: {mode}")


# ---------------------------------------------------------------------------
# Ensembl VEP — one endpoint for the chosen input type
# ---------------------------------------------------------------------------
VEP_PARAMS = {
    "content-type": "application/json",
    "AlphaMissense": 1,
    "CADD": "snv_indels",
    "SpliceAI": 1,
    "canonical": 1,
    "protein": 1,
    "domains": 1,
    "numbers": 1,
    "hgvs": 1,
    "transcript_version": 1,
}


def _vep_first(url: str) -> Optional[Dict]:
    result = get_json(url, VEP_PARAMS, timeout=VEP_TIMEOUT)
    if isinstance(result, list) and result:
        return result[0]
    if isinstance(result, dict) and result.get("error"):
        print(f"  [Warning] VEP: {result.get('error')}", file=sys.stderr)
    return None


def query_ensembl_vep(q: Query) -> Optional[Dict]:
    base = "https://rest.ensembl.org"
    if q.mode == "gene":
        return None
    if q.mode == "rsid" and q.rsid:
        return _vep_first(f"{base}/vep/human/id/{quote(q.rsid)}")
    if q.mode == "hgvs" and q.hgvs:
        genomic = parse_genomic(q.hgvs)
        if genomic:
            chrom, pos, _ref, alt = genomic
            region = f"{chrom}:{pos}-{pos}:1"
            hit = _vep_first(f"{base}/vep/human/region/{quote(region)}/{quote(alt)}")
            if hit:
                return hit
        return _vep_first(f"{base}/vep/human/hgvs/{quote(q.hgvs)}")
    if q.mode == "protein" and q.gene and q.protein:
        _one, three, _pos = normalize_protein(q.protein)
        hgvs = f"{q.gene}:p.{three or q.protein}"
        hit = _vep_first(f"{base}/vep/human/hgvs/{quote(hgvs)}")
        if hit:
            return hit
        if three and three != q.protein:
            return _vep_first(f"{base}/vep/human/hgvs/{quote(q.gene + ':p.' + q.protein)}")
    return None


def canonical_consequence(vep: Optional[Dict]) -> Optional[Dict]:
    if not vep:
        return None
    cons = vep.get("transcript_consequences") or []
    return next((c for c in cons if c.get("canonical") == 1), cons[0] if cons else None)


def gene_from_vep(vep: Optional[Dict], fallback: Optional[str]) -> Optional[str]:
    can = canonical_consequence(vep)
    if can and can.get("gene_symbol"):
        return can["gene_symbol"]
    if vep and vep.get("transcript_consequences"):
        sym = vep["transcript_consequences"][0].get("gene_symbol")
        if sym:
            return sym
    return fallback


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def allele_pairs_from_vep(vep: Optional[Dict]) -> Tuple[Optional[str], Optional[int], List[Tuple[str, str]]]:
    """Genomic (forward-strand) ref/alt pairs. Protein HGVS comes back on the transcript strand."""
    if not vep or not vep.get("seq_region_name") or not vep.get("start"):
        return None, None, []
    chrom = str(vep.get("seq_region_name")).replace("chr", "")
    pos = int(vep["start"])
    parts = [p for p in str(vep.get("allele_string") or "").split("/") if p]
    dna = [p for p in parts if p and set(p.upper()) <= set("ACGT")]
    if len(dna) < 2:
        return chrom, pos, []
    strand = vep.get("strand") or 1
    pairs: List[Tuple[str, str]] = []
    if strand == -1 and len(dna) == 2:
        pairs.append((_revcomp(dna[0]), _revcomp(dna[1])))
    else:
        ref = dna[0]
        for alt in dna[1:]:
            pairs.append((ref, alt))
    # Prefer the alt that matches the queried amino-acid change, when several exist.
    wanted = None
    can = canonical_consequence(vep)
    if can and can.get("amino_acids") and "/" in str(can.get("amino_acids")):
        _ref_aa, alt_aa = str(can["amino_acids"]).split("/", 1)
        if len(alt_aa) == 1:
            wanted = alt_aa
    if wanted and strand != -1:
        ranked = []
        for ref, alt in pairs:
            rank = 1
            for c in vep.get("transcript_consequences") or []:
                if c.get("variant_allele") == alt and str(c.get("amino_acids") or "").endswith("/" + wanted):
                    rank = 0
                    break
            ranked.append((rank, ref, alt))
        ranked.sort(key=lambda row: row[0])
        pairs = [(ref, alt) for _rank, ref, alt in ranked]
    return chrom, pos, pairs


# ---------------------------------------------------------------------------
# UniProt, GTEx, STRING, gnomAD
# ---------------------------------------------------------------------------
def get_uniprot_data(gene_symbol: str) -> Optional[Dict]:
    params = {
        "query": f"gene_exact:{gene_symbol} AND organism_id:9606 AND reviewed:true",
        "fields": "accession,id,protein_name,gene_names,cc_function,cc_subcellular_location,"
                  "ft_domain,ft_region,ft_binding,ft_act_site,length,sequence",
        "format": "json",
        "size": 1,
    }
    data = get_json("https://rest.uniprot.org/uniprotkb/search", params)
    if data and data.get("results"):
        return data["results"][0]
    return None


def extract_uniprot_summary(up: Dict) -> Dict:
    summary = {
        "accession": up.get("primaryAccession"),
        "name": (up.get("proteinDescription") or {}).get("recommendedName", {}).get("fullName", {}).get("value"),
        "function": [],
        "subcellular": [],
        "domains": [],
        "length": (up.get("sequence") or {}).get("length"),
    }
    for comment in up.get("comments") or []:
        if comment.get("commentType") == "FUNCTION":
            summary["function"].extend(t.get("value", "") for t in comment.get("texts") or [])
        if comment.get("commentType") == "SUBCELLULAR LOCATION":
            for loc in comment.get("subcellularLocations") or []:
                name = (loc.get("location") or {}).get("value")
                if name:
                    summary["subcellular"].append(name)
    for feat in up.get("features") or []:
        if feat.get("type") in ("Domain", "Region", "Binding site", "Active site"):
            start = (feat.get("location") or {}).get("start", {}).get("value")
            end = (feat.get("location") or {}).get("end", {}).get("value")
            summary["domains"].append(f"{feat.get('type')}: {feat.get('description')} ({start}-{end})")
    return summary


def get_gtex_gencode_id(gene_symbol: str) -> Optional[str]:
    data = get_json(
        "https://gtexportal.org/api/v2/reference/gene",
        {"geneId": gene_symbol, "datasetId": "gtex_v8"},
    )
    if data and data.get("data"):
        return data["data"][0].get("gencodeId")
    return None


def get_gtex_expression(gencode_id: Optional[str]) -> List[Dict]:
    if not gencode_id:
        return []
    data = get_json(
        "https://gtexportal.org/api/v2/expression/clusteredMedianGeneExpression",
        {"gencodeId": gencode_id, "datasetId": "gtex_v8"},
    )
    rows = (data or {}).get("medianGeneExpression") or []
    return sorted(rows, key=lambda x: x.get("median") or 0, reverse=True)


def get_string_interactions(gene_symbol: str, limit: int = 8, score: int = 700) -> List[Dict]:
    data = get_json(
        "https://string-db.org/api/json/interaction_partners",
        {
            "identifiers": gene_symbol,
            "species": 9606,
            "limit": limit,
            "required_score": score,
            "caller_identity": "genominer",
        },
    )
    if isinstance(data, list):
        return sorted(data, key=lambda x: x.get("score") or 0, reverse=True)
    return []


def get_string_pair(gene_a: str, gene_b: str) -> List[Dict]:
    """Edges in STRING directly connecting two genes. Retries with no score cutoff."""
    params = {
        "identifiers": f"{gene_a}\r{gene_b}",
        "species": 9606,
        "caller_identity": "genominer",
    }
    data = get_json("https://string-db.org/api/json/network", params)
    if isinstance(data, list) and data:
        return data
    data = get_json("https://string-db.org/api/json/network", {**params, "required_score": 0})
    return data if isinstance(data, list) else []


def gnomad_post(query: str, variables: Dict) -> Optional[Dict]:
    try:
        r = requests.post(
            "https://gnomad.broadinstitute.org/api",
            json={"query": query, "variables": variables},
            headers=HEADERS,
            timeout=TIMEOUT,
        )
        r.raise_for_status()
        return (r.json() or {}).get("data")
    except Exception as e:
        print(f"  [Warning] gnomAD: {e}", file=sys.stderr)
        return None


def get_gnomad_constraint(gene_symbol: str) -> Optional[Dict]:
    query = """
    query GeneConstraint($gene_symbol: String!, $reference_genome: ReferenceGenomeId!) {
      gene(gene_symbol: $gene_symbol, reference_genome: $reference_genome) {
        gnomad_constraint {
          pli oe_lof oe_lof_lower oe_lof_upper obs_lof exp_lof mis_z syn_z
        }
      }
    }
    """
    data = gnomad_post(query, {"gene_symbol": gene_symbol, "reference_genome": "GRCh38"})
    gene = (data or {}).get("gene") or {}
    return gene.get("gnomad_constraint")


def get_gnomad_frequency(chrom: str, pos: int, ref: str, alt: str) -> Optional[Dict]:
    variant_id = f"{chrom}-{pos}-{ref}-{alt}"
    query = """
    query VariantFreq($variantId: String!, $dataset: DatasetId!) {
      variant(variantId: $variantId, dataset: $dataset) {
        variant_id
        exome { af ac an ac_hom }
        genome { af ac an ac_hom }
      }
    }
    """
    data = gnomad_post(query, {"variantId": variant_id, "dataset": "gnomad_r4"})
    return (data or {}).get("variant")


def _first_gnomad_hit(chrom: str, pos: int, pairs: List[Tuple[str, str]]) -> Tuple[Optional[str], Optional[str], Optional[Dict]]:
    for pair_ref, pair_alt in pairs[:4]:
        hit = get_gnomad_frequency(chrom, pos, pair_ref, pair_alt)
        if hit:
            return pair_ref, pair_alt, hit
    if pairs:
        return pairs[0][0], pairs[0][1], None
    return None, None, None


def extract_gnomad_summary(constraint: Optional[Dict], freq: Optional[Dict]) -> Dict:
    summary: Dict[str, Any] = {
        "loeuf": None, "pli": None, "oe_lof": None, "obs_lof": None,
        "exp_lof": None, "mis_z": None, "exome_af": None, "exome_ac": None,
        "exome_an": None, "exome_nhom": None, "genome_af": None,
    }
    if constraint:
        summary.update({
            "loeuf": constraint.get("oe_lof_upper"),
            "pli": constraint.get("pli"),
            "oe_lof": constraint.get("oe_lof"),
            "obs_lof": constraint.get("obs_lof"),
            "exp_lof": constraint.get("exp_lof"),
            "mis_z": constraint.get("mis_z"),
        })
    if freq:
        ex = freq.get("exome") or {}
        gn = freq.get("genome") or {}
        summary["exome_af"] = ex.get("af")
        summary["exome_ac"] = ex.get("ac")
        summary["exome_an"] = ex.get("an")
        summary["exome_nhom"] = ex.get("ac_hom")
        summary["genome_af"] = gn.get("af")
    return summary


# ---------------------------------------------------------------------------
# ClinVar
# ---------------------------------------------------------------------------
def pathogenicity_rank(sig: Optional[str]) -> int:
    """Lower is more pathogenic."""
    t = (sig or "").lower()
    if not t or t == "n/a":
        return 9
    has_path = "pathogenic" in t
    has_benign = "benign" in t
    has_likely = "likely" in t
    conflict = "conflict" in t
    if has_path and not has_likely and not conflict and not has_benign:
        return 0
    if "likely pathogenic" in t or "pathogenic/likely pathogenic" in t:
        return 1
    if has_path and conflict:
        return 2
    if "risk" in t:
        return 3
    if "uncertain" in t:
        return 4
    if conflict:
        return 5
    if "likely benign" in t or (has_benign and has_likely and not has_path):
        return 6
    if has_benign and not has_path:
        return 7
    return 8


def _clinvar_sig(rec: Dict) -> Tuple[str, str]:
    clin_sig, review = "N/A", "N/A"
    for key in ("germline_classification", "clinical_significance", "oncogenicity_classification"):
        blob = rec.get(key) or {}
        if isinstance(blob, dict) and (blob.get("description") or blob.get("clinical_significance")):
            clin_sig = blob.get("description") or blob.get("clinical_significance") or clin_sig
            review = blob.get("review_status") or review
            break
    return clin_sig, review


def _clinvar_record(uid: str, rec: Dict) -> Dict:
    clin_sig, review = _clinvar_sig(rec)
    traits = [t.get("name") for t in rec.get("trait_set") or [] if isinstance(t, dict) and t.get("name")]
    hgvs = rec.get("hgvs")
    hgvs_list: List[str] = []
    if isinstance(hgvs, dict):
        raw = hgvs.get("hgvs") or []
        hgvs_list = raw if isinstance(raw, list) else [str(raw)]
    elif isinstance(hgvs, list):
        hgvs_list = [str(x) for x in hgvs]
    return {
        "variation_id": uid,
        "title": rec.get("title") or "",
        "clinical_significance": clin_sig,
        "review_status": review,
        "conditions": traits,
        "hgvs": hgvs_list,
        "protein_change": rec.get("protein_change") or "",
        "rank": pathogenicity_rank(clin_sig),
    }


def clinvar_esearch(term: str, retmax: int) -> List[str]:
    data = get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        {"db": "clinvar", "term": term, "retmax": retmax, "retmode": "json", "tool": "genominer"},
        retries=3,
    )
    time.sleep(0.4)
    if not data:
        return []
    return (data.get("esearchresult") or {}).get("idlist") or []


def clinvar_esummary(ids: List[str]) -> List[Dict]:
    if not ids:
        return []
    data = get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
        {"db": "clinvar", "id": ",".join(ids), "retmode": "json", "tool": "genominer"},
        timeout=(6, 40),
        retries=3,
    )
    time.sleep(0.4)
    result = (data or {}).get("result") or {}
    rows = []
    for uid in ids:
        rec = result.get(uid)
        if isinstance(rec, dict):
            rows.append(_clinvar_record(uid, rec))
    return rows


def clinvar_search(term: str, retmax: int) -> List[Dict]:
    return clinvar_esummary(clinvar_esearch(term, retmax))


def _record_blob(rec: Dict) -> str:
    parts = [rec.get("title") or "", rec.get("protein_change") or ""]
    parts.extend(rec.get("hgvs") or [])
    return " ".join(str(p) for p in parts).lower()


def closeness_score(rec: Dict, q: Query, one: Optional[str], three: Optional[str], pos: Optional[int], rsid: Optional[str]) -> int:
    blob = _record_blob(rec)
    score = 0
    if rsid and rsid.lower() in blob:
        score = max(score, 100)
    if q.hgvs and q.hgvs.lower() in blob:
        score = max(score, 95)
    prot = (rec.get("protein_change") or "").upper().replace("P.", "")
    if one and one.upper().replace("*", "X") in prot.replace("*", "X"):
        score = max(score, 90)
    if one and one.lower().replace("*", "") in blob:
        score = max(score, 88)
    if three and three.lower() in blob:
        score = max(score, 90)
    if pos and re.search(rf"\b{pos}\b", blob):
        score = max(score, 55)
    if q.gene and q.gene.lower() in blob and score == 0:
        score = 10
    return score


def collect_clinvar(q: Query, gene: Optional[str], one: Optional[str], three: Optional[str], pos: Optional[int], rsid: Optional[str]) -> Tuple[Optional[Dict], List[Dict]]:
    targeted: List[str] = []
    if rsid:
        targeted.append(rsid)
    if q.hgvs:
        targeted.append(q.hgvs)
    if gene and one:
        targeted.append(f"{gene}[gene] AND {one}")
    if gene and three and three != one:
        targeted.append(f"{gene}[gene] AND {three}")
    closest_rows: List[Dict] = []
    seen = set()
    for term in targeted:
        for row in clinvar_search(term, 6):
            if row["variation_id"] not in seen:
                seen.add(row["variation_id"])
                closest_rows.append(row)

    gene_rows: List[Dict] = []
    if gene:
        terms = [f"{gene}[gene] AND pathogenic[clinsig] AND single_gene[prop]"]
        limits = [25]
        ids: List[str] = []
        id_seen = set()
        for term, limit in zip(terms, limits):
            for uid in clinvar_esearch(term, limit):
                if uid not in id_seen:
                    id_seen.add(uid)
                    ids.append(uid)
        gene_rows = clinvar_esummary(ids)
        def _shape(rec: Dict) -> int:
            title = rec.get("title") or ""
            if "p." in title or "c." in title or rec.get("protein_change"):
                return 0
            if title.lower().startswith("grch") or "copy number" in title.lower():
                return 2
            return 1

        gene_rows.sort(key=lambda r: (r["rank"], _shape(r), r["title"]))

    best = None
    best_score = 0
    pool = closest_rows + gene_rows
    for rec in pool:
        sc = closeness_score(rec, q, one, three, pos, rsid)
        rec["closeness"] = max(rec.get("closeness") or 0, sc)
        if sc > best_score:
            best_score = sc
            best = rec
    if best_score < 55:
        best = None
    return best, gene_rows


# ---------------------------------------------------------------------------
# HPO (via Ensembl phenotype ontology accessions) and OMIM
# ---------------------------------------------------------------------------
def get_hpo(gene_symbol: str, rsid: Optional[str]) -> Dict[str, List[Dict]]:
    data = get_json(
        f"https://rest.ensembl.org/phenotype/gene/homo_sapiens/{quote(gene_symbol)}",
        {"content-type": "application/json"},
        timeout=(6, 40),
    )
    variant_hits: List[Dict] = []
    gene_map: Dict[str, Dict] = {}
    if not isinstance(data, list):
        return {"variant": [], "gene": []}
    for entry in data:
        accessions = [a for a in (entry.get("ontology_accessions") or []) if str(a).startswith("HP:")]
        if not accessions:
            continue
        desc = entry.get("description") or ""
        source = entry.get("source") or ""
        variation = entry.get("Variation") or ""
        for acc in accessions:
            item = {"id": acc, "description": desc, "source": source, "variation": variation}
            if rsid and str(variation).lower() == rsid.lower():
                variant_hits.append(item)
            prev = gene_map.get(acc)
            if prev is None or (desc and not prev.get("description")):
                gene_map[acc] = item
    gene_hits = sorted(gene_map.values(), key=lambda x: (x["description"] or x["id"]).lower())
    return {"variant": variant_hits, "gene": gene_hits}


def get_mim_xrefs(gene_symbol: str) -> List[Dict]:
    lookup = get_json(
        f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{quote(gene_symbol)}",
        {"content-type": "application/json"},
    )
    ens_id = (lookup or {}).get("id")
    if not ens_id:
        return []
    xrefs = get_json(
        f"https://rest.ensembl.org/xrefs/id/{ens_id}",
        {"content-type": "application/json"},
    )
    rows = []
    if isinstance(xrefs, list):
        for x in xrefs:
            db = x.get("dbname") or ""
            if db in ("MIM_GENE", "MIM_MORBID"):
                rows.append({
                    "db": db,
                    "mim": str(x.get("primary_id") or ""),
                    "description": x.get("description") or "",
                })
    return rows


def get_mygene_summary(gene_symbol: str) -> Optional[str]:
    data = get_json(
        "https://mygene.info/v3/query",
        {"q": f"symbol:{gene_symbol}", "species": "human", "size": 1, "fields": "symbol,name,summary,MIM"},
    )
    hits = (data or {}).get("hits") or []
    if hits:
        return hits[0].get("summary")
    return None


def _omim_entries(payload: Any) -> List[Dict]:
    omim = (payload or {}).get("omim") if isinstance(payload, dict) else None
    if not isinstance(omim, dict):
        return []
    container = omim.get("searchResponse") or omim
    return [row.get("entry") for row in (container.get("entryList") or []) if isinstance(row, dict) and row.get("entry")]


def _clean_omim_text(text: str, limit: int = 700) -> str:
    text = re.sub(r"\{\.[^}]*\}", "", text or "")
    text = re.sub(r"<[^>]+>", "", text)
    text = re.sub(r"\s+", " ", text).strip()
    if len(text) > limit:
        text = text[:limit].rsplit(" ", 1)[0] + "…"
    return text


def fetch_omim_entries(mim_numbers: List[str], api_key: str) -> List[Dict]:
    if not api_key or not mim_numbers:
        return []
    params = [("format", "json"), ("apiKey", api_key), ("include", "text:description,geneMap,clinicalSynopsis,titles")]
    for mim in mim_numbers[:6]:
        params.append(("mimNumber", mim))
    data = get_json("https://api.omim.org/api/entry", params)
    summaries = []
    for entry in _omim_entries(data):
        titles = entry.get("titles") or {}
        texts = []
        for block in entry.get("textSectionList") or []:
            sec = block.get("textSection") if isinstance(block, dict) else None
            if not isinstance(sec, dict):
                continue
            name = sec.get("textSectionName") or "text"
            if name.lower() not in ("description", "text", "clinical features", "molecular genetics"):
                continue
            cleaned = _clean_omim_text(sec.get("textSectionContent") or "")
            if cleaned:
                texts.append(f"{name}: {cleaned}")
        phenotypes = []
        gene_map = entry.get("geneMap") or {}
        for block in gene_map.get("phenotypeMapList") or []:
            ph = block.get("phenotypeMap") if isinstance(block, dict) else None
            if not isinstance(ph, dict):
                continue
            label = ph.get("phenotype") or ""
            mim = ph.get("phenotypeMimNumber")
            inh = ph.get("phenotypeInheritance")
            bit = label
            if mim:
                bit += f" (MIM {mim})"
            if inh:
                bit += f"; {inh}"
            if bit:
                phenotypes.append(bit)
        synopsis_bits = []
        synopsis = entry.get("clinicalSynopsis") or {}
        if isinstance(synopsis, dict):
            for key in ("inheritance", "growth", "headAndNeck", "cardiovascular", "neoplasia", "molecularBasis"):
                val = synopsis.get(key)
                if isinstance(val, str) and val.strip():
                    synopsis_bits.append(f"{key}: {_clean_omim_text(val, 240)}")
                elif isinstance(val, dict):
                    flat = "; ".join(f"{k}: {v}" for k, v in list(val.items())[:4] if isinstance(v, str))
                    if flat:
                        synopsis_bits.append(f"{key}: {_clean_omim_text(flat, 240)}")
        summaries.append({
            "mim": str(entry.get("mimNumber") or ""),
            "title": titles.get("preferredTitle") or "",
            "texts": texts[:2],
            "phenotypes": phenotypes[:12],
            "synopsis": synopsis_bits[:4],
        })
    return summaries


# ---------------------------------------------------------------------------
# AlphaGenome Atlas
# ---------------------------------------------------------------------------
ATLAS_KEY_URL = "https://alphagenome.google/api"
ATLAS_DOCS_URL = "https://www.alphagenomedocs.com/"


def atlas_browser_url(chrom: str, pos: int, ref: str, alt: str) -> str:
    chrom = chrom if str(chrom).startswith("chr") else f"chr{chrom}"
    q = quote(f"{chrom}:{pos}:{ref}>{alt}", safe="")
    return f"https://deepmind.google.com/science/alphagenome/atlas?q={q}&m=variant"


def _adata_lines(name: str, ad: Any) -> List[str]:
    import numpy as np

    lines = []
    X = np.asarray(ad.X, dtype=float)
    flat = X.ravel()
    flat = flat[np.isfinite(flat)]
    if flat.size == 0:
        return [f"- **{name}**: no numeric scores returned"]
    qtxt = ""
    layers = getattr(ad, "layers", None) or {}
    if "quantiles" in layers:
        q = np.asarray(layers["quantiles"], dtype=float).ravel()
        q = q[np.isfinite(q)]
        if q.size:
            qtxt = f"; max |quantile| {float(np.max(np.abs(q))):.3f}"
    lines.append(
        f"- **{name}**: max |score| {float(np.max(np.abs(flat))):.4g} "
        f"({flat.size} value{'s' if flat.size != 1 else ''}){qtxt}"
    )
    if flat.size == 1:
        lines.append(f"  - value: {float(flat[0]):.6g}")
    var = getattr(ad, "var", None)
    if var is not None and getattr(var, "shape", (0, 0))[0] and X.ndim == 2 and X.shape[1] == len(var):
        name_col = next((c for c in var.columns if str(c).lower() in ("name", "feature", "biosample_name")), None)
        if name_col is None and len(var.columns):
            name_col = var.columns[0]
        if name_col is not None:
            mags = np.nanmax(np.abs(X), axis=0)
            order = list(np.argsort(-mags))
            shown = 0
            for i in order:
                if not np.isfinite(mags[i]):
                    continue
                label = var.iloc[i][name_col]
                raw = float(X[0, i]) if X.shape[0] == 1 else float(np.nanmax(X[:, i]))
                lines.append(f"  - {label}: {raw:.4g}")
                shown += 1
                if shown >= 12:
                    break
    return lines


def query_alphagenome(chrom: str, pos: int, ref: str, alt: str, api_key: str, gene: Optional[str]) -> Tuple[str, List[str]]:
    """Returns (status, markdown lines). status is ok / no_package / error."""
    if len(ref) != 1 or len(alt) != 1:
        return "skip", ["- Atlas lookup covers single-nucleotide variants. This allele is not an SNV, so no score was requested."]
    try:
        from alphagenome.atlas import atlas
        from alphagenome.data import genome
    except Exception:
        return "no_package", []
    chrom_s = chrom if str(chrom).startswith("chr") else f"chr{chrom}"
    variant = genome.Variant.from_str(f"{chrom_s}:{pos}:{ref}>{alt}")
    client = atlas.create(api_key, timeout=30)
    scorers = ["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"]
    try:
        scores = client.query_variant(variant, requested_scorers=scorers, gene_names=[gene] if gene else None)
    except Exception as first:
        try:
            scores = client.query_variant(variant, requested_scorers=["AVI_SCORE"])
        except Exception as second:
            return "error", [f"- Atlas query failed: {second}"]
        else:
            lines = [f"- Feature-importance scorer was not returned ({first})."]
            for name, ad in scores.items():
                lines.extend(_adata_lines(name, ad))
            return "ok", lines
    lines: List[str] = []
    for name in scorers:
        if name in scores:
            lines.extend(_adata_lines(name, scores[name]))
    for name, ad in scores.items():
        if name not in scorers:
            lines.extend(_adata_lines(name, ad))
    if not lines:
        lines.append("- The Atlas client returned no scores for this variant.")
    return "ok", lines


# ---------------------------------------------------------------------------
# PubMed and ClinGen
# ---------------------------------------------------------------------------
_VALIDITY_ORDER = {
    "definitive": 0,
    "strong": 1,
    "moderate": 2,
    "limited": 3,
    "disputed": 4,
    "refuted": 5,
    "no known disease relationship": 6,
}


def _cached_download(url: str, name: str, max_age: int = 86400) -> str:
    folder = os.path.join(os.path.expanduser("~"), ".genominer", "cache")
    path = os.path.join(folder, name)
    try:
        if os.path.exists(path) and time.time() - os.path.getmtime(path) < max_age:
            with open(path, encoding="utf-8") as f:
                return f.read()
    except Exception:
        pass
    r = requests.get(url, headers=HEADERS, timeout=(6, 60))
    r.raise_for_status()
    os.makedirs(folder, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write(r.text)
    return r.text


def _clingen_rows(url: str, cache_name: str) -> List[Dict[str, str]]:
    text = _cached_download(url, cache_name)
    lines = text.splitlines()
    start = next((i for i, line in enumerate(lines) if line.startswith('"GENE SYMBOL"')), None)
    if start is None:
        return []
    return list(csv.DictReader(io.StringIO("\n".join(lines[start:]))))


def get_clingen(gene_symbol: str) -> Dict[str, Any]:
    gene = gene_symbol.upper()
    validity = _clingen_rows(
        "https://search.clinicalgenome.org/kb/gene-validity/download",
        "gene-validity.csv",
    )
    dosage = _clingen_rows(
        "https://search.clinicalgenome.org/kb/gene-dosage/download",
        "gene-dosage.csv",
    )
    rows = [r for r in validity if (r.get("GENE SYMBOL") or "").upper() == gene]
    rows.sort(key=lambda r: _VALIDITY_ORDER.get((r.get("CLASSIFICATION") or "").lower(), 9))
    dose = next((r for r in dosage if (r.get("GENE SYMBOL") or "").upper() == gene), None)
    return {"validity": rows, "dosage": dose}


def get_pubmed(gene: Optional[str], one: Optional[str], three: Optional[str], rsid: Optional[str]) -> List[Dict]:
    bits = []
    if one:
        bits.append(f"{one}[Title/Abstract]")
    if three and three.lower() != (one or "").lower():
        bits.append(f"{three}[Title/Abstract]")
    if gene and bits:
        # Require the protein change in the title so reviews that only mention it in passing drop out.
        title_bits = []
        if one:
            title_bits.append(f"{one}[Title]")
        if three and three.lower() != (one or "").lower():
            title_bits.append(f"{three}[Title]")
        term = f"{gene}[Title/Abstract] AND ({' OR '.join(title_bits)})"
    elif rsid:
        term = f"{rsid}[Title/Abstract]"
    elif gene:
        term = f"{gene}[Title] AND (mutation[Title] OR variant[Title])"
    else:
        return []
    search = get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        {"db": "pubmed", "term": term, "retmax": 5, "retmode": "json", "sort": "relevance", "tool": "genominer"},
        retries=2,
    )
    ids = ((search or {}).get("esearchresult") or {}).get("idlist") or []
    if not ids:
        return []
    time.sleep(0.35)
    summary = get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
        {"db": "pubmed", "id": ",".join(ids), "retmode": "json", "tool": "genominer"},
        retries=2,
    )
    result = (summary or {}).get("result") or {}
    papers = []
    for uid in ids:
        rec = result.get(uid)
        if not isinstance(rec, dict):
            continue
        authors = rec.get("authors") or []
        first = ""
        if authors and isinstance(authors[0], dict):
            first = authors[0].get("name") or ""
        if len(authors) > 1 and first:
            first = f"{first} et al."
        papers.append({
            "pmid": uid,
            "title": (rec.get("title") or "").rstrip("."),
            "authors": first or rec.get("sortfirstauthor") or "",
            "journal": rec.get("fulljournalname") or rec.get("source") or "",
            "date": rec.get("pubdate") or "",
        })
    return papers


class Report(str):
    """Markdown report with a structured summary attached for the printable page."""

    summary: Dict[str, Any]

    def __new__(cls, text: str, summary: Dict[str, Any]):
        obj = str.__new__(cls, text)
        obj.summary = summary
        return obj


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
def _step(progress: Optional[Callable[[str], None]], message: str) -> None:
    if progress:
        try:
            progress(message)
        except Exception:
            pass


def _run_labeled(jobs: List[Tuple[str, Callable[[], Any]]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    if not jobs:
        return out
    with ThreadPoolExecutor(max_workers=min(8, len(jobs))) as pool:
        futures = {pool.submit(fn): name for name, fn in jobs}
        for fut in as_completed(futures):
            name = futures[fut]
            try:
                out[name] = fut.result()
            except Exception as e:
                print(f"  [Warning] {name}: {e}", file=sys.stderr)
                out[name] = None
    return out


def _build_summary(q, can, gene, chrom, pos, ref, alt, one, three, gsum, closest, up_raw, validity_rows, dosage_row, papers) -> Dict[str, Any]:
    protein_name = None
    if up_raw:
        protein_name = extract_uniprot_summary(up_raw).get("name")
    predictors = []
    if can:
        if can.get("sift_prediction"):
            predictors.append(f"SIFT {can.get('sift_prediction')}")
        if can.get("polyphen_prediction"):
            predictors.append(f"PolyPhen {str(can.get('polyphen_prediction')).replace('_', ' ')}")
        if can.get("am_class"):
            score = can.get("am_pathogenicity")
            bit = f"AlphaMissense {can.get('am_class')}"
            if score is not None:
                bit += f" ({float(score):.2f})"
            predictors.append(bit)
        if can.get("cadd_phred") is not None:
            predictors.append(f"CADD {can.get('cadd_phred')}")
        spliceai = can.get("spliceai") or {}
        if spliceai:
            max_ds = max(spliceai.get(k) or 0 for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL"))
            predictors.append(f"SpliceAI max {max_ds:.3f}")
    af_text = None
    if gsum.get("exome_af") is not None:
        af_text = f"{gsum['exome_af']:.2e} ({gsum['exome_ac'] or 0:,}/{gsum['exome_an'] or 0:,}"
        if gsum.get("exome_nhom") is not None:
            af_text += f"; {gsum['exome_nhom']} homozygotes"
        af_text += ")"
    loeuf_text = None
    if gsum.get("loeuf") is not None:
        loeuf = gsum["loeuf"]
        label = "highly constrained" if loeuf < 0.35 else ("constrained" if loeuf < 0.6 else "tolerant of loss of function")
        loeuf_text = f"{loeuf:.3f} — {label}"
    validity = []
    for row in validity_rows or []:
        validity.append({
            "disease": row.get("DISEASE LABEL") or "",
            "classification": row.get("CLASSIFICATION") or "",
            "moi": row.get("MOI") or "",
            "url": row.get("ONLINE REPORT") or "",
            "date": (row.get("CLASSIFICATION DATE") or "")[:10],
        })
    dosage = None
    if dosage_row:
        dosage = {
            "hi": dosage_row.get("HAPLOINSUFFICIENCY") or "",
            "ts": dosage_row.get("TRIPLOSENSITIVITY") or "",
            "url": dosage_row.get("ONLINE REPORT") or "",
        }
    clinvar = None
    if closest:
        clinvar = {
            "sig": closest.get("clinical_significance") or "",
            "review": closest.get("review_status") or "",
            "title": closest.get("title") or "",
            "id": closest.get("variation_id") or "",
        }
    return {
        "title": q.label,
        "date": time.strftime("%Y-%m-%d"),
        "gene": gene,
        "protein_name": protein_name,
        "consequence": (can.get("consequence_terms") or [None])[0] if can else (None if q.mode != "gene" else "gene-level query"),
        "consequence_list": ", ".join(can.get("consequence_terms") or []) if can else "",
        "assembly": "GRCh38" if chrom else "",
        "location": f"{chrom}:{pos}" if chrom and pos else "",
        "alleles": f"{ref}>{alt}" if ref and alt else "",
        "hgvsc": can.get("hgvsc") if can else "",
        "hgvsp": can.get("hgvsp") if can else (f"p.{three}" if three else (f"p.{one}" if one else "")),
        "transcript": can.get("transcript_id") if can else "",
        "af": af_text,
        "loeuf": loeuf_text,
        "pli": f"{gsum['pli']:.3f}" if gsum.get("pli") is not None else None,
        "predictors": predictors,
        "clinvar": clinvar,
        "validity": validity,
        "dosage": dosage,
        "papers": papers or [],
        "paper_scope": "variant" if (one or three or (q.mode == "rsid")) else "gene",
    }


def _summary_markdown(s: Dict[str, Any]) -> str:
    rows = []
    rows.append("## Summary")
    rows.append("*Printable overview. Use Open in Browser, then print, for the one-page layout.*\n")
    ident = []
    if s.get("gene"):
        name = f" — {s['protein_name']}" if s.get("protein_name") else ""
        ident.append(f"- **Gene**: {s['gene']}{name}")
    if s.get("location"):
        ident.append(f"- **Genomic**: {s.get('assembly') or 'GRCh38'} {s['location']} {s.get('alleles') or ''}".rstrip())
    if s.get("hgvsc") or s.get("hgvsp"):
        ident.append("- **Transcript change**: " + " · ".join(x for x in (s.get("hgvsc"), s.get("hgvsp")) if x))
    if s.get("consequence_list"):
        ident.append(f"- **Consequence**: {s['consequence_list']}")
    rows.extend(ident)
    rows.append("")
    if s.get("clinvar"):
        cv = s["clinvar"]
        review = f" ({cv['review']})" if cv.get("review") and cv["review"] != "N/A" else ""
        rows.append(f"- **ClinVar**: {cv['sig']}{review}")
    elif s.get("paper_scope"):
        rows.append("- **ClinVar**: no close record for this query")
    if s.get("af"):
        rows.append(f"- **gnomAD exomes**: {s['af']}")
    if s.get("loeuf") or s.get("pli"):
        bits = []
        if s.get("loeuf"):
            bits.append(f"LOEUF {s['loeuf']}")
        if s.get("pli"):
            bits.append(f"pLI {s['pli']}")
        rows.append("- **Constraint**: " + "; ".join(bits))
    if s.get("predictors"):
        rows.append("- **Predictors**: " + "; ".join(s["predictors"]))
    if s.get("dosage"):
        d = s["dosage"]
        rows.append(f"- **ClinGen dosage**: haploinsufficiency — {d['hi']}; triplosensitivity — {d['ts']}")
    if s.get("validity"):
        rows.append("- **ClinGen gene–disease validity**:")
        for row in s["validity"][:6]:
            moi = f" ({row['moi']})" if row.get("moi") else ""
            rows.append(f"  - {row['disease']} — {row['classification']}{moi}")
    if s.get("papers"):
        scope = "this variant" if s.get("paper_scope") == "variant" else "this gene"
        rows.append(f"- **Papers** ({scope}):")
        for i, paper in enumerate(s["papers"], 1):
            cite = ", ".join(bit for bit in (paper["authors"], paper["journal"], paper["date"]) if bit)
            rows.append(f"  {i}. {paper['title']}" + (f" — {cite}" if cite else ""))
    return "\n".join(rows)


def build_report(
    variant_input: str = "",
    mode: str = "auto",
    partner: Optional[str] = None,
    gene: Optional[str] = None,
    protein: Optional[str] = None,
    omim_key: Optional[str] = None,
    alphagenome_key: Optional[str] = None,
    progress: Optional[Callable[[str], None]] = None,
) -> str:
    q = make_query(mode, variant_input, gene, protein, partner)
    cfg = load_config()
    omim_key = (omim_key or os.environ.get("OMIM_API_KEY") or cfg.get("omim_api_key") or "").strip()
    alphagenome_key = (alphagenome_key or os.environ.get("ALPHAGENOME_API_KEY") or cfg.get("alphagenome_api_key") or "").strip()

    lines: List[str] = []
    lines.append(f"# GenoMiner Report: {q.label}")
    lines.append(f"*Generated on {time.strftime('%Y-%m-%d %H:%M UTC')} · input type: {q.mode}*\n")
    lines.append("---\n")

    _step(progress, "Querying Ensembl VEP…")
    vep = query_ensembl_vep(q)
    can = canonical_consequence(vep)
    gene_symbol = gene_from_vep(vep, q.gene)
    chrom, pos, pairs = allele_pairs_from_vep(vep)
    ref, alt = pairs[0] if pairs else (None, None)
    rsid = q.rsid
    if not rsid and vep and str(vep.get("id") or "").startswith("rs"):
        rsid = str(vep.get("id"))

    one = three = None
    aa_pos = None
    if q.protein:
        one, three, aa_pos = normalize_protein(q.protein)
    if can and can.get("amino_acids") and can.get("protein_start"):
        parts = str(can["amino_acids"]).split("/")
        if len(parts) == 2 and len(parts[0]) == 1 and len(parts[1]) == 1:
            one = one or f"{parts[0]}{can['protein_start']}{parts[1]}"
            aa_pos = aa_pos or can.get("protein_start")
            _o, three_from_vep, _p = normalize_protein(one)
            three = three or three_from_vep

    lines.append("## 1. Variant identification (Ensembl VEP)")
    if q.mode == "gene":
        lines.append(f"- **Gene**: {gene_symbol}")
        lines.append("- Gene-only query: variant consequence, frequency, and AlphaGenome scores need an rsID, HGVS, or protein change.")
    elif vep and can:
        lines.append(f"- **Most severe consequence**: {vep.get('most_severe_consequence', 'N/A')}")
        lines.append(f"- **Assembly**: {vep.get('assembly_name', 'N/A')}")
        lines.append(f"- **Location**: {vep.get('seq_region_name')}:{vep.get('start')}-{vep.get('end')}")
        if vep.get("id"):
            lines.append(f"- **ID**: {vep.get('id')}")
        if ref and alt:
            lines.append(f"- **Genomic alleles**: {ref}>{alt}")
        lines.append(f"- **Gene**: {gene_symbol} ({can.get('gene_id', 'N/A')})")
        lines.append(f"- **Transcript**: {can.get('transcript_id')}")
        lines.append(f"- **Consequence**: {', '.join(can.get('consequence_terms') or [])}")
        if can.get("hgvsc"):
            lines.append(f"- **HGVSc**: {can.get('hgvsc')}")
        if can.get("hgvsp"):
            lines.append(f"- **HGVSp**: {can.get('hgvsp')}")
        if can.get("amino_acids"):
            lines.append(f"- **Protein change**: {can.get('amino_acids')} at position {can.get('protein_start')}")
        lines.append("\n### Computational predictions")
        if "sift_prediction" in can:
            lines.append(f"- **SIFT**: {can.get('sift_prediction')} (score: {can.get('sift_score')})")
        if "polyphen_prediction" in can:
            lines.append(f"- **PolyPhen**: {can.get('polyphen_prediction')} (score: {can.get('polyphen_score')})")
        if can.get("am_pathogenicity") is not None:
            lines.append(f"- **AlphaMissense**: {float(can['am_pathogenicity']):.3f} → {can.get('am_class', 'N/A')}")
        if "cadd_phred" in can:
            lines.append(f"- **CADD PHRED**: {can.get('cadd_phred')}")
        spliceai = can.get("spliceai") or {}
        if spliceai:
            scores = [spliceai.get(k) or 0 for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL")]
            max_ds = max(scores)
            interp = (
                "high confidence splice-altering" if max_ds >= 0.8 else
                "likely splice-altering" if max_ds >= 0.5 else
                "possible splice effect" if max_ds >= 0.2 else
                "unlikely to affect splicing"
            )
            lines.append(f"- **SpliceAI** max Δ: {max_ds:.3f} → *{interp}*")
        if can.get("domains"):
            names = []
            for d in can["domains"]:
                name = d.get("name") or d.get("dbname") or ""
                if name and not re.match(r"^[0-9][a-z0-9]{3}$", str(name), re.I):
                    names.append(str(name))
            unique = list(dict.fromkeys(names))
            if unique:
                lines.append(f"- **Overlapping domains/features**: {', '.join(unique[:12])}")
    elif vep:
        lines.append(f"- Location: {vep.get('seq_region_name')}:{vep.get('start')}")
        lines.append(f"- Most severe consequence: {vep.get('most_severe_consequence', 'N/A')}")
        lines.append("- No transcript consequence was returned.")
    else:
        lines.append("*No VEP annotation. Check the input type: rsIDs use the rs form, coding changes use HGVS, and protein changes use Gene + protein.*")
    lines.append("\n---\n")

    _step(progress, "Querying gnomAD, ClinVar, ClinGen, PubMed, and other sources…")
    jobs: List[Tuple[str, Callable[[], Any]]] = []
    if gene_symbol:
        jobs.append(("constraint", lambda: get_gnomad_constraint(gene_symbol)))
        jobs.append(("uniprot", lambda: get_uniprot_data(gene_symbol)))
        jobs.append(("gtex_id", lambda: get_gtex_gencode_id(gene_symbol)))
        jobs.append(("string", lambda: get_string_interactions(gene_symbol)))
        jobs.append(("hpo", lambda: get_hpo(gene_symbol, rsid)))
        jobs.append(("mim", lambda: get_mim_xrefs(gene_symbol)))
        jobs.append(("mygene", lambda: get_mygene_summary(gene_symbol)))
        jobs.append(("clingen", lambda: get_clingen(gene_symbol)))
    jobs.append(("pubmed", lambda: get_pubmed(gene_symbol, one, three, rsid)))
    if gene_symbol and q.partner:
        jobs.append(("string_pair", lambda: get_string_pair(gene_symbol, q.partner)))
    if chrom and pos and pairs:
        jobs.append(("freq", lambda: _first_gnomad_hit(chrom, pos, pairs)))
    jobs.append(("clinvar", lambda: collect_clinvar(q, gene_symbol, one, three, aa_pos, rsid)))
    fetched = _run_labeled(jobs)

    gtex_expr: List[Dict] = []
    if fetched.get("gtex_id"):
        _step(progress, "Querying GTEx expression…")
        gtex_expr = get_gtex_expression(fetched.get("gtex_id"))

    mim_rows = fetched.get("mim") or []
    omim_full: List[Dict] = []
    if omim_key and mim_rows:
        _step(progress, "Querying OMIM…")
        gene_mims = [r["mim"] for r in mim_rows if r["db"] == "MIM_GENE" and r["mim"]]
        morbid = [r["mim"] for r in mim_rows if r["db"] == "MIM_MORBID" and r["mim"]]
        omim_full = fetch_omim_entries((gene_mims or morbid)[:1] + morbid[:4], omim_key)

    constraint = fetched.get("constraint")
    freq_hit = fetched.get("freq") or (None, None, None)
    if isinstance(freq_hit, tuple) and len(freq_hit) == 3:
        hit_ref, hit_alt, freq = freq_hit
        if freq and hit_ref and hit_alt:
            ref, alt = hit_ref, hit_alt
    else:
        freq = freq_hit if isinstance(freq_hit, dict) else None
    gsum = extract_gnomad_summary(constraint, freq)

    ag_status, ag_lines = "no_key", []
    if alphagenome_key and chrom and pos and ref and alt:
        _step(progress, "Querying AlphaGenome Atlas…")
        try:
            ag_status, ag_lines = query_alphagenome(chrom, pos, ref, alt, alphagenome_key, gene_symbol)
        except Exception as e:
            ag_status, ag_lines = "error", [f"- Atlas query failed: {e}"]

    lines.append("## 2. Population frequency and gene constraint (gnomAD)")
    if not gene_symbol:
        lines.append("*Gene symbol not available.*")
    else:
        if gsum["loeuf"] is not None:
            loeuf = gsum["loeuf"]
            interp = "highly constrained" if loeuf < 0.35 else ("constrained" if loeuf < 0.6 else "tolerant")
            lines.append(f"- **LOEUF** (oe_lof_upper): {loeuf:.3f} → *{interp}*")
            if gsum["pli"] is not None:
                lines.append(f"- **pLI**: {gsum['pli']:.3f}")
            if gsum["oe_lof"] is not None and gsum["obs_lof"] is not None and gsum["exp_lof"] is not None:
                lines.append(f"- **Observed / expected LoF**: {gsum['obs_lof']} / {gsum['exp_lof']:.1f} (oe = {gsum['oe_lof']:.3f})")
            if gsum["mis_z"] is not None:
                lines.append(f"- **Missense Z**: {gsum['mis_z']:.2f}")
        else:
            lines.append("*No gene constraint data returned.*")
        if gsum["exome_af"] is not None:
            lines.append(
                f"- **Exome AF** (gnomAD v4): {gsum['exome_af']:.2e} "
                f"({gsum['exome_ac'] or 0}/{gsum['exome_an'] or 0} alleles"
                + (f"; {gsum['exome_nhom']} homozygotes" if gsum.get("exome_nhom") is not None else "")
                + ")"
            )
            if gsum["genome_af"] is not None:
                lines.append(f"- **Genome AF**: {gsum['genome_af']:.2e}")
        elif q.mode == "gene":
            lines.append("- *No variant alleles to look up.*")
        else:
            lines.append("- *Variant not found in gnomAD v4, or the allele string was missing.*")
        lines.append(f"\nFull data: https://gnomad.broadinstitute.org/gene/{gene_symbol}?dataset=gnomad_r4")
    lines.append("\n---\n")

    lines.append("## 3. Protein function (UniProt)")
    up_raw = fetched.get("uniprot")
    if up_raw:
        up = extract_uniprot_summary(up_raw)
        lines.append(f"- **UniProt accession**: {up['accession']}")
        lines.append(f"- **Protein name**: {up['name']}")
        lines.append(f"- **Length**: {up['length']} aa")
        for fn in (up["function"] or [])[:2]:
            lines.append(f"- **Function**: {fn}")
        if up["subcellular"]:
            lines.append(f"- **Subcellular location**: {', '.join(up['subcellular'][:5])}")
        if up["domains"]:
            lines.append("- **Domains / features**:")
            for d in up["domains"][:8]:
                lines.append(f"  - {d}")
        if aa_pos:
            lines.append(f"\n*Variant amino-acid position: {aa_pos}.*")
    elif gene_symbol:
        lines.append("*No reviewed UniProt entry found.*")
    else:
        lines.append("*Gene symbol not available.*")
    lines.append("\n---\n")

    lines.append("## 4. Tissue expression (GTEx median TPM)")
    if gtex_expr:
        unit = gtex_expr[0].get("unit") or "TPM"
        lines.append(f"Top tissues (GTEx v8, {unit}):\n")
        for e in gtex_expr[:12]:
            tissue = str(e.get("tissueSiteDetailId") or "").replace("_", " ")
            lines.append(f"- **{tissue}**: {round(e.get('median') or 0, 2)} {unit}")
        lines.append(f"\n*(Top 12 of {len(gtex_expr)} tissues)*")
        if gene_symbol:
            lines.append(f"\nFull data: https://gtexportal.org/home/gene/{gene_symbol}")
    elif gene_symbol:
        lines.append("*No GTEx expression data returned.*")
    else:
        lines.append("*Gene symbol not available.*")
    lines.append("\n---\n")

    lines.append("## 5. Protein interactions (STRING)")
    partners = fetched.get("string") or []
    if partners:
        lines.append(f"High-confidence partners (score ≥ 0.7) for **{gene_symbol}**:\n")
        for p in partners:
            lines.append(f"- **{p.get('preferredName_B', '?')}** (combined score: {float(p.get('score') or 0):.3f})")
        lines.append(f"\n[View full network on STRING](https://string-db.org/cgi/network?identifiers={gene_symbol}&species=9606)")
    elif gene_symbol:
        lines.append("*No high-confidence interactions returned.*")
    else:
        lines.append("*Gene symbol not available.*")

    lines.append("\n### Direct interaction with a second gene")
    if not q.partner:
        lines.append("- No second gene was entered. Add one in the GUI (or `--partner`) to test a pairwise STRING edge.")
    elif not gene_symbol:
        lines.append("*Need the first gene before a pairwise lookup.*")
    else:
        edges = fetched.get("string_pair") or []
        wanted = {gene_symbol.upper(), q.partner.upper()}
        direct = [
            e for e in edges
            if {str(e.get("preferredName_A") or "").upper(), str(e.get("preferredName_B") or "").upper()} == wanted
            or wanted.issubset({str(e.get("preferredName_A") or "").upper(), str(e.get("preferredName_B") or "").upper()})
        ]
        use = direct or edges
        if not use:
            lines.append(f"- STRING reports **no interaction** between **{gene_symbol}** and **{q.partner}**.")
        else:
            lines.append(f"Edges involving **{gene_symbol}** and **{q.partner}**:\n")
            channels = (
                ("score", "combined"), ("escore", "experimental"), ("dscore", "database"),
                ("tscore", "text mining"), ("ascore", "coexpression"), ("nscore", "neighborhood"),
                ("fscore", "fusion"), ("pscore", "co-occurrence"),
            )
            for e in use[:6]:
                a = e.get("preferredName_A")
                b = e.get("preferredName_B")
                lines.append(f"- **{a} — {b}**")
                bits = []
                for key, label in channels:
                    val = e.get(key)
                    if isinstance(val, (int, float)) and val > 0:
                        bits.append(f"{label} {float(val):.3f}")
                if bits:
                    lines.append(f"  - {', '.join(bits)}")
        lines.append(
            f"\n[STRING network for both genes](https://string-db.org/cgi/network?identifiers={quote(gene_symbol)}%0d{quote(q.partner)}&species=9606)"
        )
    lines.append("\n---\n")

    closest, others = fetched.get("clinvar") or (None, [])
    lines.append("## 6. Closest ClinVar record")
    if q.mode == "gene":
        lines.append("*This was a gene-only query, so there is no single variant to match. See the gene list below.*")
    elif closest:
        lines.append(f"- **{closest['title']}**")
        lines.append(f"  - Clinical significance: {closest['clinical_significance']} ({closest['review_status']})")
        if closest.get("conditions"):
            lines.append(f"  - Conditions: {', '.join(closest['conditions'][:4])}")
        if closest.get("protein_change"):
            lines.append(f"  - Protein change: {closest['protein_change']}")
        if closest.get("hgvs"):
            lines.append(f"  - HGVS: {closest['hgvs'][0]}")
        lines.append(f"  - [ClinVar {closest['variation_id']}](https://www.ncbi.nlm.nih.gov/clinvar/variation/{closest['variation_id']})")
        lines.append("\n*This is the aggregate ClinVar record (VCV) whose title, HGVS, rsID, or protein change is the closest match to the query — not an individual submitter SCV.*")
    else:
        lines.append("*No ClinVar record was close enough to call a match (no shared rsID, HGVS, or amino-acid position).*")
    lines.append("\n---\n")

    lines.append("## 7. Other ClinVar variants in this gene")
    lines.append("*Sorted by aggregate clinical significance, most pathogenic first. The list is a sample (pathogenic, likely pathogenic, and other single-gene records), not every ClinVar entry.*\n")
    if not gene_symbol:
        lines.append("*Gene symbol not available.*")
    elif not others:
        lines.append("*No ClinVar records returned for this gene.*")
    else:
        for cv in others[:20]:
            conds = ", ".join(cv["conditions"][:3]) if cv["conditions"] else "N/A"
            lines.append(f"- **{cv['title']}**")
            lines.append(f"  - Clinical significance: {cv['clinical_significance']} ({cv['review_status']})")
            lines.append(f"  - Conditions: {conds}")
            if cv.get("hgvs"):
                lines.append(f"  - HGVS: {cv['hgvs'][0]}")
        if len(others) > 20:
            lines.append(f"\n*Showing 20 of {len(others)} fetched records.*")
    lines.append("\n---\n")

    lines.append("## 8. HPO phenotypes")
    hpo = fetched.get("hpo") or {}
    variant_hpo = hpo.get("variant") or []
    gene_hpo = hpo.get("gene") or []
    if not gene_symbol:
        lines.append("*Gene symbol not available.*")
    else:
        if rsid and variant_hpo:
            lines.append(f"HPO terms on Ensembl phenotype rows for **{rsid}**:\n")
            seen_v = set()
            for item in variant_hpo:
                if item["id"] in seen_v:
                    continue
                seen_v.add(item["id"])
                lines.append(f"- [{item['id']}](https://hpo.jax.org/browse/term/{item['id']}): {item['description']} ({item['source']})")
            lines.append("")
        elif rsid:
            lines.append(f"*No HPO accession was attached specifically to {rsid} in the Ensembl phenotype table.*\n")
        if gene_hpo:
            lines.append(f"HPO terms associated with **{gene_symbol}** (unique accessions from Ensembl phenotype sources):\n")
            for item in gene_hpo[:30]:
                lines.append(f"- [{item['id']}](https://hpo.jax.org/browse/term/{item['id']}): {item['description']} ({item['source']})")
            if len(gene_hpo) > 30:
                lines.append(f"\n*Showing 30 of {len(gene_hpo)} unique HPO terms.*")
        else:
            lines.append("*No HPO accessions returned for this gene.*")
    lines.append("\n---\n")

    lines.append("## 9. OMIM (summarized)")
    if not gene_symbol:
        lines.append("*Gene symbol not available.*")
    else:
        summary = fetched.get("mygene")
        if summary:
            lines.append(f"- **NCBI gene summary**: {summary}")
        gene_mims = [r for r in mim_rows if r["db"] == "MIM_GENE"]
        morbid = [r for r in mim_rows if r["db"] == "MIM_MORBID"]
        if gene_mims:
            for r in gene_mims:
                lines.append(f"- **Gene MIM**: [{r['mim']}](https://omim.org/entry/{r['mim']}) {r['description']}")
        if morbid:
            lines.append("- **Phenotype MIM records** (names from the Ensembl cross-reference):")
            for r in morbid:
                desc = r["description"].split(";;")[0]
                lines.append(f"  - [{r['mim']}](https://omim.org/entry/{r['mim']}) {desc}")
        if not mim_rows and not summary:
            lines.append("*No OMIM cross-reference or gene summary returned.*")
        if omim_full:
            lines.append("\n### Text retrieved with your OMIM API key")
            lines.append("*Short excerpts for local use. OMIM content is copyright Johns Hopkins University.*\n")
            for entry in omim_full:
                title = entry["title"] or f"MIM {entry['mim']}"
                lines.append(f"- **[{entry['mim']}](https://omim.org/entry/{entry['mim']})** {title}")
                for ph in entry["phenotypes"]:
                    lines.append(f"  - Phenotype: {ph}")
                for text in entry["texts"]:
                    lines.append(f"  - {text}")
                for bit in entry["synopsis"]:
                    lines.append(f"  - Clinical synopsis {bit}")
        elif not omim_key:
            lines.append(
                "\n*Full OMIM narrative, gene map, and clinical synopsis need a free academic API key. "
                "Request one at [omim.org/api](https://omim.org/api) (for-profit reuse needs a Johns Hopkins license). "
                "Paste the key in the GUI or set `OMIM_API_KEY`. Until then, the phenotype names above are the public cross-references, not OMIM article text.*"
            )
        else:
            lines.append("\n*OMIM key was set, but the entry call returned nothing. Check the key and that the MIM number is valid.*")
    lines.append("\n---\n")

    lines.append("## 10. AlphaGenome Atlas")
    lines.append(
        "*Precomputed effect of a single-nucleotide change on expression, chromatin, splicing, and related outputs, "
        "plus the AlphaGenome Variant Impact (AVI) score. Research use only — not for clinical decisions.*\n"
    )
    lines.append(f"- **Request a key** (free for non-commercial use): sign in at [{ATLAS_KEY_URL}]({ATLAS_KEY_URL}) and create an API key.")
    lines.append("- **Install the client** used to fetch scores: `pip install alphagenome`")
    lines.append("- **Provide the key** in the GUI, or export `ALPHAGENOME_API_KEY`. Docs: " + ATLAS_DOCS_URL)
    if chrom and pos and ref and alt:
        url = atlas_browser_url(chrom, pos, ref, alt)
        lines.append(f"- **Atlas page for this variant**: [open viewer]({url})")
        if not alphagenome_key:
            lines.append("- No API key is configured, so numeric Atlas scores were not requested.")
        elif ag_status == "no_package":
            lines.append("- A key is set, but the `alphagenome` package is not installed in this Python. Run `pip install alphagenome` and annotate again.")
        else:
            lines.extend(ag_lines or ["- No scores returned."])
    elif q.mode == "gene":
        lines.append("- A gene symbol alone is not enough. Use an rsID, HGVS, or protein change so coordinates and alleles are known.")
    else:
        lines.append("- Coordinates or alleles were not available, so no Atlas link or score was built.")
    lines.append("\n---\n")

    clingen = fetched.get("clingen") or {}
    validity_rows = clingen.get("validity") or []
    dosage_row = clingen.get("dosage")
    lines.append("## ClinGen")
    if not gene_symbol:
        lines.append("*Gene symbol not available.*")
    elif not validity_rows and not dosage_row:
        lines.append(f"*No ClinGen gene-disease validity or dosage curation for **{gene_symbol}**.*")
    else:
        if validity_rows:
            lines.append("Gene–disease validity:\n")
            for row in validity_rows:
                disease = row.get("DISEASE LABEL") or "Unspecified disease"
                klass = row.get("CLASSIFICATION") or "n/a"
                moi = row.get("MOI") or ""
                date = (row.get("CLASSIFICATION DATE") or "")[:10]
                url = row.get("ONLINE REPORT") or ""
                moi_bit = f", {moi}" if moi else ""
                date_bit = f", classified {date}" if date else ""
                if url:
                    lines.append(f"- **{disease}**: {klass}{moi_bit}{date_bit} — [report]({url})")
                else:
                    lines.append(f"- **{disease}**: {klass}{moi_bit}{date_bit}")
        else:
            lines.append("*No gene–disease validity curation.*")
        if dosage_row:
            hi = dosage_row.get("HAPLOINSUFFICIENCY") or "not assessed"
            ts = dosage_row.get("TRIPLOSENSITIVITY") or "not assessed"
            url = dosage_row.get("ONLINE REPORT") or ""
            lines.append(f"\nDosage sensitivity: haploinsufficiency — {hi}; triplosensitivity — {ts}.")
            if url:
                lines.append(f"\n[ClinGen dosage page]({url})")
        else:
            lines.append("\n*No dosage-sensitivity curation.*")
    lines.append("\n---\n")

    papers = fetched.get("pubmed") or []
    lines.append("## Published reports (PubMed)")
    if one or three:
        lines.append(f"*Search: {gene_symbol or ''} plus {one or three}. Relevance-ranked, not a complete literature review.*\n")
    elif rsid:
        lines.append(f"*Search: {rsid}. Relevance-ranked.*\n")
    elif gene_symbol:
        lines.append(f"*No protein change was available, so these are gene-level papers for **{gene_symbol}**, not this variant.*\n")
    if not papers:
        lines.append("*No PubMed records returned.*")
    else:
        for i, paper in enumerate(papers, 1):
            cite = ", ".join(bit for bit in (paper["authors"], paper["journal"], paper["date"]) if bit)
            lines.append(f"{i}. [{paper['title']}](https://pubmed.ncbi.nlm.nih.gov/{paper['pmid']}/)")
            if cite:
                lines.append(f"   {cite}.")
    lines.append("\n---\n")

    lines.append("## 11. ACMG/AMP evidence (automated)")
    lines.append("*Research mapping onto the 2015 criteria. Not a clinical classification and not a ClinGen gene-specific specification.*\n")
    criteria = []
    if gsum.get("exome_af") is not None:
        af = gsum["exome_af"]
        if af == 0 or af < 0.0001:
            criteria.append("**PM2** (moderate pathogenic): absent or extremely rare in gnomAD exomes (AF < 0.01%).")
        elif af >= 0.05:
            criteria.append("**BA1** (stand-alone benign): allele frequency ≥ 5% in gnomAD exomes.")
        elif af >= 0.01:
            criteria.append("**BS1** (strong benign): allele frequency greater than expected for a rare disorder.")
    predictors = []
    if can:
        if can.get("sift_prediction") == "deleterious":
            predictors.append("SIFT deleterious")
        if can.get("polyphen_prediction") == "probably_damaging":
            predictors.append("PolyPhen probably damaging")
        if can.get("am_class") == "likely_pathogenic":
            predictors.append("AlphaMissense likely pathogenic")
        if can.get("cadd_phred") and can["cadd_phred"] >= 20:
            predictors.append(f"CADD ≥ 20 ({can['cadd_phred']})")
    if predictors:
        criteria.append(f"**PP3** (supporting pathogenic): {', '.join(predictors)}.")
    elif can:
        criteria.append("**BP4** (supporting benign): the returned predictors do not meet the deleterious cutoffs used here.")
    if gsum.get("loeuf") is not None and gsum["loeuf"] < 0.35:
        criteria.append(f"**PVS1 context**: gene is LoF-intolerant (LOEUF {gsum['loeuf']:.3f}). A null variant would need a LoF disease mechanism before PVS1 applies.")
    if criteria:
        for c in criteria:
            lines.append(f"- {c}")
    else:
        lines.append("- Not enough variant-level data to assign population or computational codes.")
    lines.append("\n*Functional studies, segregation, de novo status, and case literature are not available from these APIs.*")
    lines.append("\n---\n")

    lines.append("## Notes")
    lines.append("- Live calls to public APIs. A non-rsID query goes only to the HGVS or region endpoint, not the rsID endpoint.")
    lines.append("- AlphaMissense, SIFT, PolyPhen, CADD, SpliceAI, and AlphaGenome are computational predictions.")
    lines.append("- OMIM full text is fetched only with your own API key and is not stored in this program.")
    lines.append("- Sources: Ensembl, gnomAD, UniProt, GTEx, STRING, ClinVar, ClinGen, PubMed, HPO accessions via Ensembl, OMIM, AlphaGenome Atlas.")

    summary = _build_summary(
        q, can, gene_symbol, chrom, pos, ref, alt, one, three,
        gsum, closest, fetched.get("uniprot"), validity_rows, dosage_row, papers,
    )
    summary_md = _summary_markdown(summary)
    body = "\n".join(lines)
    idx = body.find("\n## ")
    if idx == -1:
        text = body.rstrip() + "\n\n" + summary_md
    else:
        text = body[:idx].rstrip() + "\n\n" + summary_md + "\n" + body[idx:]
    _step(progress, "Done")
    return Report(text, summary)


def build_html_report(markdown_report: str, variant_input: str, summary: Optional[Dict] = None) -> str:
    if summary is None:
        summary = getattr(markdown_report, "summary", None)

    def e(value: Any) -> str:
        return html_mod.escape("" if value is None else str(value))

    def md_block(md: str) -> str:
        detail = md
        cut = detail.find("\n## 1.")
        if cut == -1:
            cut = detail.find("## 1.")
        if cut != -1:
            detail = detail[cut:]
        body = html_mod.escape(detail)
        body = re.sub(r"^## (.+)$", r"<h2>\1</h2>", body, flags=re.M)
        body = re.sub(r"^### (.+)$", r"<h3>\1</h3>", body, flags=re.M)
        body = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", body)
        body = re.sub(r"(?<!\*)\*(.+?)\*(?!\*)", r"<em>\1</em>", body)
        body = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', body)
        body = re.sub(r"^- (.+)$", r"<li>\1</li>", body, flags=re.M)
        body = re.sub(r"(?:<li>.*</li>\n?)+", lambda m: "<ul>" + m.group(0) + "</ul>", body)
        body = re.sub(r"(?m)^(?!\d+\. )(\d+)\. (.+)$", r"<p class='ref'>\1. \2</p>", body)
        body = body.replace("---", "")
        return body

    s = summary or {}
    title = e(s.get("title") or variant_input)
    loc = " ".join(bit for bit in (s.get("assembly"), s.get("location"), s.get("alleles")) if bit)
    gene_line = e(s.get("gene") or "")
    if s.get("protein_name"):
        gene_line += f" <span class='muted'>{e(s['protein_name'])}</span>"

    def row(label: str, value: str) -> str:
        if not value:
            return ""
        return f"<tr><th>{label}</th><td>{value}</td></tr>"

    identity = "".join([
        row("Gene", gene_line),
        row("Consequence", e(s.get("consequence_list") or s.get("consequence") or "")),
        row("Genomic", e(loc)),
        row("Coding", e(" · ".join(x for x in (s.get("hgvsc"), s.get("hgvsp")) if x))),
        row("Transcript", e(s.get("transcript") or "")),
    ])

    cv = s.get("clinvar") or {}
    cv_text = ""
    if cv:
        review = f" <span class='muted'>({e(cv.get('review'))})</span>" if cv.get("review") and cv.get("review") != "N/A" else ""
        link = ""
        if cv.get("id"):
            link = f" <a href='https://www.ncbi.nlm.nih.gov/clinvar/variation/{e(cv['id'])}'>VCV{e(cv['id'])}</a>"
        cv_text = f"{e(cv.get('sig'))}{review}{link}"

    constraint_bits = []
    if s.get("loeuf"):
        constraint_bits.append(f"LOEUF {e(s['loeuf'])}")
    if s.get("pli"):
        constraint_bits.append(f"pLI {e(s['pli'])}")

    dosage = s.get("dosage") or {}
    dosage_text = ""
    if dosage:
        dosage_text = f"Haploinsufficiency: {e(dosage.get('hi'))}. Triplosensitivity: {e(dosage.get('ts'))}."
        if dosage.get("url"):
            dosage_text += f" <a href='{e(dosage['url'])}'>Dosage page</a>"

    validity_html = ""
    for item in (s.get("validity") or [])[:6]:
        moi = f" <span class='muted'>{e(item.get('moi'))}</span>" if item.get("moi") else ""
        klass = e(item.get("classification"))
        key = (item.get("classification") or "").lower()
        tone = "def" if key == "definitive" else "strong" if key == "strong" else "mid" if key in ("moderate", "limited") else "low"
        name = e(item.get("disease"))
        if item.get("url"):
            name = f"<a href='{e(item['url'])}'>{name}</a>"
        validity_html += f"<li><span class='tag {tone}'>{klass}</span> {name}{moi}</li>"

    papers_html = ""
    for i, paper in enumerate(s.get("papers") or [], 1):
        cite = e(", ".join(bit for bit in (paper.get("authors"), paper.get("journal"), paper.get("date")) if bit))
        papers_html += (
            f"<li><a href='https://pubmed.ncbi.nlm.nih.gov/{e(paper.get('pmid'))}/'>{e(paper.get('title'))}</a>"
            f"<div class='cite'>{cite}</div></li>"
        )
    scope = "Matched to this variant." if s.get("paper_scope") == "variant" else "Gene-level papers; a protein change was not available to narrow the search."

    findings = "".join([
        row("ClinVar", cv_text),
        row("gnomAD exomes", e(s.get("af") or "")),
        row("Gene constraint", ". ".join(constraint_bits)),
        row("Predictors", e("; ".join(s.get("predictors") or []))),
        row("ClinGen dosage", dosage_text),
    ])

    sheet = f"""
<article class="sheet">
  <header>
    <p class="kicker">GenoMiner <span>research use only</span></p>
    <h1>{title}</h1>
    <p class="dateline">{e(s.get('date') or '')} · Not a clinical classification</p>
  </header>
  <h2>Variant</h2>
  <table class="kv">{identity}</table>
  <h2>Findings</h2>
  <table class="kv">{findings}</table>
  <h2>ClinGen gene–disease validity</h2>
  {('<ul class="validity">' + validity_html + '</ul>') if validity_html else '<p class="empty">No ClinGen validity curation for this gene.</p>'}
  <h2>Published reports</h2>
  <p class="note">{scope} Relevance-ranked; not a complete review.</p>
  {('<ol class="papers">' + papers_html + '</ol>') if papers_html else '<p class="empty">No PubMed records returned.</p>'}
  <p class="disclaimer">Computational scores and database classifications are a starting point. They do not replace ClinVar review, primary literature, or a clinical laboratory.</p>
</article>
"""
    detail = md_block(str(markdown_report))
    page_title = e(s.get("title") or variant_input)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>GenoMiner report: {page_title}</title>
<style>
  @page {{ size: letter; margin: 0.6in; }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; background: #e7e5e1; color: #1c1917;
    font-family: "Iowan Old Style", Palatino, "Palatino Linotype", Georgia, serif;
  }}
  .sheet {{
    max-width: 8.1in; margin: 28px auto; background: #fff; padding: 0.62in 0.68in 0.5in;
    box-shadow: 0 1px 3px rgba(0,0,0,.12);
  }}
  .kicker {{
    font-family: "Source Sans 3", "Segoe UI", Helvetica, Arial, sans-serif;
    letter-spacing: .16em; text-transform: uppercase; font-size: 11px;
    margin: 0 0 10px; color: #44403c;
  }}
  .kicker span {{ letter-spacing: .08em; color: #78716c; margin-left: 8px; }}
  h1 {{
    font-weight: 500; font-size: 28px; line-height: 1.15; margin: 0;
    letter-spacing: -0.02em;
  }}
  .dateline {{ margin: 8px 0 0; color: #57534e; font-size: 13px; }}
  h2 {{
    font-family: "Source Sans 3", "Segoe UI", Helvetica, Arial, sans-serif;
    font-size: 11px; letter-spacing: .14em; text-transform: uppercase;
    font-weight: 650; color: #44403c; margin: 22px 0 8px;
    border-top: 1px solid #1c1917; padding-top: 8px;
  }}
  table.kv {{ width: 100%; border-collapse: collapse; }}
  table.kv th {{
    font-family: "Source Sans 3", "Segoe UI", Helvetica, Arial, sans-serif;
    text-align: left; font-weight: 600; font-size: 12px; color: #57534e;
    width: 28%; vertical-align: top; padding: 5px 12px 5px 0;
    border-bottom: 1px solid #e7e5e4;
  }}
  table.kv td {{
    font-size: 14px; padding: 5px 0; border-bottom: 1px solid #e7e5e4; vertical-align: top;
  }}
  .muted {{ color: #57534e; }}
  a {{ color: #1c1917; }}
  ul.validity, ol.papers {{ margin: 0; padding-left: 1.15em; }}
  ul.validity li, ol.papers li {{ margin: 0 0 6px; font-size: 14px; }}
  .tag {{
    font-family: "Source Sans 3", "Segoe UI", Helvetica, Arial, sans-serif;
    font-size: 10px; letter-spacing: .04em; text-transform: uppercase;
    border: 1px solid #d6d3d1; padding: 1px 5px; margin-right: 6px; color: #44403c;
  }}
  .tag.def {{ border-color: #1c1917; }}
  .cite, .note, .empty, .disclaimer {{
    font-family: "Source Sans 3", "Segoe UI", Helvetica, Arial, sans-serif;
    color: #57534e; font-size: 12px;
  }}
  .cite {{ margin-top: 1px; }}
  .note {{ margin: 0 0 8px; }}
  .disclaimer {{ margin: 18px 0 0; border-top: 1px solid #e7e5e4; padding-top: 8px; }}
  .detail {{
    max-width: 8.1in; margin: 0 auto 40px; background: #fff; padding: 0.55in 0.68in 0.6in;
  }}
  .detail h2 {{
    font-family: "Iowan Old Style", Palatino, Georgia, serif;
    font-size: 18px; letter-spacing: 0; text-transform: none; font-weight: 500;
    border-top: none; margin-top: 1.4em;
  }}
  .detail h3 {{ font-size: 15px; margin-bottom: 0.2em; }}
  .detail li {{ margin: 4px 0; font-size: 14px; }}
  .screen-note {{
    font-family: "Source Sans 3", "Segoe UI", Helvetica, Arial, sans-serif;
    text-align: center; color: #57534e; font-size: 12px; margin: 18px 0 0;
  }}
  @media print {{
    body {{ background: #fff; }}
    .sheet, .detail {{ box-shadow: none; margin: 0; max-width: none; padding: 0; }}
    .detail {{ break-before: page; }}
    .screen-note {{ display: none; }}
    a {{ text-decoration: none; }}
  }}
</style>
</head>
<body>
{sheet}
<p class="screen-note">Print this page for the one-page summary. Source detail follows on the next pages.</p>
<section class="detail">
<h2>Source detail</h2>
{detail}
</section>
</body>
</html>"""


def main() -> None:
    parser = argparse.ArgumentParser(description="Aggregate public information about a gene or variant.")
    parser.add_argument("variant", nargs="*", help="rsID, HGVS, 'GENE p.Change', or gene symbol")
    parser.add_argument("--mode", choices=["auto", "rsid", "hgvs", "protein", "gene"], default="auto")
    parser.add_argument("--gene", help="Gene symbol (protein or gene mode)")
    parser.add_argument("--protein", help="Protein change, for example V600E")
    parser.add_argument("--partner", help="Second gene for a STRING pairwise lookup")
    parser.add_argument("--omim-key", help="OMIM API key (or set OMIM_API_KEY)")
    parser.add_argument("--alphagenome-key", help="AlphaGenome API key (or set ALPHAGENOME_API_KEY)")
    parser.add_argument("-o", "--output", help="Write the Markdown report to this file")
    args = parser.parse_args()
    text = " ".join(args.variant)
    report = build_report(
        text,
        mode=args.mode,
        partner=args.partner,
        gene=args.gene,
        protein=args.protein,
        omim_key=args.omim_key,
        alphagenome_key=args.alphagenome_key,
        progress=lambda m: print(m, file=sys.stderr),
    )
    if args.output:
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(report)
        print(f"Report saved to {args.output}", file=sys.stderr)
    else:
        print(report)


if __name__ == "__main__":
    main()
