#!/usr/bin/env python3
"""
Kraken2 database survey

Usage:
    python3 kraken2_db_survey.py kraken2_citing_articles_final.csv --offline

Other options:
    --sample 500                    random sample instead of all papers
    --email you@uni.edu --api-key K needed only when papers are missing from pmc_cache
    --out kraken2_db_results_v2.csv output file name

Only papers whose full text PMC returned can be classified; others are marked no_fulltext.
"""
import argparse, csv, os, re, sys, time, html
import urllib.parse, urllib.request
import xml.etree.ElementTree as ET

# ---- database patterns (matched only inside windows around a "kraken" mention) ----
PATTERNS = {
    # --- Kraken 2 index collections listed on the Index Zone (benlangmead.github.io/aws-indexes/k2) ---
    "Standard":   r"standard[\s\-_]?(?:8|16)?[\s\-_]*(?:kraken\s?2?\s)?(?:database|db|library|libraries|reference|index|collection)|k2_standard|kraken\s?2?\s+standard|\bstandard\s+kraken",
    "PlusPF":     r"plus[\s\-_]?pf(?!p)|k2_pluspf(?!p)|pluspf(?!p)",
    "PlusPFP":    r"plus[\s\-_]?pfp|k2_pluspfp",
    "MinusB":     r"minus[\s\-_]?b\b|k2_minusb",
    "Viral":      r"k2_viral|\bviral[\s\-_]+(?:kraken\s?2?\s)?(?:database|db|index|library|libraries)\b|kraken\s?2?\s+viral\s+(?:database|db|index)|refseq\s+viral\s+(?:database|db|index)",
    "core_nt":    r"core[\s_\-]?nt\b",
    "nt":         r"\bnt\s+(?:database|db|collection)|\bnt/nr\b|ncbi\s+nt\b|nucleotide\s+(?:collection|database)",
    "GTDB":       r"\bgtdb\b|genome taxonomy database",
    "Pracken":    r"pracken",
    "EuPathDB":   r"eupath\s?db|eupathdb",
    "KrakenUniq": r"krakenuniq|kraken\s?uniq",
    "SILVA":      r"\bsilva\b",
    "Greengenes": r"green\s?genes",
    "RDP":        r"\brdp\b",
    # --- not on the Index Zone but common ---
    "MiniKraken": r"mini[\s\-_]?kraken",
    "RefSeq":     r"\brefseq\b",
    "Custom":     r"custom|self[\s\-]?built|in[\s\-]?house|we (?:built|constructed|created|generated)|(?:built|constructed|created|generated) (?:a|our|the) (?:kraken\s?2?\s)?(?:database|db|library)|k2\s+build|kraken2-build|kraken2\s+--build",
}
COMPILED = {k: re.compile(v, re.I) for k, v in PATTERNS.items()}

# Size-capped variants (Index Zone names: Standard-8, Standard-16, PlusPF-8, ... and files like k2_pluspf_08gb_*.tar.gz)
_CAP = {"8": r"0?8", "16": r"16"}
_FAM = {"Standard": r"standard", "PlusPF": r"plus[\s\-_]?pf(?!p)", "PlusPFP": r"plus[\s\-_]?pfp"}
VARIANTS = {}
for fam, pat in _FAM.items():
    for cap, cp in _CAP.items():
        VARIANTS[f"{fam}_{cap}"] = re.compile(
            pat + r"(?:[\-_]\s?" + cp + r"(?:[\s\-_]?gb)?|[\s_]" + cp + r"\s?gb)(?!\d)", re.I)

# Release / version labels for the databases whose version matters
VERSIONS = [
    ("GTDB",       re.compile(r"gtdb[^.;]{0,60}?\b(?:r(?:elease)?[\s_\-]?|v(?:ersion)?[\s_\-]?)(\d{2,3})\b", re.I), "GTDB r{}"),
    ("Silva",      re.compile(r"silva[\s_\-]*(?:v(?:ersion)?[\s_\-]?|release[\s_\-]?|ssu[\s_\-]?)?(1[0-9]{2})\b", re.I), "Silva {}"),
    ("Greengenes", re.compile(r"green\s?genes[\s_\-]*(?:v(?:ersion)?[\s_\-]?)?(13[._]?[58]|2)\b", re.I), "Greengenes {}"),
    ("RDP",        re.compile(r"\brdp[\s_\-]*(?:v(?:ersion)?[\s_\-]?|release[\s_\-]?)?(\d{1,2}[._]\d)\b", re.I), "RDP {}"),
]
DATE = re.compile(r"(20[12]\d)[\-_]?(0[1-9]|1[0-2])[\-_]?([0-3]\d)")
PREBUILT = ("Standard", "PlusPF", "PlusPFP", "MinusB", "Viral")
KRAKEN = re.compile(r"kraken\s?-?\s?(?:2|ii|two|uniq)?|k2_|kraken2", re.I)
KRAKEN2 = re.compile(r"kraken\s?-?\s?2|kraken2|kraken\s?ii|k2_|krakenuniq|kraken\s?two", re.I)
WINDOW = 350  # characters either side of a Kraken mention


def classify(text):
    """Return (kraken_status, db_tags, variant_tags, version_labels, index_date, n_mentions)."""
    text = re.sub(r"\s+", " ", text)
    hits = [m.start() for m in KRAKEN2.finditer(text)]
    if not hits:
        any_k = bool(re.search(r"\bkraken\b", text, re.I))
        return ("kraken_only" if any_k else "none"), set(), set(), [], "", 0
    tags, variants, versions, date = set(), set(), [], ""
    core = COMPILED["core_nt"]
    for h in hits:
        w = text[max(0, h - WINDOW): h + WINDOW]
        for name, pat in COMPILED.items():
            if name == "nt":
                if pat.search(core.sub(" ", w)):
                    tags.add(name)
            elif pat.search(w):
                tags.add(name)
        for name, pat in VARIANTS.items():
            if pat.search(w):
                variants.add(name)
                tags.add(name.rsplit("_", 1)[0])
        for _, pat, fmt in VERSIONS:
            for m in pat.finditer(w):
                lab = fmt.format(m.group(1).replace("_", "."))
                if lab not in versions:
                    versions.append(lab)
        if not date and any(COMPILED[f].search(w) for f in PREBUILT):
            m = DATE.search(w)
            if m:
                date = "".join(m.groups())
    return "kraken2", tags, variants, versions, date, len(hits)


def fetch_batch(ids, email, api_key):
    params = {"db": "pmc", "id": ",".join(i.replace("PMC", "") for i in ids),
              "retmode": "xml", "tool": "kraken2_db_survey", "email": email}
    if api_key:
        params["api_key"] = api_key
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    req = urllib.request.Request(url, data=urllib.parse.urlencode(params).encode())
    with urllib.request.urlopen(req, timeout=90) as r:
        return r.read()


def split_articles(xml_bytes):
    """Yield (PMCID, plain_text, has_body) for each <article> in an efetch result."""
    root = ET.fromstring(xml_bytes)
    for art in root.iter("article"):
        pmcid = None
        for aid in art.iter("article-id"):
            if aid.get("pub-id-type") in ("pmc", "pmcid", "pmc-uid"):
                v = (aid.text or "").strip()
                pmcid = v if v.startswith("PMC") else "PMC" + v
                if aid.get("pub-id-type") == "pmc":
                    break
        body = art.find("body")
        # exclude the reference list so citations of the Kraken paper don't count
        parts = []
        for el in (art.find("front"), body):
            if el is not None:
                parts.append(" ".join(el.itertext()))
        # supplementary/back matter methods sometimes sit in <back><sec>, include non-ref sections
        back = art.find("back")
        if back is not None:
            for sec in back.iter("sec"):
                parts.append(" ".join(sec.itertext()))
        yield pmcid, html.unescape(" ".join(parts)), body is not None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv_in")
    ap.add_argument("--sample", type=int, default=0, help="random sample size (0 = all)")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL", ""))
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY", ""))
    ap.add_argument("--batch", type=int, default=10)
    ap.add_argument("--out", default="kraken2_db_results_v2.csv")
    ap.add_argument("--offline", action="store_true", help="use pmc_cache only, never contact NCBI")
    a = ap.parse_args()
    if not a.email and not a.offline:
        sys.exit("Pass --email (NCBI asks for a contact address), or --offline to use pmc_cache only.")

    import random
    rows = list(csv.DictReader(open(a.csv_in, encoding="utf-8-sig")))
    rows = [r for r in rows if (r.get("PMCID") or "").strip()]
    if a.sample:
        random.Random(a.seed).shuffle(rows)
        rows = rows[: a.sample]
    print(f"{len(rows)} papers to process")

    os.makedirs("pmc_cache", exist_ok=True)
    delay = 0.12 if a.api_key else 0.4
    todo = [r for r in rows if not os.path.exists(f"pmc_cache/{r['PMCID']}.txt")]
    if a.offline:
        if todo:
            print(f"{len(todo)} papers are not in pmc_cache and will be marked no_fulltext (run without --offline to fetch them)")
        todo = []
    for i in range(0, len(todo), a.batch):
        chunk = todo[i: i + a.batch]
        ids = [r["PMCID"] for r in chunk]
        for attempt in range(4):
            try:
                data = fetch_batch(ids, a.email, a.api_key)
                break
            except Exception as e:
                print("retry", attempt + 1, e)
                time.sleep(3 * (attempt + 1))
        else:
            continue
        got = set()
        try:
            for pmcid, text, has_body in split_articles(data):
                if pmcid:
                    with open(f"pmc_cache/{pmcid}.txt", "w", encoding="utf-8") as f:
                        f.write(("" if has_body else "[NO_BODY]\n") + text)
                    got.add(pmcid)
        except ET.ParseError as e:
            print("parse error", e)
        for pid in ids:  # mark ids PMC returned nothing for, so we do not retry forever
            if pid not in got and not os.path.exists(f"pmc_cache/{pid}.txt"):
                open(f"pmc_cache/{pid}.txt", "w").write("[NO_BODY]\n")
        print(f"fetched {min(i + a.batch, len(todo))}/{len(todo)}", end="\r")
        time.sleep(delay)
    print()

    cats = list(PATTERNS)
    vcols = list(VARIANTS)
    out = csv.writer(open(a.out, "w", newline="", encoding="utf-8-sig"))
    out.writerow(["PMCID", "DOI", "Title", "PubYear", "status", "kraken_mention"] + cats + vcols +
                 ["n_kraken_mentions", "release_labels", "index_date_in_text", "db_summary", "variant_summary"])
    tally = {c: 0 for c in cats}
    vtally = {c: 0 for c in vcols}
    n_k2 = n_nofull = n_none_db = n_index_zone = 0
    INDEX_ZONE = ("Standard", "PlusPF", "PlusPFP", "MinusB", "Viral", "core_nt", "GTDB", "Pracken", "EuPathDB")
    for r in rows:
        p = f"pmc_cache/{r['PMCID']}.txt"
        text = open(p, encoding="utf-8").read() if os.path.exists(p) else "[NO_BODY]"
        if text.startswith("[NO_BODY]"):
            out.writerow([r["PMCID"], r.get("DOI"), r.get("Title"), r.get("PubYear"), "no_fulltext", ""] +
                         [""] * (len(cats) + len(vcols)) + ["", "", "", "", ""])
            n_nofull += 1
            continue
        km, tags, variants, versions, date, n = classify(text)
        if km == "kraken2":
            n_k2 += 1
            if not tags:
                n_none_db += 1
            if any(t in tags for t in INDEX_ZONE):
                n_index_zone += 1
            for t in tags:
                tally[t] += 1
            for v in variants:
                vtally[v] += 1
        out.writerow([r["PMCID"], r.get("DOI"), r.get("Title"), r.get("PubYear"), "ok", km] +
                     [int(c in tags) for c in cats] + [int(v in variants) for v in vcols] +
                     [n, ";".join(versions), date,
                      ";".join(sorted(tags)) or ("not_stated" if km == "kraken2" else ""),
                      ";".join(sorted(variants))])

    print(f"\nPapers processed: {len(rows)}   no full text: {n_nofull}   with full text: {len(rows) - n_nofull}")
    print(f"Papers mentioning Kraken 2: {n_k2}   of which no database named near the mention: {n_none_db}")
    print(f"Papers naming at least one Index Zone collection: {n_index_zone}")
    print("\nFamilies (a paper can name several; a variant counts toward its family):")
    for c in cats:
        pct = 100 * tally[c] / n_k2 if n_k2 else 0
        print(f"  {c:11s} {tally[c]:5d}  ({pct:4.1f}% of Kraken 2 papers)")
    print("\nSize-capped variants named explicitly:")
    for c in vcols:
        print(f"  {c:11s} {vtally[c]:5d}")
    print(f"\nResults written to {a.out}")


if __name__ == "__main__":
    main()
