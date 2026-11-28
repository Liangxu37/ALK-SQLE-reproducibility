"""Recalculate clinical, lipidomic and LDL-uptake results from the deposited tables."""

import argparse
import csv
from collections import defaultdict
import datetime as dt
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import statistics as st
from xml.etree import ElementTree as ET

import openpyxl
import pymupdf

HERE = Path(__file__).resolve().parent


def dump(table, path):
    if not table:
        raise ValueError(f"Empty output for {path.name}")
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(table[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(table)


def wilson(events, total):
    z = st.NormalDist().inv_cdf(0.975)
    rate = events / total
    scale = 1 + z * z / total
    center = (rate + z * z / (2 * total)) / scale
    half = (
        z * math.sqrt(rate * (1 - rate) / total + z * z / (4 * total * total)) / scale
    )
    return rate, center - half, center + half


def clinical(data, out):
    obj = json.loads((data / "crown.json").read_text(encoding="utf8"))
    passages = [
        p
        for collection in obj
        for doc in collection["documents"]
        for p in doc["passages"]
    ]
    table = next(
        p for p in passages if p["infons"].get("id") == "tblA1" and "xml" in p["infons"]
    )
    xml = ET.fromstring(table["infons"]["xml"])
    head = " ".join(xml.find("thead").itertext())
    n1, n2 = map(int, re.findall(r"\bn\s*=\s*(\d+)", head)[:2])
    rows = []
    for tr in xml.findall(".//tbody/tr"):
        cols = tr.findall("td")
        label = (cols[0].text or "").strip() if cols else ""
        if label not in ("Hypercholesterolemia", "Hypertriglyceridemia"):
            continue
        a, b = (int(re.match(r"\d+", cols[k].text.strip()).group()) for k in (1, 4))
        p, l, u = wilson(a, n1)
        q, ll, uu = wilson(b, n2)
        diff = p - q
        rows.append(
            dict(
                outcome=label,
                lorlatinib_events=a,
                lorlatinib_total=n1,
                crizotinib_events=b,
                crizotinib_total=n2,
                difference_pp=100 * diff,
                ci95_low_pp=100 * (diff - math.hypot(p - l, uu - q)),
                ci95_high_pp=100 * (diff + math.hypot(u - p, q - ll)),
            )
        )
    assert len(rows) == 2
    dump(rows, out / "clinical_risk_differences.tsv")
    return rows


def lipids(data, out):
    rows = []
    groups = defaultdict(list)
    labels = re.compile(r"^\s*(DG|TG|PC|LPC|PE|SM|ChoE)\s+(\d+:\s*\d*e?)\s+(.+)$")
    with pymupdf.open(data / "huh7_lipids.pdf") as doc:
        for page in doc:
            for line in page.get_text(sort=True).splitlines():
                match = labels.match(line)
                if not match:
                    continue
                cls, sp, values = match.groups()
                numbers = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", values)]
                if len(numbers) != 12:
                    raise ValueError(line)
                name = cls + " " + sp.replace(" ", "")
                u, u1, u3, _, _, _, t, t1, t3, _, _, _ = numbers
                assert 0 < u1 <= u <= u3 and 0 < t1 <= t <= t3
                ratio = t / u
                groups[cls].append(ratio)
                rows.append(
                    dict(
                        lipid=name,
                        pdf_page=page.number + 1,
                        untreated_median=u,
                        untreated_q1=u1,
                        untreated_q3=u3,
                        lorlatinib_median=t,
                        lorlatinib_q1=t1,
                        lorlatinib_q3=t3,
                        ratio=ratio,
                    )
                )
    assert len(set(r["lipid"] for r in rows)) == 124
    dump(rows, out / "lipid_species.tsv")
    cls = [
        dict(
            lipid_class=k,
            n=len(v),
            increased=sum(i > 1 for i in v),
            median_ratio=st.median(v),
        )
        for k, v in groups.items()
    ]
    dump(cls, out / "lipid_classes.tsv")
    return {
        "total": len(rows),
        "increased": sum(r["ratio"] > 1 for r in rows),
        "classes": cls,
    }


def worksheet_rows(book, sheet, header=1):
    it = book[sheet].iter_rows(min_row=header, values_only=True)
    cols = next(it)
    for vals in it:
        if any(x is not None for x in vals):
            yield dict(zip(cols, vals))


def standardized_symbol(value):
    if isinstance(value, (dt.datetime, dt.date)):
        if value.month == 3:
            return "MARCH" + str(value.day)
        if value.month == 9:
            return "SEP15" if value.day == 15 else "SEPT" + str(value.day)
        if value.month == 12 and value.day == 1:
            return "DEC1"
        raise ValueError(value)
    return str(value).strip()


def vocabulary(path):
    approve = set()
    maps = [defaultdict(set), defaultdict(set)]
    with gzip.open(path, "rt", encoding="utf8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            gene = row["symbol"]
            approve.add(gene)
            for m, col in zip(maps, ("prev_symbol", "alias_symbol")):
                for other in row[col].split("|"):
                    if other:
                        m[other].add(gene)

    def resolve(s):
        if s in approve:
            return s, 0
        for priority, m in enumerate(maps, 1):
            options = m.get(s, set())
            if len(options) == 1:
                return next(iter(options)), priority
            if len(options) > 1:
                return None, 3
        return None, 3

    return resolve


def gene_effects(data, filename, medium, resolve, hamilton=False):
    book = openpyxl.load_workbook(data / filename, data_only=True, read_only=True)
    try:
        sheet = book.sheetnames[0] if hamilton else "LP-" + medium + "_gene"
        it = worksheet_rows(book, sheet, 3 if hamilton else 1)
        by_gene = {}
        for r in it:
            if r.get("id") is None:
                continue
            source_symbol = standardized_symbol(r["id"])
            gene, priority = resolve(source_symbol)
            if gene is None:
                continue
            if hamilton:
                if r.get("type") != "GENE":
                    continue
                effect = r["522F_SS_b30_t30_min_lfc"]
                q = r["522F_SS_b30_t30_min_FDR"]
            else:
                effect = r["pos|lfc"]
                q = r["pos|fdr"] if float(effect) >= 0 else r["neg|fdr"]
            if effect is None or q is None:
                continue
            order = (priority, source_symbol)
            if gene not in by_gene or order < by_gene[gene][0]:
                by_gene[gene] = (order, float(effect), float(q))
        return {g: (e, q) for g, (_, e, q) in by_gene.items()}
    finally:
        book.close()


def joint_screens(data, out):
    resolve = vocabulary(data / "hgnc_symbols.tsv.gz")
    depl = gene_effects(data, "emmer_depleted.xlsx", "depl", resolve)
    rich = gene_effects(data, "emmer_rich.xlsx", "rich", resolve)
    hep = gene_effects(data, "hamilton.xlsx", "", resolve, hamilton=True)
    sterol = set(json.loads((data / "sterol_program.json").read_text())["genes"])
    rows = []
    recurrent = []
    for gene in sorted(set(depl) | set(rich) | set(hep) | sterol):
        screen = [z.get(gene, (None, None)) for z in (depl, rich, hep)]
        ref, qref = screen[2]
        match = False
        if ref is not None and qref < 0.05:
            match = any(
                e is not None and q < 0.05 and e * ref > 0 for e, q in screen[:2]
            )
        rec = dict(gene=gene, in_sterol=gene in sterol, replicated=match)
        for key, (e, q) in zip(("depleted", "rich", "hepg2"), screen):
            rec[key + "_effect"] = e
            rec[key + "_fdr"] = q
        if match:
            recurrent.append(gene)
        rows.append(rec)
    dump(rows, out / "screen_joint_effects.tsv")
    hits = sorted(set(recurrent) & sterol)
    return dict(
        program_n=len(sterol),
        replicated_n=len(recurrent),
        replicated_sterol=hits,
        Emmer_SQLE=depl["SQLE"],
        Hamilton_SQLE=hep["SQLE"],
    )


def genotype(data, out):
    rows = []
    counts = []
    for genotype, filename, prefix in [
        ("WT", "emmer_wt.xlsx", ""),
        ("LDLR-KO", "emmer_ldlr.xlsx", "LDLRKO_"),
    ]:
        book = openpyxl.load_workbook(data / filename, data_only=True, read_only=True)
        try:
            for medium in ("depl", "rich"):
                stem = prefix + "LP-" + medium
                gene = next(
                    r for r in worksheet_rows(book, stem + "_gene") if r["id"] == "SQLE"
                )
                guides = {
                    r["sgrna"]: float(r["LFC"])
                    for r in worksheet_rows(book, stem + "_gRNA")
                    if r["Gene"] == "SQLE"
                }
                assert len(guides) == 15
                for guide, lfc in sorted(guides.items()):
                    rows.append(
                        dict(genotype=genotype, medium=medium, guide=guide, effect=lfc)
                    )
                counts.append(
                    dict(
                        genotype=genotype,
                        medium=medium,
                        effect=gene["pos|lfc"],
                        fdr=gene["pos|fdr"],
                        positive_guides=sum(f > 0 for f in guides.values()),
                        tested_guides=len(guides),
                    )
                )
        finally:
            book.close()
    dump(rows, out / "sqle_guides.tsv")
    dump(counts, out / "sqle_ldlr.tsv")
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=HERE / "inputs")
    parser.add_argument("--out", type=Path, default=HERE / "output")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    for name, record in json.loads((HERE / "input_manifest.json").read_text()).items():
        if (
            hashlib.sha256((args.inputs / name).read_bytes()).hexdigest()
            != record["sha256"]
        ):
            raise ValueError("Input checksum mismatch: " + name)
    results = {
        "clinical": clinical(args.inputs, args.out),
        "lipids": lipids(args.inputs, args.out),
        "screen": joint_screens(args.inputs, args.out),
        "genotype": genotype(args.inputs, args.out),
    }
    assert [round(r["difference_pp"], 1) for r in results["clinical"]] == [69.0, 60.8]
    assert (
        results["lipids"]["increased"] == 111
        and results["screen"]["replicated_n"] == 16
        and results["screen"]["replicated_sterol"] == ["SQLE"]
    )
    (args.out / "summary.json").write_text(
        json.dumps(results, indent=2), encoding="utf8"
    )
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
