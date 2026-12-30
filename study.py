"""Two separate held-out control-tissue analyses with frozen forecasts."""
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math

import numpy as np

REPLICATES = 12_000
MARGINS = (.35, .25, .5)
GROUP = {"SS": "simple", "NASH": "mash", "HC": "healthy"}
REGIONS = {"arm": "1498249853a50f38885e23e2d54bdc4a193ac02e344172a95f8533d98a92434b",
           "all": "4acd4e8df3cc87230d57cee13d5d270235ace4ff83499a68b09e859864a659a9"}
UP = "IGFL1 OASL SELE AKR1B10 MS4A14 NUF2 S100A9 SERPINB3 C15ORF48 MMP3".split()
DOWN = "MUC7 HSPB7 SCGB1D2 BTC CIDEC HSD11B1 PLIN1 SCGB2A1 WIF1".split()

def require(ok, message):
    if not ok:
        raise ValueError(message)


def fingerprint(rows, expected):
    payload = json.dumps(sorted(rows), separators=(",", ":")).encode()
    require(hashlib.sha256(payload).hexdigest() == expected,
            "Reconstructed records differ from the frozen study")


def metadata(reader, platform, source, n):
    rows = defaultdict(list)
    for line in reader:
        if line and line[0] == "!series_matrix_table_begin":
            break
        if line and line[0].startswith("!Sample_"):
            rows[line[0][8:]].append(line[1:])
    else:
        raise ValueError("Missing series matrix header")
    titles, = rows["title"]
    gsm, = rows["geo_accession"]
    require(len(titles) == len(set(titles)) == len(gsm) == len(set(gsm)) == n
            and rows["platform_id"] == [[platform]*n]
            and rows["source_name_ch1"] == [[source]*n]
            and rows["organism_ch1"] == [["Homo sapiens"]*n], "Series metadata mismatch")
    attributes = []
    for row in zip(*rows["characteristics_ch1"], strict=True):
        fields = [x.split(": ", 1) for x in row if x]
        require(len(dict(fields)) == len(fields), "Repeated characteristic")
        attributes.append(dict(fields))
    return list(zip(gsm, titles, attributes, strict=True))


def bounds(values):
    return [float(x) for x in np.quantile(values, [.05, .95])]


def classify_liver(change, low, high, margin):
    if change <= -margin and high < 0:
        return "lower"
    if change >= margin and low > 0:
        return "higher"
    if low >= -margin and high <= margin:
        return "stable"
    return "unresolved"


def liver_scores(results, forecasts, margin):
    truth = {g: x["labels"][margin] for g, x in results.items() if x["labels"][margin] != "unresolved"}
    methods, correct = {}, {}
    for method in ("checklist", "synthory"):
        hits = {g for g, label in truth.items() if forecasts[g][method] == label}
        correct[method] = hits
        omit = sum(forecasts[g][method] == "abstain" for g in truth)
        methods[method] = dict(correct=len(hits), abstain=omit, incorrect=len(truth)-omit-len(hits),
                               called_all_panel=sum(x[method] != "abstain" for x in forecasts.values()))
    a, b = correct["synthory"], correct["checklist"]
    wins, losses = len(a-b), len(b-a)
    n = wins+losses
    p = min(1., 2*sum(math.comb(n, j) for j in range(min(wins, losses)+1))/2**n)
    return dict(decisive=len(truth), labels=dict(Counter(truth.values())), methods=methods,
                synthory_only_correct=wins, checklist_only_correct=losses, paired_sign_p=p)


def liver(files, forecasts, progress):
    probe_map = {}
    with files["GPL14951.soft"].open(encoding="utf8", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(r for r in reader if r[:2] == ["ID", "Transcript"])
        col = header.index("Symbol")
        for row in reader:
            if row and row[0] == "!platform_table_end":
                break
            if row and row[0].startswith("ILMN_"):
                require(row[0] not in probe_map, "Duplicate array probe")
                probe_map[row[0]] = row[col]
    progress(.1, "Read the GPL14951 probe map")
    with gzip.open(files["GSE89632_series_matrix.txt.gz"], "rt", encoding="latin-1") as f:
        reader = csv.reader(f, delimiter="\t")
        samples = metadata(reader, "GPL14951", "liver", 63)
        require(next(reader) == ["ID_REF"]+[s[0] for s in samples], "Array ordering mismatch")
        groups, donor_ids, arrays = [], set(), set()
        for gsm, title, attrs in samples:
            dx = attrs["diagnosis"]
            tissue, label, participant = title.split("_")
            require(tissue == "liver" and dx == label, "Diagnosis mismatch")
            donor_ids.add(participant)
            arrays.add(attrs["array ^sample"])
            groups.append(GROUP[dx])
        require(len(donor_ids) == len(arrays) == 63, "Repeated liver participant or array")
        fingerprint([[s[0], g] for s, g in zip(samples, groups)],
                    "d9a943e81d758f26f619b172a9f3385b171bb34183e4272a42074bae18fbd490")
        matrix = {}
        for probe, *raw in reader:
            if probe == "!series_matrix_table_end":
                break
            require(probe in probe_map and probe not in matrix and len(raw) == 63,
                    "Missing, repeated or malformed array feature")
            matrix[probe] = np.array(raw, dtype=float)
        else:
            raise ValueError("Truncated series matrix")
    require(matrix.keys() == probe_map.keys(), "Incomplete probe mapping")
    fingerprint(list(probe_map.items()), "91c92738ff66e269b00f57a8f391977d33db7ff1e45834197e29fe970a00e9ee")
    distribution = np.stack(list(matrix.values()))
    low, median, high = np.quantile(distribution, [0, .5, 1])
    require(np.isfinite(distribution).all() and low > 0 and median > 2 and high < 30,
            "Array range inconsistent with protocol")
    progress(.28, "Matched 63 participants and 29,377 probes and checked deposited scale")
    rng = np.random.default_rng(132491)
    counts = dict(Counter(groups))
    # Original first-occurrence order includes NASH even though its mean cancels.
    draws = {g: rng.integers(n, size=(REPLICATES, n)) for g, n in counts.items()}
    panel = defaultdict(list)
    for probe, vector in matrix.items():
        if probe_map[probe] in forecasts:
            panel[probe_map[probe]].append(vector)
    require(set(panel) == set(forecasts) and len(panel) == 36, "Incomplete liver panel")
    results = {}
    for gene, probes in panel.items():
        values = np.median(np.stack(probes), axis=0)
        by_group = {g: values[np.array(groups) == g] for g in counts}
        healthy, simple, cases = (by_group[g] for g in ("healthy", "simple", "mash"))
        h, s = float(cases.mean()-healthy.mean()), float(cases.mean()-simple.mean())
        change = float(healthy.mean()-simple.mean())
        require(abs(change-(s-h)) < 1e-10, "Case mean did not cancel")
        ci = bounds(healthy[draws["healthy"]].mean(axis=1) - simple[draws["simple"]].mean(axis=1))
        results[gene] = dict(probes=len(probes), NASH_minus_HC=h, NASH_minus_SS=s, change=change,
                             CI90=ci, labels={str(m): classify_liver(change, *ci, m) for m in MARGINS})
    return dict(units="deposited array units", participants=counts, matrix_probes=len(matrix),
                min_median_max=list(map(float, [low, median, high])), genes=results,
                forecasts={str(m): liver_scores(results, forecasts, str(m)) for m in MARGINS},
                directional_genes=sum(x["labels"]["0.35"] in ("higher", "lower") for x in results.values()),
                whole_interval_beyond_margin=sum(x["CI90"][0] > .35 or x["CI90"][1] < -.35
                                                 for x in results.values()))


def classify_skin(low, high):
    if low > .5:
        return "healthy_larger"
    if high < -.5:
        return "uninvolved_larger"
    if low >= -.5 and high <= .5:
        return "similar"
    return "unresolved"


def score_skin(outcomes, forecasts):
    comparable = sorted(g for g, x in outcomes.items()
                        if "change" in x and all(p[g]["change"] is not None for p in forecasts.values()))
    summary = {}
    for method, pred in forecasts.items():
        resolved, other = Counter(), Counter()
        for g, x in outcomes.items():
            label, guess = x["class"], pred[g]["class"]
            if label in ("unmeasurable", "unresolved"):
                other[label + ("/abstain" if guess == "abstain" else "/call")] += 1
            else:
                resolved["abstain" if guess == "abstain" else "correct" if guess == label else "wrong"] += 1
        errors = [abs(outcomes[g]["change"]-pred[g]["change"]) for g in comparable]
        summary[method] = dict(numeric_n=len(errors), resolved=dict(resolved), unconfirmed=dict(other),
                               mean_absolute_error=float(np.mean(errors)), median_absolute_error=float(np.median(errors)))
    return summary


def skin_analysis(scope, baseline, columns, counts, forecasts):
    raw = {k: defaultdict(list) for k in "LNH"}
    for gsm, title, attrs in baseline:
        region = attrs["anatomic_region"].lower()
        if scope == "arm" and region != "arm":
            continue
        role = {"LS": "L", "NL": "N", "HC": "H"}[attrs["skin type"]]
        raw[role][attrs["subject_id"].lower()].append((gsm, title, region))
    pairs = set(raw["L"]) & set(raw["N"])
    require(not (set(raw["H"]) & (set(raw["L"]) | set(raw["N"]))), "Control overlaps cases")
    groups = {k: {d: group[d] for d in sorted(group if k == "H" else pairs)} for k, group in raw.items()}
    fingerprint([[k, d, *record] for k, ds in groups.items() for d, rs in ds.items() for record in rs],
                REGIONS[scope])
    sizes = {k: [len(ds), sum(map(len, ds.values()))] for k, ds in groups.items()}
    unpaired = sum(len(rs) for k in "LN" for d, rs in raw[k].items() if d not in pairs)
    indices = {k: [[columns[title] for _, title, _ in rs] for rs in ds.values()] for k, ds in groups.items()}
    rng = np.random.default_rng(26329)
    pair_draw, control_draw = [rng.integers(n, size=(REPLICATES, n)) for n in (len(pairs), len(groups["H"]))]
    results = {}
    for gene in UP+DOWN:
        cpm = counts[gene]
        rates = [[cpm[j].mean() >= 1 for j in group] for group in indices.values()]
        if max(map(np.mean, rates)) < .5:
            results[gene] = {"class": "unmeasurable", "reason": "low_coverage"}
            continue
        # Log first, then average repeated biopsies within a donor and tissue.
        x = np.log2(cpm+.5)
        lesion, normal, healthy = [np.array([x[j].mean() for j in indices[k]]) for k in "LNH"]
        ln, lh = float((lesion-normal).mean()), float(lesion.mean()-healthy.mean())
        sign = 1 if gene in UP else -1
        change = float(sign*(normal.mean()-healthy.mean()))
        require(abs(change-sign*(lh-ln)) < 1e-10, "Lesion mean did not cancel")
        lb, nb = [x[pair_draw].mean(axis=1) for x in (lesion, normal)]
        hb = healthy[control_draw].mean(axis=1)
        ci = bounds(sign*(nb-hb))
        results[gene] = {"class": classify_skin(*ci), "change": change, "interval": ci,
                         "L_N": ln, "L_N_interval": bounds(lb-nb), "L_H": lh, "L_H_interval": bounds(lb-hb)}
    return dict(sizes=sizes, unpaired_specimens=unpaired, genes=results, score=score_skin(results, forecasts),
                labels=dict(Counter(x["class"] for x in results.values())))


def skin(files, forecasts, progress):
    with gzip.open(files["GSE193309_series_matrix.txt.gz"], "rt", encoding="utf8") as f:
        samples = metadata(csv.reader(f, delimiter="\t"), "GPL24676", "skin biopsy", 339)
    for _, title, attrs in samples:
        prefix = "_".join(attrs[k] for k in ("visit_id", "subject_id", "skin type"))
        require(title.startswith(prefix+"_") and attrs["tissue"] == "skin", "Skin metadata conflict")
    baseline = [s for s in samples if s[2]["visit_id"] == "01"]
    progress(.5, f"Reconstructed {len(baseline)} baseline skin biopsies")
    with gzip.open(files["GSE193309_count_matrix.csv.gz"], "rt", encoding="utf8") as f:
        reader = csv.reader(f)
        field, *titles = next(reader)
        require(field == "gene_name" and len(titles) == 339 and set(titles) == {s[1] for s in samples},
                "Skin matrix title mismatch")
        columns = {t: i for i, t in enumerate(titles)}
        depth, counts, seen = np.zeros(len(titles), dtype=np.int64), {}, set()
        for i, (gene, *row) in enumerate(reader, 1):
            gene = gene.upper()
            x = np.array(row, dtype=np.int64)
            require(len(x) == len(depth) and (x >= 0).all() and gene not in seen, "Invalid count row")
            seen.add(gene)
            depth += x
            if gene in UP or gene in DOWN:
                counts[gene] = x
            if i % 4000 == 0:
                progress(.5+.3*i/18304, f"Summed {i:,} of 18,304 deposited genes")
    require(len(seen) == 18304 and (depth > 0).all() and set(counts) == set(UP+DOWN), "Incomplete counts")
    cpm = {g: x/depth*1e6 for g, x in counts.items()}
    result = dict(units="log2(CPM + 0.5)", deposited_biopsies=len(samples), baseline_biopsies=len(baseline),
                  later_biopsies=len(samples)-len(baseline), deposited_genes=len(seen))
    for scope, fraction in (("arm", .9), ("all", 1.)):
        result[scope] = skin_analysis(scope, baseline, columns, cpm, forecasts)
        progress(fraction, f"Resampled and scored skin contrasts across {scope} sites")
    return result


def run(files, progress):
    frozen = files["forecasts.json"].read_text(encoding="utf8")
    require(hashlib.sha256(frozen.encode()).hexdigest() ==
            "fdcea4c39e7bec725dea4920c88a6f0d78c46600a8a1c792907cd78ab2db10b3", "Changed forecast inputs")
    forecasts = json.loads(frozen)
    first = liver(files, forecasts["liver"], progress)
    progress(.42, "Scored 36 liver genes at three margins")
    return {"liver": first, "skin": skin(files, forecasts["skin"], progress)}
