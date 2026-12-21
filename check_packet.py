"""Check this packet: manifest, seven regenerated tables, 15 metrics, proof replay and the d=52 attack.

Run from any directory:  python3 -B check_packet.py   (or python3 -OB check_packet.py)
C4 recomputes model differences only. C6 and C7 recount the full saved vectors.
Exit status 0 means every check passed; 1 means a check rejected the packet.
No SciPy call is made: every measured value is read from the bundled saved records.
"""
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import unicodedata
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPLAY = ROOT / "replay"
TABLES = REPLAY / "tables"
SEVEN = ("alias.tsv", "fixed-coordinates.tsv", "metrics.tsv", "mode-pairs.tsv",
         "origin-by-mode.tsv", "periodic.tsv", "witnesses.tsv")
METRIC_KEYS = ("finite_vectors", "finite_coords", "transpose_pairs", "mirror_matrices",
               "mode_pairs", "mode_distinct", "mode_equal", "origin_pairs", "origin_distinct",
               "origin_equal", "origin_saved_coords", "accepted_cells", "accepted_coords",
               "rounding_hold_cells", "excluded_cells")
# Scratch outputs that the bundled READMEs create inside a checkout (also listed in .gitignore).
SCRATCH = (re.compile(r"(^|/)__pycache__(/|$)"), re.compile(r"\.pyc$"), re.compile(r"^build/"),
           re.compile(r"^replay/regenerated/"), re.compile(r"^replay/tables/run[12]/"),
           re.compile(r"^replay/tables/examples[12]\.txt$"))
PROOF_LINES = (
    "finite.sum / mirror.weight / mode.projection / origin.projection: 55 saved calls",
    "wrap.transpose / kernel.branch: 72 calls, 216 coordinates",
    "periodic.alias / periodic.sign: 17 case-coordinate pairs",
    "fixed.cells: 19 accepted cells, 69 coordinates",
    "boundary examples: 100 quantities, 9 claims",
)
EXAMPLES_SHA256 = "d27a04494575281af29ad64203130c668f6533f4a7d30f8f90ce95a2e1dba3ac"
CLAIM_FIELDS = ("id", "label", "locations", "assumptions", "conclusion", "versions_and_inputs",
                "evidence", "limits", "evidence_files", "check_kind", "reproduce")
COMMAND = "python3 -B check_packet.py"
OPTIMIZED = "python3 -OB check_packet.py"
LABELS = {
    "C1": "finite.sum", "C2": "wrap.transpose", "C3": "mirror.weight",
    "C4": "kernel.branch (implementation path)", "C5": "kernel.branch (one-sided kernels)",
    "C6": "mode.projection", "C7": "origin.projection P and Q", "C8": "reproducible tables",
}
PROVENANCE_PATHS = {
    "documentation": ("claims.json", "README.md", "VERIFICATION-RECORD.md", "replay/PAPER.md", "changes.md"),
    "tables": tuple("replay/tables/" + name for name in
                    ("outputs.sha256", "metrics.tsv", "threshold-observations.tsv", "witnesses.tsv")),
}
# The public v1 layout is independent of both the manifest and the files found on disk.
PACKET = set("""
    .github/workflows/check.yml .gitignore .zenodo.json AGENTS.md Apache-2.0.txt CC-BY-4.0.txt
    CHANGELOG.md CITATION.cff LICENSE PROVENANCE.json README.md TABLES.md VERIFICATION-RECORD.md
    changes.md check_packet.py claims.json replay/PAPER.md replay/README.md
    replay/sources/REFERENCES.md replay/stages/VERIFICATION.md
""".split())
PACKET.update("replay/proofs/" + name for name in """
    ARITHMETIC.md CELLS.md FINITE.md LIMITS.md TRANSPOSE.md arithmetic.py arithmetic.tsv boundary.py
    boundary.tsv cells.py check.py finite-calls.tsv finite.py fixed-calls.tsv transpose.py transpose.tsv
""".split())
PACKET.update("replay/tables/" + name for name in SEVEN + tuple("""
    GUIDE.md README.md check.py examples.py finite-calls.tsv finite-matrices.tsv finite.md
    finite_tables.py fixed-measurements.tsv fixed_tables.py outputs.sha256 paper_metrics.py
    periodic-observations.tsv periodic_tables.py rebuild.py threshold-observations.tsv
""".split()))
EPS = 2.0 ** -52
BS = chr(92)


class Reject(Exception):
    pass


def need(condition, message):
    if not condition:
        raise Reject(message)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def folded(name):
    return unicodedata.normalize("NFC", name).casefold()


def is_scratch(rel):
    for pattern in SCRATCH:
        if pattern.search(rel):
            return True
    return False


def check_manifest():
    path = ROOT / "MANIFEST.sha256"
    need(path.is_file(), "MANIFEST.sha256 is missing")
    lines = path.read_text(encoding="utf-8").splitlines()
    need(len(lines) > 0, "MANIFEST.sha256 is empty")
    listed = {}
    seen = set()
    for number, line in enumerate(lines, 1):
        match = re.fullmatch(r"([0-9a-f]{64})  ([^\s].*)", line)
        need(match is not None, f"MANIFEST.sha256 line {number} is malformed")
        digest, rel = match.groups()
        need(not rel.startswith("/") and ".." not in rel.split("/") and "\\" not in rel,
             f"MANIFEST.sha256 line {number}: path leaves the packet")
        need(rel != "MANIFEST.sha256", "MANIFEST.sha256 must not list itself")
        key = folded(rel)
        need(key not in seen, f"MANIFEST.sha256 lists {rel} twice")
        seen.add(key)
        listed[rel] = digest
    exact_keys(listed, PACKET, "MANIFEST.sha256")
    need(len(set(listed.values())) == len(listed), "MANIFEST.sha256: duplicate digest")
    actual = set()
    for file in ROOT.rglob("*"):
        rel = file.relative_to(ROOT).as_posix()
        if rel == ".git" or rel.startswith(".git/") or is_scratch(rel):
            continue
        need(not file.is_symlink(), f"symbolic link in packet: {rel}")
        if file.is_file():
            actual.add(rel)
    actual.discard("MANIFEST.sha256")
    missing = sorted(set(listed) - actual)
    extra = sorted(actual - set(listed))
    need(not missing, f"files listed but absent: {', '.join(missing)}")
    need(not extra, f"files present but not listed: {', '.join(extra)}")
    for rel, digest in sorted(listed.items()):
        need(sha256(ROOT / rel) == digest, f"SHA-256 differs for {rel}")
    return len(listed)


def child_command(script, *args):
    command = [sys.executable, "-B"]
    if sys.flags.optimize:
        command.append("-O")
    return command + [str(script)] + [str(a) for a in args]


def child_env():
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def run(script, *args, cwd):
    result = subprocess.run(child_command(script, *args), cwd=cwd, env=child_env(),
                            capture_output=True, text=True, timeout=600)
    return result.returncode, result.stdout, result.stderr


def check_child_flag(work):
    probe = Path(work) / "flag_probe.py"
    probe.write_text("import sys\nprint(sys.flags.optimize, sys.flags.dont_write_bytecode)\n", encoding="utf-8")
    code, out, err = run(probe, cwd=work)
    probe.unlink()
    want = f"{1 if sys.flags.optimize else 0} 1"
    need(code == 0 and out.strip() == want, f"child interpreter flags differ: {out.strip()!r} {err.strip()!r}")
    return want


def read_tsv(path, header):
    need(path.is_file(), f"missing table {path.name}")
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    need(len(rows) > 1, f"{path.name} has no data rows")
    need(tuple(rows[0]) == tuple(header), f"{path.name} header differs")
    return rows[1:]


def check_tables(work):
    outs = []
    for label in ("first", "second"):
        out = Path(work) / label
        out.mkdir()
        code, stdout, stderr = run(TABLES / "rebuild.py", "--out", out, cwd=work)
        need(code == 0, f"rebuild.py ({label}) exited {code}: {stderr.strip()}")
        outs.append(out)
    code, stdout, stderr = run(TABLES / "check.py", "--out", outs[0], "--paper", REPLAY / "PAPER.md", cwd=work)
    need(code == 0, f"tables/check.py exited {code}: {stderr.strip() or stdout.strip()}")
    need("OK 15 visible technical note values and units" in stdout.splitlines(),
         "tables/check.py did not confirm the 15 technical note values")
    names = sorted(SEVEN + ("outputs.sha256",))
    for out in outs:
        need(sorted(p.name for p in out.iterdir()) == names, f"unexpected files in {out.name} output")
    for name in names:
        bundled = (TABLES / name).read_bytes()
        need(len(bundled) > 0, f"bundled {name} is empty")
        for out in outs:
            need((out / name).read_bytes() == bundled, f"regenerated {name} differs from replay/tables/{name}")
    return outs[0]


def metrics(out):
    rows = read_tsv(out / "metrics.tsv", ("key", "value"))
    values = {}
    for key, value in rows:
        need(key in METRIC_KEYS, f"unregistered metric {key}")
        need(key not in values, f"duplicate metric {key}")
        need(re.fullmatch(r"[0-9]+", value) is not None, f"metric {key} is not a natural number")
        values[key] = int(value)
    need(tuple(sorted(values)) == tuple(sorted(METRIC_KEYS)), "metric set differs from the 15 registered keys")
    return values


def check_links():
    note = (REPLAY / "PAPER.md").read_text(encoding="utf-8")
    links = [t for t in re.findall(r"\]\(([^)\s]+)\)", note) if not t.startswith(("http://", "https://"))]
    required = {"tables/" + name for name in SEVEN}
    required.update(("tables/README.md", "stages/VERIFICATION.md", "proofs/LIMITS.md",
                     "sources/REFERENCES.md"))
    exact_keys(links, required, "technical note links")
    need(len(links) == len(required), "duplicate relative link in technical note")
    for target in links:
        need((REPLAY / target).is_file(), f"relative link target missing: replay/{target}")
    return len(links)


def render_tables(out):
    parts = ["# Tables", "",
             "The seven tables regenerated by `replay/tables/rebuild.py` from the bundled saved records.",
             "`check_packet.py` regenerates them and requires this file to match byte for byte.",
             "Columns and units are explained in `replay/tables/GUIDE.md` (Japanese).", ""]
    for name in SEVEN:
        with (out / name).open(encoding="utf-8", newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
        parts.append(f"## {name}")
        parts.append("")
        parts.append(f"{len(rows) - 1} rows.")
        parts.append("")
        parts.append("| " + " | ".join(rows[0]) + " |")
        parts.append("|" + "---|" * len(rows[0]))
        for row in rows[1:]:
            parts.append("| " + " | ".join(cell.replace("|", BS + "|") for cell in row) + " |")
        parts.append("")
    return "\n".join(parts)


def check_tables_md(out):
    path = ROOT / "TABLES.md"
    need(path.is_file(), "TABLES.md is missing")
    need(path.read_text(encoding="utf-8") == render_tables(out), "TABLES.md differs from the regenerated tables")


def check_proofs(work):
    code, out, err = run(REPLAY / "proofs" / "check.py", cwd=work)
    need(code == 0, f"proofs/check.py exited {code}: {err.strip()}")
    need(tuple(out.splitlines()) == PROOF_LINES, "proofs/check.py output differs from the expected five lines")
    code, out, err = run(TABLES / "examples.py", cwd=work)
    need(code == 0, f"tables/examples.py exited {code}: {err.strip()}")
    digest = hashlib.sha256(out.encode("utf-8")).hexdigest()
    need(digest == EXAMPLES_SHA256, f"tables/examples.py output SHA-256 {digest} differs")


def exact_keys(actual, expected, where):
    missing = sorted(set(expected) - set(actual))
    extra = sorted(set(actual) - set(expected))
    need(not missing and not extra, f"{where}: missing={missing}, unregistered={extra}")


def read_json(name):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            need(key not in result, f"{name}: duplicate JSON key {key!r}")
            result[key] = value
        return result

    return json.loads((ROOT / name).read_text(encoding="utf-8"), object_pairs_hook=unique)


def fields(record, names, where, structured=()):
    need(isinstance(record, dict), f"{where}: expected an object")
    exact_keys(record, names, where)
    for name in names:
        if name in structured:
            continue
        value = record[name]
        need(isinstance(value, str) and value.strip(), f"{where}: invalid {name}")


def nonempty_list(items, where):
    need(isinstance(items, list) and items, f"{where}: expected a nonempty list")
    return items


def strings(items, where):
    for item in nonempty_list(items, where):
        need(isinstance(item, str) and item.strip(), f"{where}: invalid string")
    need(len(set(items)) == len(items), f"{where}: duplicate entry")
    return items


def check_locations(record, where, lines):
    for loc in strings(record["locations"], where + " locations"):
        match = re.fullmatch(r"replay/PAPER\.md:L([1-9]\d*)(?:-L([1-9]\d*))?", loc)
        need(match and 1 <= int(match[1]) <= int(match[2] or match[1]) <= lines,
             f"{where}: invalid location {loc!r}")


def check_claims():
    data = read_json("claims.json")
    nested = ("stage_terms", "claims", "reference_only", "prior_work", "not_claimed", "remaining_obligations")
    fields(data, ("title_ja", "title_en", "version", "model") + nested, "claims.json", nested)
    fields(data["stage_terms"], ("stage_1", "stage_2", "public_claim_rule"), "stage_terms")
    for name in ("prior_work", "not_claimed", "remaining_obligations"):
        strings(data[name], name)
    lines = len((REPLAY / "PAPER.md").read_text(encoding="utf-8").splitlines())
    for ref in nonempty_list(data["reference_only"], "reference_only"):
        fields(ref, ("label", "statement", "status", "locations"), "reference_only", ("locations",))
        check_locations(ref, "reference_only", lines)
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    blocks = re.findall(r"^```sh\n(.*?)^```$", readme, re.M | re.S)
    commands = {line for block in blocks for line in block.splitlines()}
    expectations = {}
    for claim in nonempty_list(data["claims"], "claims"):
        fields(claim, CLAIM_FIELDS, "claim", ("locations", "evidence_files", "reproduce"))
        key = claim["id"]
        need(key in LABELS, f"unregistered claim id {key}")
        need(key not in expectations, f"duplicate claim id {key}")
        need(claim["label"] == LABELS[key], f"{key}: incorrect label")
        check_locations(claim, key, lines)
        for path in strings(claim["evidence_files"], key + " evidence_files"):
            need(path in PACKET and (ROOT / path).is_file(), f"{key}: unregistered evidence {path}")
        steps = nonempty_list(claim["reproduce"], key + " reproduce")
        expected = (COMMAND, OPTIMIZED) if key == "C8" else (COMMAND,)
        need(len(steps) == len(expected), f"{key}: unexpected number of reproduction steps")
        for step, command in zip(steps, expected):
            fields(step, ("command", "expect"), key + " reproduce")
            need(step["command"] == command and command in commands,
                 f"{key}: expected README command {command!r}")
        expectations[key] = [step["expect"] for step in steps]
    exact_keys(expectations, LABELS, "claims.json ids")
    need(expectations["C8"] == ["exit 0, last line starts with PASS", "same stdout and exit code as -B"],
         "C8: incorrect expectations")
    return expectations


def check_provenance():
    data = read_json("PROVENANCE.json")
    nested = ("documentation", "tables", "replay_parts")
    fields(data, ("title", "title_ja", "version", "note_source", "TABLES.md", "measurements",
                  "build", "reproduction") + nested, "PROVENANCE.json", nested)
    fields(data["replay_parts"], ("replay/ (PAPER.md, README.md)", "replay/tables/",
                                    "replay/proofs/", "replay/stages/", "replay/sources/"), "replay_parts")
    listed = {"TABLES.md": data["TABLES.md"]}
    for group, paths in PROVENANCE_PATHS.items():
        entries = data[group]
        fields(entries, paths, "PROVENANCE.json " + group)
        need(not listed.keys() & entries.keys(), f"duplicate provenance path in {group}")
        listed.update(entries)
    for rel, digest in listed.items():
        need(re.fullmatch(r"[0-9a-f]{64}", digest), f"PROVENANCE.json: malformed digest for {rel}")
    need(len(set(listed.values())) == len(listed), "PROVENANCE.json: duplicate digest")
    for rel, digest in listed.items():
        need(sha256(ROOT / rel) == digest, f"PROVENANCE.json: SHA-256 differs for {rel}")
    return len(listed)


def read_threshold():
    header = ("version", "case", "i", "observed_hex")
    rows = read_tsv(TABLES / "threshold-observations.tsv", header)
    registered = {("1.17.0", "B", str(i)) for i in range(3)}
    for version in ("1.17.0", "1.18.1"):
        for direction in "FR":
            for d in (51, 52, 53):
                for i in range(3):
                    registered.add((version, f"{direction}{d}", str(i)))
    saved = {}
    for row in rows:
        need(len(row) == 4, f"threshold row has {len(row)} fields")
        key = tuple(row[:3])
        need(key in registered, f"unregistered threshold key {key}")
        need(key not in saved, f"duplicate threshold key {key}")
        try:
            value = float.fromhex(row[3])
        except (ValueError, OverflowError):
            raise Reject(f"unreadable value {row[3]!r} at {key}")
        need(value == value and abs(value) <= 4.0, f"value out of range at {key}: {row[3]}")
        need(value.hex() == row[3], f"non-canonical binary64 text at {key}: {row[3]}")
        saved[key] = Fraction(value)
    missing = sorted(registered - set(saved))
    need(not missing, f"missing threshold keys: {missing}")
    return saved


def kernel(case):
    if case == "B":
        return (3 * EPS, 0.0, 2 * EPS)
    h = 2.0 ** -int(case[1:])
    return (h, 0.0, 0.0) if case[0] == "F" else (0.0, 0.0, h)


def wrap_sum(x, w, i):
    centre = len(w) // 2
    return sum(Fraction(w[j]) * Fraction(x[(i + centre - j) % len(x)]) for j in range(len(w)))


def pair_rule(w):
    left, right = w[0], w[2]
    if abs(left - right) <= EPS:
        return (right, w[1], right), "symmetric"
    if abs(left + right) <= EPS:
        return (-right, w[1], right), "antisymmetric"
    return w, "general"


def single_rule(w):
    return tuple(c if abs(c) > EPS else 0.0 for c in w)


def attack(saved):
    x = (0.0, 2.0 ** 52, 0.0)
    matched = 0
    single_d52 = 0
    report = []
    for key in sorted(saved):
        version, case, i = key
        w = kernel(case)
        effective, branch = pair_rule(w)
        predicted = wrap_sum(x, effective, int(i))
        need(saved[key] == predicted, f"saved {saved[key]} differs from pair-rule prediction {predicted} at {key}")
        matched += 1
        if case in ("F52", "R52"):
            single = wrap_sum(x, single_rule(w), int(i))
            single_d52 += saved[key] == single
            if i == "0":
                report.append(f"{version} {case} coordinate 0: definition {wrap_sum(x, w, 0)}, pair rule {predicted} "
                              f"({branch}), single-coefficient exclusion {single}, saved {saved[key]}")
    need(matched == 39 and len(report) == 4, "attack did not cover the registered rows")
    return matched, single_d52, report


def recount_finite(calls, matrices):
    """Keep labelled inputs distinct even when two labels encode the same array."""
    modes, origins = defaultdict(list), defaultdict(list)
    coords = 0
    for (n, m, x, w, mode, o), (vector, _) in calls.items():
        modes[n, m, x, w, o].append(vector)
        origins[n, m, x, w, mode].append(vector)
        coords += len(vector)
    totals = Counter()
    for (kind, *_), (lhs, rhs) in matrices.items():
        need(lhs == rhs, f"unequal {kind} matrix entries")
        totals[kind] += 1
        totals[kind + "_entries"] += len(lhs)
    yield "C1", f"C1: {len(calls)} vectors, {coords} coordinates"
    yield "C2", f"C2: {totals['transpose']} transpose pairs, {totals['transpose_entries']} entry pairs"
    yield "C3", f"C3: {totals['weighted']} mirror matrices, {totals['weighted_entries']} entry pairs"

    schedules = feasible = minima = witnesses = 0
    for (n, *_), outputs in modes.items():
        # A difference must survive deletion of any one scheduled coordinate.
        # Retain multiplicities for witnesses, including pairs with the same support.
        differences = [sum(1 << i for i in range(n) if a[i] != b[i])
                       for a, b in combinations(outputs, 2) if a != b]
        witnesses += sum(d.bit_count() == 1 for d in differences)
        sizes = Counter()
        for mask in range(1 << n):
            schedules += 1
            if all((mask & d).bit_count() >= 2 for d in differences):
                sizes[mask.bit_count()] += 1
        if sizes:
            feasible += 1
            minima += sizes[min(sizes)]
    yield "C6", (f"C6: {len(modes)} inputs, {schedules} schedules, {feasible} feasible, "
                 f"{len(modes) - feasible} infeasible, {minima} minimum schedules, {witnesses} merge witnesses")

    classes = unequal = declarations = compatible = 0
    for outputs in origins.values():
        counts = Counter(outputs)
        classes += len(counts)
        unequal += sum(a != b for a, b in combinations(outputs, 2))
        declarations += len(outputs) ** 2
        compatible += sum(size ** 2 for size in counts.values())
    need(declarations - compatible == 2 * unequal, "origin pair and declaration counts disagree")
    yield "C7", (f"C7: {len(origins)} groups, {classes} classes, {unequal} unequal pairs, "
                 f"{declarations} full-length declarations, {compatible} compatible, "
                 f"{declarations - compatible} contradicted")


def model_differences(signals, w, classify):
    """Count exact predicted differences, without access to the stage-2 returns."""
    radius = len(w) // 2
    different = total = 0
    for taps in (w, w[::-1]):
        _, selected, _ = classify(taps)
        for x in signals:
            for origin in range(-radius, radius + 1):
                for i in range(len(x)):
                    different += wrap_sum(x, taps, i + origin) != wrap_sum(x, selected, i + origin)
                    total += 1
    return different, total


def recount_branch(classify):
    e = [model_differences([(0, 2**52, 0)], kernel(f"F{d}"), classify) for d in (51, 52, 53)]
    ell = [model_differences([(1, 0), (0, 1)], (0, 0, 0, 0, b, 0, EPS), classify) for b in (-EPS, EPS)]
    total = tuple(map(sum, zip(*(e + ell))))

    def ratios(rows):
        return " ".join(f"{diff}/{size}" for diff, size in rows)

    return f"C4 model only: E {ratios(e)}, L {ratios(ell)}, total {ratios([total])}"


def main():
    files = check_manifest()
    print(f"manifest: {files} files matched")
    expectations = check_claims()
    # The replay scripts use sibling imports. Reuse their registered domains.
    sys.path.insert(0, str(TABLES))
    import check as tables_check
    import finite_tables
    import paper_metrics
    import periodic_tables

    note = paper_metrics.read_text(REPLAY / "PAPER.md")
    counts = paper_metrics.counts(paper_metrics.paper_rows(note), "technical note")
    saved = read_threshold()
    tables_check.fingerprint_table(TABLES / "outputs.sha256")
    for name in SEVEN:
        tables_check.table(TABLES / name)
    calls, matrices = finite_tables.load_measurements()
    fingerprints = check_provenance()
    print(f"claims.json: {len(expectations)} claims with evidence files and README commands")
    print(f"PROVENANCE.json: {fingerprints} fingerprints matched")
    with tempfile.TemporaryDirectory() as work:
        check_child_flag(work)
        print("child interpreters: optimisation flag and -B passed on from this run")
        out = check_tables(work)
        print("seven tables: two regenerations equal the bundled tables and outputs.sha256")
        values = metrics(out)
        for key in METRIC_KEYS:
            need(counts[key] == values[key], f"technical note {key}={counts[key]}, metrics.tsv={values[key]}")
        print("15 metrics: technical note values and units match regenerated counts and registered units")
        check_tables_md(out)
        print("TABLES.md: matches the regenerated tables")
        check_proofs(work)
        print("proofs/check.py: five expected lines; tables/examples.py output matched")
    links = check_links()
    print(f"relative links: {links} in the technical note resolve inside replay/")
    results = dict(recount_finite(calls, matrices))
    results["C4"] = recount_branch(periodic_tables.classify)
    matched, single, report = attack(saved)
    results["C5"] = (f"attack d=52: pair rule matched {matched}/39 saved rows; "
                     f"single-coefficient exclusion matched {single}/12 d=52 coordinates")
    for key, line in sorted(results.items()):
        need(expectations[key] == [f"exit 0, line '{line}'"], f"{key}: expectation differs from {line!r}")
        if key == "C5":
            for detail in report:
                print(detail)
        print(line)
    print("PASS: manifest, seven tables, 15 metrics, proofs, links, claims and d=52 attack")


if __name__ == "__main__":
    try:
        main()
    except Reject as error:
        print(f"REJECT: {error}", file=sys.stderr)
        sys.exit(1)
    except (OSError, ValueError, csv.Error, OverflowError, RecursionError, subprocess.SubprocessError) as error:
        print(f"REJECT: {type(error).__name__}: {error}", file=sys.stderr)
        sys.exit(1)
