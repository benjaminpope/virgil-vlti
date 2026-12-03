#!/usr/bin/env python3
"""Resolve, fetch and check the ESO archive products used to validate virgil-vlti.

The reference data are ESO's own archive products (Phase 3 GRAVITY OIFITS files), fetched
live by archive identifier. Nothing is redistributed: the repository holds only identifiers,
file sizes, sha256 sums and header facts (``manifest.json``).

    python validation/fetch.py resolve [--case ID ...]   # network: write manifest.json
    python validation/fetch.py fetch   [--case ID ...]   # network: download, pin sha256
    python validation/fetch.py check   [--case ID ...] [--strict]   # offline

See ``validation/README.md``. Standard library plus astropy (which brings PyYAML).
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import http.client
import io
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES_PATH = HERE / "cases.yaml"
MANIFEST_PATH = HERE / "manifest.json"

SCHEMA = "virgil-vlti-validation/manifest/1"
CASES_SCHEMA = "virgil-vlti-validation/cases/1"
TAP_URL = "https://archive.eso.org/tap_obs"
DATAPORTAL_URL = "https://dataportal.eso.org/dataPortal/file"
CACHE_ENV = "VIRGIL_VLTI_VALIDATION_CACHE"
TAP_ENV = "VIRGIL_VLTI_VALIDATION_TAP_URL"
DEFAULT_CACHE = "~/.cache/virgil-vlti-validation"
USER_AGENT = "validation-fetch/1"
ORIGFILE_PREFIX = "ivo://eso.org/origfile?"
CARD = 80

STATUSES = ("verified", "unverified", "dropped")
FIELDS = ("single", "dual")
POLARISATIONS = ("combined", "split")
RESOLUTIONS = ("LOW", "MEDIUM", "HIGH")
ARRAYS = ("AT", "UT")
ROLES = ("calibrated", "science", "calibrator")

# Paranal local night D (evening date) holds observations starting between D+0.5 and D+1.5 d UT
# (noon to noon UT: the convention of virgil_vlti.products.NIGHT_BOUNDARY_UT_HOURS).
NIGHT_START, NIGHT_END = 0.5, 1.5


class ValidationError(RuntimeError):
    """A problem with the cases, the archive or the manifest that the user must resolve."""


# --------------------------------------------------------------------------- cases


def load_cases(path: Path = CASES_PATH) -> list[dict]:
    """Read ``cases.yaml`` and check its structure."""
    import yaml

    doc = yaml.safe_load(Path(path).read_text())
    if doc.get("schema") != CASES_SCHEMA:
        raise ValidationError(f"{path}: schema must be {CASES_SCHEMA!r}")
    cases = doc.get("cases") or []
    ids = [c["id"] for c in cases]
    if len(ids) != len(set(ids)):
        raise ValidationError(f"{path}: duplicate case ids")
    for c in cases:
        problems = case_problems(c)
        if problems:
            raise ValidationError(f"{path}: case {c.get('id')}: " + "; ".join(problems))
    return cases


def case_problems(c: dict) -> list[str]:
    """Return the structural problems in one case entry (empty when it is well formed)."""
    problems = []
    for key in (
        "id", "programme", "night", "science_targets", "field", "polarisation",
        "resolution", "array", "status",
    ):  # fmt: skip
        if key not in c:
            problems.append(f"missing {key!r}")
    if problems:
        return problems
    enums = (
        ("field", FIELDS),
        ("polarisation", POLARISATIONS),
        ("resolution", RESOLUTIONS),
        ("array", ARRAYS),
        ("status", STATUSES),
    )
    for key, allowed in enums:
        if c[key] not in allowed:
            problems.append(f"{key} {c[key]!r} not in {allowed}")
    try:
        dt.date.fromisoformat(str(c["night"]))
    except ValueError:
        problems.append(f"night {c['night']!r} is not an ISO date")
    if not c["science_targets"] or not all(isinstance(t, str) for t in c["science_targets"]):
        problems.append("science_targets must be a non-empty list of strings")
    if "calibrators" in c and (
        not isinstance(c["calibrators"], list)
        or not c["calibrators"]
        or not all(isinstance(t, str) for t in c["calibrators"])
    ):
        problems.append("calibrators must be a non-empty list of strings")
    if "binary" in c and not isinstance(c["binary"], bool):
        problems.append("binary must be true or false")
    return problems


# --------------------------------------------------------------------------- helpers


def mjd_of(date: dt.date) -> float:
    """Modified Julian Date at 00:00 UT on a calendar date."""
    return (date - dt.date(1858, 11, 17)).days


def chunks(items: list, n: int):
    """Yield successive slices of at most ``n`` items (keeps TAP URLs short)."""
    for i in range(0, len(items), n):
        yield items[i : i + n]


def sql_quote(text: str) -> str:
    return "'" + text.replace("'", "''") + "'"


def safe_name(dp_id: str) -> str:
    """Cache file name for an archive identifier (colons are not portable in file names)."""
    return re.sub(r"[^A-Za-z0-9._-]", "_", dp_id) + ".fits"


def cache_dir(arg: str | None = None) -> Path:
    return Path(arg or os.environ.get(CACHE_ENV) or DEFAULT_CACHE).expanduser()


def parse_time(text: str) -> dt.datetime:
    """Parse an archive timestamp (``2021-03-21T05:15:36.670Z`` or without the ``Z``) as UTC."""
    t = dt.datetime.fromisoformat(text.strip())  # accepts a trailing Z from Python 3.11
    return t if t.tzinfo else t.replace(tzinfo=dt.UTC)


def sha256_file(path: Path) -> tuple[str, int]:
    h, n = hashlib.sha256(), 0
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
            n += len(chunk)
    return h.hexdigest(), n


# --------------------------------------------------------------------------- TAP


def effective_tap_url(arg: str | None = None) -> str:
    """The TAP service in use: the argument, else ``$VIRGIL_VLTI_VALIDATION_TAP_URL``, else ESO."""
    return (arg or os.environ.get(TAP_ENV) or TAP_URL).rstrip("/")


def tap_query(adql: str, tap_url: str | None = None, retries: int = 3) -> list[dict]:
    """Run a synchronous ADQL query and return the rows as dicts of strings."""
    base = effective_tap_url(tap_url)
    if not base.endswith("/sync"):
        base += "/sync"
    params = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "20000", "QUERY": adql}
    )
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(f"{base}?{params}", headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=180) as r:
                text = r.read().decode("utf-8")
            return list(csv.DictReader(io.StringIO(text)))
        except urllib.error.HTTPError as e:
            if e.code < 500:  # a rejected query will not improve on retry
                raise ValidationError(f"TAP error {e.code} for: {adql}\n{e.read()[:400]!r}") from e
            last = e
            time.sleep(2 * (attempt + 1))
        except (urllib.error.URLError, TimeoutError) as e:
            last = e
            time.sleep(2 * (attempt + 1))
    raise ValidationError(f"cannot reach the TAP service at {base}: {last}")


OBSCORE_COLUMNS = (
    "dp_id, dataproduct_subtype, target_name, t_min, obs_release_date, access_estsize, "
    "obs_creator_did, facility_name, em_res_power, obstech, proposal_id"
)


def calibrated_query(case: dict) -> str:
    d = dt.date.fromisoformat(str(case["night"]))
    lo, hi = mjd_of(d) + NIGHT_START, mjd_of(d) + NIGHT_END
    return (
        f"SELECT {OBSCORE_COLUMNS} FROM ivoa.ObsCore WHERE instrument_name='GRAVITY' "
        f"AND dataproduct_subtype='calibrated' AND proposal_id={sql_quote(case['programme'])} "
        f"AND t_min > {lo} AND t_min < {hi} ORDER BY t_min"
    )


def stems_query(stems: list[str]) -> str:
    likes = " OR ".join(
        f"obs_creator_did LIKE {sql_quote(ORIGFILE_PREFIX + s + '%')}" for s in sorted(stems)
    )
    return (
        f"SELECT {OBSCORE_COLUMNS} FROM ivoa.ObsCore WHERE instrument_name='GRAVITY' "
        f"AND ({likes}) ORDER BY t_min"
    )


def raw_query(raw_ids: list[str]) -> str:
    ids = ", ".join(sql_quote(i) for i in sorted(raw_ids))
    return f"SELECT dp_id, release_date, prog_id FROM dbo.raw WHERE dp_id IN ({ids})"


# --------------------------------------------------------------------------- headers


def find_header_end(data: bytes) -> int | None:
    """Offset just after the END card in ``data`` (a primary header), or None if absent."""
    for i in range(0, len(data) - CARD + 1, CARD):
        if data[i : i + 8] == b"END     " and not data[i + 8 : i + CARD].strip():
            return i + CARD
    return None


def parse_header_bytes(data: bytes):
    from astropy.io import fits

    end = find_header_end(data)
    if end is None:
        raise ValidationError("no END card in the bytes read")
    return fits.Header.fromstring(data[:end].decode("ascii", "replace"))


def with_retries(fn, attempts: int = 4):
    """Call ``fn()``, retrying transient server and network errors with a growing pause."""
    for attempt in range(attempts):
        try:
            return fn()
        except urllib.error.HTTPError as e:
            if e.code < 500 or attempt == attempts - 1:
                raise
        except (urllib.error.URLError, TimeoutError):
            if attempt == attempts - 1:
                raise
        time.sleep(3 * (attempt + 1))


def read_remote_header(dp_id: str, limit: int = 8 << 20):
    """Read a primary header from the data portal, stopping at its END card."""

    def read() -> bytes:
        req = urllib.request.Request(
            f"{DATAPORTAL_URL}/{urllib.parse.quote(dp_id)}",
            headers={"User-Agent": USER_AGENT, "Range": f"bytes=0-{limit - 1}"},
        )
        buf = b""
        with urllib.request.urlopen(req, timeout=120) as r:
            while len(buf) < limit:
                chunk = r.read(1 << 16)
                if not chunk:
                    break
                buf += chunk
                if find_header_end(buf[: len(buf) - len(buf) % CARD]) is not None:
                    break
        return buf

    return parse_header_bytes(with_retries(read))


_REC = re.compile(r"^ESO PRO REC(\d+) (.+)$")
_PARAM = re.compile(r"^PARAM(\d+) NAME$")
_FILE = re.compile(r"^(RAW|CAL)(\d+) NAME$")


def _scalar(v):
    return v if isinstance(v, str | int | float | bool) or v is None else str(v)


def parse_recipes(header) -> list[dict]:
    """Collect the ``ESO PRO RECi`` cards: pipeline id, parameters, raw and calibration inputs."""
    recs: dict[int, dict] = {}
    for key in header:
        m = _REC.match(key)
        if not m:
            continue
        i, rest = int(m.group(1)), m.group(2)
        rec = recs.setdefault(
            i, {"index": i, "id": None, "pipe_id": None, "params": {}, "raw": {}, "cal": {}}
        )
        value = _scalar(header[key])
        if rest == "ID":
            rec["id"] = value
        elif rest == "PIPE ID":
            rec["pipe_id"] = value
        elif pm := _PARAM.match(rest):
            rec["params"][value] = _scalar(header.get(f"ESO PRO REC{i} PARAM{pm.group(1)} VALUE"))
        elif fm := _FILE.match(rest):
            kind = "raw" if fm.group(1) == "RAW" else "cal"
            catg = header.get(f"ESO PRO REC{i} {fm.group(1)}{fm.group(2)} CATG")
            rec[kind][int(fm.group(2))] = {"name": value, "catg": catg}
    out = []
    for i in sorted(recs):
        r = recs[i]
        r["raw"] = [r["raw"][k] for k in sorted(r["raw"])]
        r["cal"] = [r["cal"][k] for k in sorted(r["cal"])]
        out.append(r)
    return out


DIAMETER_KEYS = (
    "ESO FT ROBJ NAME",
    "ESO FT ROBJ DIAMETER",
    "ESO INS SOBJ NAME",
    "ESO INS SOBJ DIAMETER",
    "ESO OBS TARG NAME",
)


def field_of(header) -> str | None:
    """``single`` or ``dual`` from the header, or None when it records neither.

    Reads ``ESO QC FIELD MODE``, then ``ESO PRO CATG`` and ``INSMODE``; a header that names no
    mode is not assumed to be single-field.
    """
    candidates = (
        str(header.get("ESO QC FIELD MODE", "")),
        str(header.get("ESO PRO CATG", "")),
        str(header.get("INSMODE", "")).split(",")[0],
    )
    for text in candidates:
        for mode in ("SINGLE", "DUAL"):
            if text.strip().upper().startswith(mode):
                return mode.lower()
    return None


def parse_header_facts(header) -> dict:
    """The header facts the validation records for one product (JSON-serialisable)."""
    recipes = parse_recipes(header)
    viscal = next((r for r in recipes if r["id"] == "gravity_viscal"), None)
    diam = {}
    for key in header:
        if (key.startswith("ESO QC TF CAL_") and "DIAM" in key) or key in DIAMETER_KEYS:
            diam[key] = _scalar(header[key])
    return {
        "pro_catg": header.get("ESO PRO CATG"),
        "prodcatg": header.get("PRODCATG"),
        "viscal_state": header.get("VISCAL"),
        "procsoft": header.get("PROCSOFT"),
        "pipeline_id": next((r["pipe_id"] for r in recipes if r["pipe_id"]), None),
        "object": header.get("OBJECT"),
        "prog_id": header.get("PROG_ID"),
        "date_obs": header.get("DATE-OBS"),
        "mjd_obs": header.get("MJD-OBS"),
        "telescope": header.get("TELESCOP"),
        "insmode": header.get("INSMODE"),
        "field": field_of(header),
        "resolution": header.get("ESO INS SPEC RES"),
        "spec_res": header.get("SPEC_RES"),
        "polarisation": str(header.get("ESO INS POLA MODE", "")).lower() or None,
        # The rest of the setup `gravity_viscal` matches calibrators on (gravi_calib_setupstring):
        # the fringe-tracker polarisation mode and the two detector integration times.
        "ft_polarisation": header.get("ESO FT POLA MODE"),
        "sc_dit_s": header.get("ESO DET2 SEQ1 DIT"),
        "ft_dit_s": header.get("ESO DET3 SEQ1 DIT"),
        "sobj_xy_mas": [header.get("ESO INS SOBJ X"), header.get("ESO INS SOBJ Y")],
        "stations": [header.get(f"ESO ISS CONF STATION{i}") for i in range(1, 5)],
        "provenance": [header[k] for k in header if re.fullmatch(r"PROV\d+", k)],
        "diameter_cards": diam,
        "recipes": recipes,
        "viscal_recipe_index": None if viscal is None else viscal["index"],
    }


def array_of(telescope: str | None) -> str | None:
    """``AT`` or ``UT`` from a TELESCOP value such as ``ESO-VLTI-A1234``."""
    m = re.search(r"VLTI-([AU])\d{4}", telescope or "")
    return {"A": "AT", "U": "UT"}.get(m.group(1)) if m else None


def raw_ids_of(facts: dict) -> list[str]:
    """Archive identifiers of the raw frames behind a product (from its first recipe)."""
    names = []
    for rec in facts["recipes"][:1]:
        names += [r["name"] for r in rec["raw"] if str(r["name"]).startswith("GRAVI.")]
    return sorted({re.sub(r"\.fits(\.Z|\.fz)?$", "", n) for n in names})


def viscal_inputs(facts: dict) -> tuple[list[str], list[str]]:
    """(science stems, calibrator stems) named by the product's ``gravity_viscal`` recipe."""
    i = facts["viscal_recipe_index"]
    if i is None:
        raise ValidationError("the product records no gravity_viscal recipe")
    rec = next(r for r in facts["recipes"] if r["index"] == i)
    return [r["name"] for r in rec["raw"]], [r["name"] for r in rec["cal"]]


# --------------------------------------------------------------------------- resolve


def _file_entry(row: dict, role: str) -> dict:
    did = row["obs_creator_did"]
    return {
        "id": row["dp_id"],
        "role": role,
        "original_name": did.removeprefix(ORIGFILE_PREFIX),
        "archive_subtype": row["dataproduct_subtype"],
        "target_name": row["target_name"],
        "programme": row["proposal_id"],
        "facility": row["facility_name"],
        "em_res_power": float(row["em_res_power"]) if row["em_res_power"] else None,
        "obstech": row["obstech"],
        "estimated_size_kb": int(row["access_estsize"]) if row["access_estsize"] else None,
        "obs_release_date": row["obs_release_date"],
    }


def _add_file(files: dict[str, dict], row: dict, role: str) -> None:
    """Add a product under a role; refuse an identifier that would hold two roles."""
    prev = files.get(row["dp_id"])
    if prev is not None and prev["role"] != role:
        raise ValidationError(f"{row['dp_id']} is both {prev['role']} and {role}")
    files.setdefault(row["dp_id"], _file_entry(row, role))


def _starts_with_stem(did: str, want: str) -> bool:
    """``did`` begins with ``want`` and the stem ends there (end of name, ``_`` or ``.``)."""
    return did.startswith(want) and (len(did) == len(want) or did[len(want)] in "_.")


def _match_stem(rows: list[dict], stem: str) -> dict:
    want = ORIGFILE_PREFIX + stem
    hits = [
        r
        for r in rows
        if r["dataproduct_subtype"] == "uncalibrated"
        and _starts_with_stem(r["obs_creator_did"], want)
    ]
    if len(hits) != 1:
        raise ValidationError(f"{len(hits)} uncalibrated archive products match {stem!r}")
    return hits[0]


PAIR_KEYS = ("calibrated", "science", "calibrators")
MODE_KEYS = ("field", "polarisation", "resolution", "ft_polarisation", "sc_dit_s", "ft_dit_s")


def mode_mismatch(science: list[str], calibrators: list[str], facts: dict[str, dict]) -> list[str]:
    """Setup keys on which at least one calibrator differs from the science exposure.

    The keys are the field mode, the polarisation mode, the resolution, the fringe-tracker
    polarisation mode and the two detector integration times: what ``gravity_viscal`` matches
    calibrators on, except that field mode is compared as well. With ``force-calib=true`` ESO
    calibrates with a calibrator taken in another setup, so a pair can be valid for ESO and still
    not be a like-for-like calibration. The manifest records which keys differ so that a later
    comparison is told, not left to rediscover.
    """
    return [
        key
        for key in MODE_KEYS
        if any(facts[c][key] != facts[s][key] for s in science for c in calibrators)
    ]


def resolve_case(
    case: dict, now: dt.datetime, tap=tap_query, header_reader=read_remote_header, log=print
) -> tuple[dict, list[dict]]:
    """Resolve one case to archive products. Returns (case record, file entries)."""
    cal_rows = [
        r for r in tap(calibrated_query(case)) if r["target_name"] in case["science_targets"]
    ]
    if not cal_rows:
        raise ValidationError("no calibrated archive products for the science targets that night")
    unmatched = set(case["science_targets"]) - {r["target_name"] for r in cal_rows}
    if unmatched:
        raise ValidationError(
            f"no calibrated archive product for science targets {sorted(unmatched)}"
        )
    files: dict[str, dict] = {}
    facts: dict[str, dict] = {}
    pairs = []
    for row in cal_rows:
        log(f"  header {row['dp_id']} ({row['target_name']})")
        facts[row["dp_id"]] = parse_header_facts(header_reader(row["dp_id"]))
        _add_file(files, row, "calibrated")
        sci, cal = viscal_inputs(facts[row["dp_id"]])
        recipe = next(r for r in facts[row["dp_id"]]["recipes"] if r["id"] == "gravity_viscal")
        pairs.append(
            {
                "calibrated": row["dp_id"],
                "viscal_params": recipe["params"],
                "_sci": sci,
                "_cal": cal,
            }
        )
    stems = {s for p in pairs for s in p["_sci"] + p["_cal"]}
    # A product can match two batches' LIKE patterns (``_`` is a wildcard): keep one row each.
    uncal = list(
        {
            r["dp_id"]: r for batch in chunks(sorted(stems), 5) for r in tap(stems_query(batch))
        }.values()
    )
    for pair in pairs:
        pair["science"], pair["calibrators"] = [], []
        for stem in pair.pop("_sci"):
            row = _match_stem(uncal, stem)
            _add_file(files, row, "science")
            pair["science"].append(row["dp_id"])
        for stem in pair.pop("_cal"):
            row = _match_stem(uncal, stem)
            _add_file(files, row, "calibrator")
            pair["calibrators"].append(row["dp_id"])
    for dp_id, entry in files.items():
        if dp_id not in facts:
            log(f"  header {dp_id} ({entry['target_name']})")
            facts[dp_id] = parse_header_facts(header_reader(dp_id))
    for pair in pairs:
        pair["mode_mismatch"] = mode_mismatch(pair["science"], pair["calibrators"], facts)
    # Raw-frame release dates are the authoritative statement of when a product became public.
    raw_ids = sorted({r for f in facts.values() for r in raw_ids_of(f)})
    raw_rows = {r["dp_id"]: r for batch in chunks(raw_ids, 10) for r in tap(raw_query(batch))}
    problems = []
    for dp_id, entry in files.items():
        raws = raw_ids_of(facts[dp_id])
        missing = [r for r in raws if r not in raw_rows]
        if not raws or missing:
            problems.append(f"{dp_id}: raw frames not found in dbo.raw: {missing or 'none named'}")
            continue
        rel = max(parse_time(raw_rows[r]["release_date"]) for r in raws)
        entry["raw_frames"] = [{"id": r, "release_date": raw_rows[r]["release_date"]} for r in raws]
        entry["release_date"] = rel.strftime("%Y-%m-%dT%H:%M:%SZ")
        entry["public"] = rel <= now
        # ObsCore's own release date minus the raw-frame release date, in seconds (the raw
        # frames include sky frames taken a few minutes after the object frames).
        entry["obs_release_delta_s"] = round(
            (parse_time(entry["obs_release_date"]) - rel).total_seconds()
        )
        entry["headers"] = facts[dp_id]
    _propagate_release(pairs, files, now)
    problems += check_case_facts(case, files)
    if problems:
        raise ValidationError("; ".join(problems))
    record = {
        "programme": case["programme"],
        "night": str(case["night"]),
        "pairs": pairs,
        "calibrator_names": sorted(
            {
                " ".join(
                    str(files[c]["headers"]["diameter_cards"].get("ESO OBS TARG NAME")).split()
                )
                for p in pairs
                for c in p["calibrators"]
            }
        ),
    }
    if "calibrators" in case:
        declared = sorted(" ".join(n.split()) for n in case["calibrators"])
        if declared != record["calibrator_names"]:
            raise ValidationError(
                f"calibrators {declared} in the case differ from those ESO used: "
                f"{record['calibrator_names']}"
            )
    return record, sorted(files.values(), key=lambda e: e["id"])


def _propagate_release(pairs: list[dict], files: dict[str, dict], now: dt.datetime) -> None:
    """Date an ESO-calibrated product by every raw frame behind it.

    Its own header names only the science exposure's raw frames; the calibrators' frames were
    also used, so the product is public only when all of them are. ``release_date`` is the latest
    of the product's own and its inputs'.
    """
    for pair in pairs:
        entry = files[pair["calibrated"]]
        inputs = [files[i] for i in [*pair["science"], *pair["calibrators"]]]
        entry["release_date"] = max([entry["release_date"], *(e["release_date"] for e in inputs)])
        entry["public"] = parse_time(entry["release_date"]) <= now


def check_case_facts(case: dict, files: dict[str, dict]) -> list[str]:
    """Compare the case's declared mode with the headers of its ESO-calibrated products."""
    problems = []
    for dp_id, e in files.items():
        if e["role"] != "calibrated" or "headers" not in e:
            continue
        h = e["headers"]
        seen = {
            "field": h["field"],
            "polarisation": h["polarisation"],
            "resolution": h["resolution"],
            "array": array_of(h["telescope"]),
        }
        for key, got in seen.items():
            if str(got).lower() != str(case[key]).lower():
                problems.append(f"{dp_id}: {key} is {got!r} in the header, case says {case[key]!r}")
    return problems


def _carry_pins(new_files: list[dict], old: dict) -> None:
    """Keep sha256 and size already pinned for an identifier in the previous manifest."""
    pinned = {f["id"]: f for f in old.get("files", [])}
    for f in new_files:
        prev = pinned.get(f["id"])
        same = prev is not None and prev.get("headers") == f["headers"]
        f["sha256"] = prev.get("sha256") if same else None  # new facts: pin again after a fetch
        f["size"] = prev.get("size") if same else None


def _ids_of_record(record: dict) -> set[str]:
    return {i for p in record["pairs"] for i in [p["calibrated"], *p["science"], *p["calibrators"]]}


def cmd_resolve(args) -> int:
    cases = load_cases(args.cases)
    wanted = set(args.case or [])
    unknown = wanted - {c["id"] for c in cases}
    if unknown:
        raise ValidationError(f"unknown case ids: {sorted(unknown)}")
    old = (
        read_manifest(args.manifest) if Path(args.manifest).exists() else {"files": [], "cases": {}}
    )
    now = dt.datetime.now(dt.UTC).replace(microsecond=0)
    records, files = dict(old.get("cases", {})), {f["id"]: f for f in old.get("files", [])}
    failures = 0
    for case in cases:
        if (wanted and case["id"] not in wanted) or case["status"] == "dropped":
            continue
        print(f"{case['id']}: {case['programme']} night {case['night']}")
        try:
            record, entries = resolve_case(case, now, tap=lambda q: tap_query(q, args.tap_url))
        except (ValidationError, urllib.error.URLError) as e:
            print(f"  FAILED: {e}", file=sys.stderr)
            failures += 1
            continue
        _carry_pins(entries, old)
        records[case["id"]] = record
        for e in entries:
            files[e["id"]] = e
        nonpublic = [e["id"] for e in entries if not e["public"]]
        if nonpublic:
            print(f"  NOT PUBLIC yet: {nonpublic}", file=sys.stderr)
            failures += 1
    if failures:
        # A failed or embargoed case must not leave a manifest whose query date is newer than the
        # records it sits on. Fix the cause (or restrict --case) and run it again.
        print(
            f"not writing {args.manifest}: {failures} case(s) failed or not public", file=sys.stderr
        )
        return 1
    live = set().union(*(_ids_of_record(r) for r in records.values())) if records else set()
    manifest = {
        "schema": SCHEMA,
        "query_date": now.date().isoformat(),
        "query_time": now.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "tap_url": effective_tap_url(args.tap_url),
        "dataportal_url": DATAPORTAL_URL,
        "cases": dict(sorted(records.items())),
        "files": sorted((f for i, f in files.items() if i in live), key=lambda f: f["id"]),
    }
    write_manifest(manifest, args.manifest)
    print(f"wrote {args.manifest}: {len(manifest['cases'])} cases, {len(manifest['files'])} files")
    return 1 if failures else 0


# --------------------------------------------------------------------------- manifest


def read_manifest(path: Path = MANIFEST_PATH) -> dict:
    m = json.loads(Path(path).read_text())
    problems = manifest_problems(m)
    if problems:
        raise ValidationError(f"{path}: " + "; ".join(problems[:5]))
    return m


def write_manifest(manifest: dict, path: Path = MANIFEST_PATH) -> None:
    problems = manifest_problems(manifest)
    if problems:
        raise ValidationError("refusing to write an invalid manifest: " + "; ".join(problems[:5]))
    Path(path).write_text(json.dumps(manifest, indent=1) + "\n")


_SHA = re.compile(r"[0-9a-f]{64}")


def manifest_problems(m: dict) -> list[str]:
    """Structural problems in a manifest (empty when valid)."""
    if m.get("schema") != SCHEMA:
        return [f"schema must be {SCHEMA!r}"]
    p = [f"missing {key!r}" for key in ("query_date", "cases", "files") if key not in m]
    if p:
        return p
    try:
        dt.date.fromisoformat(m["query_date"])
    except ValueError:
        p.append("query_date is not an ISO date")
    if (
        "query_time" in m
    ):  # optional: the UTC instant `public` was judged at (a date alone is coarse)
        try:
            ok = parse_time(m["query_time"]).date().isoformat() == m["query_date"]
        except (ValueError, TypeError, AttributeError):
            ok = False
        if not ok:
            p.append("query_time must be a UTC timestamp on query_date")
    ids = set()
    for f in m["files"]:
        fid = f.get("id")
        if not fid or fid in ids:
            p.append(f"missing or duplicate file id {fid!r}")
            continue
        ids.add(fid)
        if f.get("role") not in ROLES:
            p.append(f"{fid}: bad role {f.get('role')!r}")
        p += [
            f"{fid}: missing {key!r}"
            for key in ("original_name", "release_date", "public", "headers", "sha256", "size")
            if key not in f
        ]
        sha, size = f.get("sha256"), f.get("size")
        if (sha is None) != (size is None):
            p.append(f"{fid}: sha256 and size must be both set or both null")
        if sha is not None and not _SHA.fullmatch(sha):
            p.append(f"{fid}: sha256 is not 64 lower-case hex digits")
        if size is not None and (not isinstance(size, int) or isinstance(size, bool) or size <= 0):
            p.append(f"{fid}: size must be a positive integer")
    by_id = {f["id"]: f for f in m["files"] if isinstance(f, dict) and "id" in f}
    for cid, c in m["cases"].items():
        for pair in c.get("pairs", []):
            p += _pair_problems(cid, pair, by_id)
    return p


def _pair_problems(cid: str, pair: dict, by_id: dict[str, dict]) -> list[str]:
    """Problems in one case pair: structure, roles, release status and the recorded mismatch."""
    where = f"case {cid}: pair {pair.get('calibrated')!r}"
    if not all(isinstance(pair.get(k), str if k == "calibrated" else list) for k in PAIR_KEYS):
        return [f"{where}: needs calibrated (str), science and calibrators (lists)"]
    if not pair["science"] or not pair["calibrators"]:
        return [f"{where}: needs science and calibrators"]
    expected = (
        [(pair["calibrated"], "calibrated")]
        + [(i, "science") for i in pair["science"]]
        + [(i, "calibrator") for i in pair["calibrators"]]
    )
    out = [f"{where}: {dp} is not in files" for dp, _ in expected if dp not in by_id]
    if out:
        return out
    for dp, role in expected:
        if by_id[dp].get("role") != role:
            out.append(f"{where}: {dp} is listed as {role} but its role is {by_id[dp].get('role')}")
    if by_id[pair["calibrated"]].get("public") and not all(
        by_id[i].get("public") for i, _ in expected
    ):
        out.append(f"{where}: public but an input is not")
    mm = pair.get("mode_mismatch")
    if not isinstance(mm, list) or not set(mm) <= set(MODE_KEYS):
        out.append(f"{where}: bad mode_mismatch {mm!r}")
    elif not out:
        try:
            facts = {i: by_id[i]["headers"] for i, _ in expected}
            if mm != mode_mismatch(pair["science"], pair["calibrators"], facts):
                out.append(f"{where}: mode_mismatch {mm} differs from the headers' setup")
        except KeyError as e:
            out.append(f"{where}: header facts lack {e}")
    return out


def select(manifest: dict, case_ids: list[str] | None) -> list[dict]:
    """The manifest's files for the given cases (all files when none are given)."""
    if not case_ids:
        return manifest["files"]
    unknown = set(case_ids) - set(manifest["cases"])
    if unknown:
        raise ValidationError(f"cases not in the manifest: {sorted(unknown)}")
    want = set().union(*(_ids_of_record(manifest["cases"][c]) for c in case_ids))
    return [f for f in manifest["files"] if f["id"] in want]


# --------------------------------------------------------------------------- fetch


def download(dp_id: str, dest: Path) -> tuple[str, int]:
    """Stream one archive file to ``dest`` (via a .part file); return (sha256, size)."""
    req = urllib.request.Request(
        f"{DATAPORTAL_URL}/{urllib.parse.quote(dp_id)}", headers={"User-Agent": USER_AGENT}
    )
    part = dest.with_suffix(dest.suffix + ".part")
    h, n = hashlib.sha256(), 0
    try:
        with (
            with_retries(lambda: urllib.request.urlopen(req, timeout=600)) as r,
            open(part, "wb") as out,
        ):
            total = int(r.headers.get("Content-Length") or 0)
            for chunk in iter(lambda: r.read(1 << 20), b""):
                out.write(chunk)
                h.update(chunk)
                n += len(chunk)
        if total and n != total:
            raise ValidationError(f"{dp_id}: short read ({n} of {total} bytes)")
        part.replace(dest)
    except BaseException:
        part.unlink(missing_ok=True)  # an interrupted stream leaves no half file behind
        raise
    return h.hexdigest(), n


def header_problem(f: dict, path: Path) -> str | None:
    """Why the file at ``path`` is not the product the manifest record ``f`` describes, or None.

    The header facts recomputed from the file must equal the manifest's; this is the test that
    ``check`` makes, and ``fetch`` makes it before it pins a file's sha256.
    """
    from astropy.io import fits

    try:
        facts = parse_header_facts(fits.getheader(path, 0))
    except Exception as e:  # not FITS at all, or truncated: an error page, a short stream
        return f"header unreadable ({e})"
    if facts != json.loads(json.dumps(f["headers"])):
        return "header facts differ from the manifest"
    return None


def _quarantine(path: Path) -> Path:
    """Move a refused file aside as ``*.fits.mismatch`` (replacing an earlier one)."""
    target = path.with_suffix(".fits.mismatch")
    path.replace(target)
    return target


def _pin(f: dict, path: Path, sha: str, size: int) -> bool:
    """Pin ``path``'s sha256 and size in record ``f`` if it is the right product.

    A file that is not (an HTML error page, a truncated stream, a different product) is refused
    and quarantined, and nothing is pinned. Returns whether the record changed.
    """
    problem = header_problem(f, path)
    if problem:
        print(f"  REFUSED {f['id']}: {problem}; kept as {_quarantine(path).name}", file=sys.stderr)
        return False
    f["sha256"], f["size"] = sha, size
    return True


def cmd_fetch(args) -> int:
    manifest = read_manifest(args.manifest)
    cache = cache_dir(args.cache)
    cache.mkdir(parents=True, exist_ok=True)
    changed, failures = False, 0
    try:
        for f in select(manifest, args.case):
            dest = cache / safe_name(f["id"])
            if not f["public"]:  # never pin, or download, what is still embargoed
                print(f"skip {f['id']}: not public", file=sys.stderr)
                failures += 1
                continue
            if dest.exists():
                sha, size = sha256_file(dest)
                if f["sha256"] is not None and (sha, size) == (f["sha256"], f["size"]):
                    problem = header_problem(f, dest)
                    if problem is None:
                        print(f"have {f['id']}")
                        continue
                    print(f"{f['id']}: cached file matches the pin but its {problem}")
                    _quarantine(dest)
                elif f["sha256"] is None:
                    if _pin(f, dest, sha, size):
                        print(f"have {f['id']}")
                        changed = True
                        continue
                    # refused and quarantined: fetch it afresh below, which decides the outcome
                else:
                    print(f"{f['id']}: cached file does not match the pinned sha256; refetching")
                    dest.unlink()
            print(f"fetch {f['id']} ({f['original_name']})")
            try:
                sha, size = download(f["id"], dest)
            except (OSError, http.client.HTTPException, ValidationError) as e:
                # URLError and TimeoutError are OSErrors; IncompleteRead is an HTTPException.
                print(f"  FAILED: {e}", file=sys.stderr)
                failures += 1
                continue
            if f["sha256"] is None:
                if _pin(f, dest, sha, size):
                    changed = True
                else:
                    failures += 1
            elif (sha, size) != (f["sha256"], f["size"]):
                print(
                    f"  MISMATCH: archive file differs from the pin for {f['id']}", file=sys.stderr
                )
                _quarantine(dest)
                failures += 1
            elif problem := header_problem(f, dest):  # the pinned bytes, but not this product
                print(
                    f"  REFUSED {f['id']}: {problem}; kept as {_quarantine(dest).name}",
                    file=sys.stderr,
                )
                failures += 1
    finally:
        if changed:  # also after an interrupt: files pinned so far keep their pins
            write_manifest(manifest, args.manifest)
            print(f"pinned new sha256 sums in {args.manifest}")
    return 1 if failures else 0


# --------------------------------------------------------------------------- check


def check_files(manifest: dict, cache: Path, case_ids=None, strict=False, log=print) -> int:
    """Verify cached files against the manifest. Offline. Returns a process exit code."""
    ok = missing = bad = unpinned = 0
    files = select(manifest, case_ids)
    for f in files:
        path = Path(cache) / safe_name(f["id"])
        if not path.exists():
            missing += 1
            continue
        if f["sha256"] is None:
            unpinned += 1
            log(f"UNPINNED {f['id']}: present but the manifest has no sha256")
            continue
        if sha256_file(path) != (f["sha256"], f["size"]):
            bad += 1
            log(f"BAD {f['id']}: sha256 or size differs from the manifest")
            continue
        problem = header_problem(f, path)
        if problem:
            bad += 1
            log(f"BAD {f['id']}: {problem}")
            continue
        ok += 1
    log(f"check: {ok} ok, {missing} missing, {unpinned} unpinned, {bad} bad, of {len(files)} files")
    if bad or (strict and (missing or unpinned)):
        return 1
    return 0


def cmd_check(args) -> int:
    return check_files(read_manifest(args.manifest), cache_dir(args.cache), args.case, args.strict)


# --------------------------------------------------------------------------- cli


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    commands = (
        ("resolve", cmd_resolve, "query the archive and write the manifest (network)"),
        ("fetch", cmd_fetch, "download the files the manifest lists (network)"),
        ("check", cmd_check, "verify cached files against the manifest (offline)"),
    )
    for name, fn, helptext in commands:
        p = sub.add_parser(name, help=helptext)
        p.set_defaults(func=fn)
        p.add_argument("--case", action="append", help="case id (repeatable; default: all)")
        p.add_argument("--manifest", type=Path, default=MANIFEST_PATH)
        if name == "resolve":
            p.add_argument("--cases", type=Path, default=CASES_PATH)
            p.add_argument("--tap-url", help=f"TAP service (default ${TAP_ENV} or {TAP_URL})")
        else:
            p.add_argument(
                "--cache", help=f"cache directory (default ${CACHE_ENV} or {DEFAULT_CACHE})"
            )
        if name == "check":
            p.add_argument(
                "--strict", action="store_true", help="fail on missing or unpinned files"
            )
    return ap


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except ValidationError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
