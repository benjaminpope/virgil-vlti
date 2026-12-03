"""Offline tests for validation/fetch.py, the case list and the manifest.

Nothing here touches the network: the archive is replaced by small fakes, and the checks of
the committed manifest only read ``validation/manifest.json``.
"""

from __future__ import annotations

import copy
import datetime as dt
import importlib.util
import json
import re
from pathlib import Path

import pytest
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
VALIDATION = ROOT / "validation"

_spec = importlib.util.spec_from_file_location("validation_fetch", VALIDATION / "fetch.py")
vf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(vf)


# ----------------------------------------------------------------------- synthetic headers


def make_header(
    *,
    dual=False,
    pola="COMBINED",
    res="LOW",
    telescope="ESO-VLTI-A1234",
    viscal_cals=("GR_SCVS_100_2020-01-01T01:00:00.000_A1234",),
    sci_stem="GR_SSVS_90_2020-01-01T00:30:00.000_A1234",
    raw="GRAVI.2020-01-01T00:30:00.000.fits",
) -> fits.Header:
    h = fits.Header()
    h["OBJECT"] = "SYNTH"
    h["TELESCOP"] = telescope
    h["INSMODE"] = "DUAL,LOW,COMBINED,COMBINED" if dual else "SINGLE,LOW,COMBINED,COMBINED"
    h["PROG_ID"] = "000.A-0000(A)"
    h["DATE-OBS"] = "2020-01-01T00:30:00"
    h["MJD-OBS"] = 58849.02
    h["SPEC_RES"] = 28.6
    h["PROCSOFT"] = "GRAVITY pipeline 9.9.9"
    h["PROV1"] = sci_stem + "_SINGLE_LO_COMB.fits"
    for i in range(1, 5):
        h[f"HIERARCH ESO ISS CONF STATION{i}"] = ["A0", "B2", "D0", "C1"][i - 1]
    h["HIERARCH ESO INS SPEC RES"] = res
    h["HIERARCH ESO INS POLA MODE"] = pola
    h["HIERARCH ESO PRO CATG"] = "DUAL_SCI_VIS_CALIBRATED" if dual else "SINGLE_SCI_VIS_CALIBRATED"
    h["HIERARCH ESO OBS TARG NAME"] = "SYNTH"
    h["HIERARCH ESO QC TF CAL_SC DIAM"] = 0.5
    h["HIERARCH ESO QC TF CAL_SC DIAM SOURCE"] = "CAT"
    h["HIERARCH ESO PRO REC1 ID"] = "gravity_vis"
    h["HIERARCH ESO PRO REC1 PIPE ID"] = "gravity/9.9.9"
    h["HIERARCH ESO PRO REC1 RAW1 NAME"] = raw
    h["HIERARCH ESO PRO REC1 RAW1 CATG"] = "SINGLE_SCI_RAW"
    h["HIERARCH ESO PRO REC1 CAL1 NAME"] = "GR_PDRK_x.fits"
    h["HIERARCH ESO PRO REC1 CAL1 CATG"] = "DARK"
    h["HIERARCH ESO PRO REC2 ID"] = "gravity_viscal"
    h["HIERARCH ESO PRO REC2 PIPE ID"] = "gravity/9.9.9"
    h["HIERARCH ESO PRO REC2 RAW1 NAME"] = sci_stem
    h["HIERARCH ESO PRO REC2 RAW1 CATG"] = "SINGLE_SCI_VIS"
    for j, stem in enumerate(viscal_cals, 1):
        h[f"HIERARCH ESO PRO REC2 CAL{j} NAME"] = stem
        h[f"HIERARCH ESO PRO REC2 CAL{j} CATG"] = "SINGLE_CAL_VIS"
    for k, (name, value) in enumerate([("force-calib", "true"), ("maxdeg-tfvis-sc", "5")], 1):
        h[f"HIERARCH ESO PRO REC2 PARAM{k} NAME"] = name
        h[f"HIERARCH ESO PRO REC2 PARAM{k} VALUE"] = value
    return h


def header_bytes(h: fits.Header) -> bytes:
    return h.tostring(sep="", endcard=True, padding=True).encode("ascii")


# ----------------------------------------------------------------------- header parsing


def test_user_agent_is_a_plain_client_name():
    """Requests to the archive carry a client name and version only: no URL or account."""
    assert re.fullmatch(r"[a-z-]+/\d+", vf.USER_AGENT)
    assert "github" not in vf.USER_AGENT.lower()


def test_parse_header_facts_synthetic():
    f = vf.parse_header_facts(make_header())
    assert f["pipeline_id"] == "gravity/9.9.9"
    assert f["resolution"] == "LOW" and f["polarisation"] == "combined" and f["field"] == "single"
    assert f["stations"] == ["A0", "B2", "D0", "C1"]
    assert vf.array_of(f["telescope"]) == "AT"
    viscal = next(r for r in f["recipes"] if r["id"] == "gravity_viscal")
    assert viscal["params"] == {"force-calib": "true", "maxdeg-tfvis-sc": "5"}
    assert f["viscal_recipe_index"] == viscal["index"] == 2
    sci, cal = vf.viscal_inputs(f)
    assert sci == ["GR_SSVS_90_2020-01-01T00:30:00.000_A1234"]
    assert cal == ["GR_SCVS_100_2020-01-01T01:00:00.000_A1234"]
    assert vf.raw_ids_of(f) == ["GRAVI.2020-01-01T00:30:00.000"]
    assert f["diameter_cards"]["ESO QC TF CAL_SC DIAM"] == 0.5
    json.dumps(f)  # JSON-serialisable


def test_parse_header_facts_dual_ut_split():
    f = vf.parse_header_facts(make_header(dual=True, pola="SPLIT", telescope="ESO-VLTI-U1234"))
    assert f["field"] == "dual" and f["polarisation"] == "split"
    assert vf.array_of(f["telescope"]) == "UT"


def test_viscal_inputs_requires_the_recipe():
    h = make_header()
    h["HIERARCH ESO PRO REC2 ID"] = "gravity_vis"
    with pytest.raises(vf.ValidationError):
        vf.viscal_inputs(vf.parse_header_facts(h))


def test_header_end_detection_and_parsing():
    h = make_header()
    data = header_bytes(h) + b"\0" * 5000
    end = vf.find_header_end(data)
    assert end is not None and end <= len(header_bytes(h))
    assert data[end - 80 : end].startswith(b"END")
    parsed = vf.parse_header_bytes(data)
    assert parsed["OBJECT"] == "SYNTH"
    assert vf.parse_header_facts(parsed) == vf.parse_header_facts(h)
    assert vf.find_header_end(data[:200]) is None
    with pytest.raises(vf.ValidationError):
        vf.parse_header_bytes(data[:200])


# ----------------------------------------------------------------------- cases


def test_cases_yaml_loads_and_is_consistent():
    cases = vf.load_cases()
    assert len(cases) == 10
    assert {c["status"] for c in cases} <= set(vf.STATUSES)
    assert {c["field"] for c in cases} == {"single", "dual"}
    assert {c["polarisation"] for c in cases} == {"combined", "split"}
    assert {c["resolution"] for c in cases} == {"LOW", "MEDIUM", "HIGH"}
    assert {c["array"] for c in cases} == {"AT", "UT"}
    assert sum(c["binary"] for c in cases) == 4


def test_case_problems_reports_each_defect():
    good = vf.load_cases()[0]
    assert vf.case_problems(good) == []
    bad = dict(good, field="triple", night="19-01-2019", science_targets=[])
    problems = " ".join(vf.case_problems(bad))
    assert "field" in problems and "night" in problems and "science_targets" in problems
    assert vf.case_problems({"id": "x"})


def test_queries_are_quoted_and_windowed():
    case = {"programme": "0104.C-0803(A)", "night": dt.date(2020, 3, 20)}
    q = vf.calibrated_query(case)
    assert "proposal_id='0104.C-0803(A)'" in q and "dataproduct_subtype='calibrated'" in q
    lo = (dt.date(2020, 3, 20) - dt.date(1858, 11, 17)).days + 0.5
    assert f"t_min > {lo}" in q
    assert vf.sql_quote("a'b") == "'a''b'"
    assert "LIKE 'ivo://eso.org/origfile?STEM%'" in vf.stems_query(["STEM"])
    assert "IN ('A', 'B')" in vf.raw_query(["B", "A"])


def test_safe_name_has_no_colons():
    assert vf.safe_name("ADP.2026-10-28T10:23:21.955") == "ADP.2026-10-28T10_23_21.955.fits"


# ----------------------------------------------------------------------- resolve (fake archive)

_COLS = [
    "dp_id",
    "dataproduct_subtype",
    "target_name",
    "t_min",
    "obs_release_date",
    "access_estsize",
    "obs_creator_did",
    "facility_name",
    "em_res_power",
    "obstech",
    "proposal_id",
]


NOW = dt.datetime(2026, 12, 3, 12, 0, tzinfo=dt.UTC)


def _row(dp_id, subtype, target, stem, release="2021-01-01T00:00:00Z"):
    did = vf.ORIGFILE_PREFIX + stem + "_SINGLE_LO_COMB.fits"
    vals = [dp_id, subtype, target, "58849.1", release, "100", did, "ESO-VLTI-A1234", "28.6",
            "INTERFEROMETRY,DIRECT", "000.A-0000(A)"]  # fmt: skip
    return dict(zip(_COLS, vals, strict=True))


SCI = "GR_SSVS_90_2020-01-01T00:30:00.000_A1234"
CAL1 = "GR_SCVS_100_2020-01-01T01:00:00.000_A1234"
CAL2 = "GR_SCVS_101_2020-01-01T01:30:00.000_A1234"


class FakeArchive:
    """Stands in for TAP and the data portal for one synthetic night."""

    def __init__(self, release="2021-01-01T00:00:00Z"):
        self.release = release
        self.queries = []
        raw_sci, raw_c1, raw_c2 = (
            "GRAVI.2020-01-01T00:30:00.000.fits",
            "GRAVI.2020-01-01T01:00:00.000.fits",
            "GRAVI.2020-01-01T01:30:00.000.fits",
        )
        self.headers = {
            "ADP.CAL": make_header(viscal_cals=(CAL1, CAL2), sci_stem=SCI, raw=raw_sci),
            "ADP.SCI": make_header(sci_stem=SCI, raw=raw_sci),
            "ADP.C1": make_header(sci_stem=CAL1, raw=raw_c1),
            "ADP.C2": make_header(sci_stem=CAL2, raw=raw_c2),
        }
        self.headers["ADP.C1"]["ESO OBS TARG NAME"] = "CALONE"
        self.headers["ADP.C2"]["ESO OBS TARG NAME"] = "CALTWO"

    def tap(self, adql):
        self.queries.append(adql)
        if "FROM ivoa.ObsCore" in adql and "'calibrated'" in adql:
            return [
                _row("ADP.CAL", "calibrated", "SYNTH", "GR_SVCS_90_2020-01-01T00:30:00.000_A1234"),
                _row("ADP.OTHER", "calibrated", "NOT_WANTED", "GR_SVCS_91_x"),
            ]
        if "FROM ivoa.ObsCore" in adql:
            return [
                _row("ADP.SCI", "uncalibrated", "SYNTH", SCI),
                _row("ADP.C1", "uncalibrated", "STD,SINGLE", CAL1),
                _row("ADP.C2", "uncalibrated", "STD,SINGLE", CAL2),
            ]
        if "FROM dbo.raw" in adql:
            return [
                {"dp_id": "GRAVI.2020-01-01T00:30:00.000", "release_date": self.release,
                 "prog_id": "x"},
                {"dp_id": "GRAVI.2020-01-01T01:00:00.000", "release_date": "2020-01-01T01:00:00Z",
                 "prog_id": "x"},
                {"dp_id": "GRAVI.2020-01-01T01:30:00.000", "release_date": "2020-01-01T01:30:00Z",
                 "prog_id": "x"},
            ]  # fmt: skip
        raise AssertionError(adql)

    def header(self, dp_id):
        return self.headers[dp_id]


CASE = {
    "id": "synth", "programme": "000.A-0000(A)", "night": "2019-12-31",
    "science_targets": ["SYNTH"], "field": "single", "polarisation": "combined",
    "resolution": "LOW", "array": "AT", "status": "unverified",
}  # fmt: skip


def test_resolve_case_with_fake_archive():
    fake = FakeArchive()
    record, files = vf.resolve_case(
        CASE, NOW, tap=fake.tap, header_reader=fake.header, log=lambda *_: None
    )
    assert [f["id"] for f in files] == ["ADP.C1", "ADP.C2", "ADP.CAL", "ADP.SCI"]
    roles = {f["id"]: f["role"] for f in files}
    assert roles == {"ADP.CAL": "calibrated", "ADP.SCI": "science", "ADP.C1": "calibrator",
                     "ADP.C2": "calibrator"}  # fmt: skip
    (pair,) = record["pairs"]
    assert pair["calibrated"] == "ADP.CAL" and pair["science"] == ["ADP.SCI"]
    assert pair["calibrators"] == ["ADP.C1", "ADP.C2"]
    assert pair["viscal_params"] == {"force-calib": "true", "maxdeg-tfvis-sc": "5"}
    assert record["calibrator_names"] == ["CALONE", "CALTWO"]
    assert all(f["public"] for f in files)
    assert files[3]["release_date"] == "2021-01-01T00:00:00Z"
    assert files[3]["obs_release_delta_s"] == 0
    assert files[3]["headers"]["pipeline_id"] == "gravity/9.9.9"


def test_resolve_case_flags_embargoed_products_as_not_public():
    fake = FakeArchive(release="2030-01-01T00:00:00Z")
    _, files = vf.resolve_case(
        CASE, NOW, tap=fake.tap, header_reader=fake.header, log=lambda *_: None
    )
    assert {f["id"]: f["public"] for f in files}["ADP.SCI"] is False
    assert {f["id"]: f["public"] for f in files}["ADP.C1"] is True


def test_resolve_case_stops_when_header_disagrees_with_case():
    fake = FakeArchive()
    with pytest.raises(vf.ValidationError, match="resolution"):
        vf.resolve_case(
            dict(CASE, resolution="HIGH"), NOW, tap=fake.tap,
            header_reader=fake.header, log=lambda *_: None,
        )  # fmt: skip


def test_resolve_case_needs_exactly_one_match_per_input():
    fake = FakeArchive()
    orig = fake.tap

    def two_matches(adql):
        rows = orig(adql)
        if "FROM ivoa.ObsCore" in adql and "'calibrated'" not in adql:
            rows.append(_row("ADP.SCI2", "uncalibrated", "SYNTH", SCI))
        return rows

    with pytest.raises(vf.ValidationError, match="2 uncalibrated"):
        vf.resolve_case(
            CASE, NOW, tap=two_matches, header_reader=fake.header,
            log=lambda *_: None,
        )  # fmt: skip


# ----------------------------------------------------------------------- manifest schema


def fake_manifest(cache: Path | None = None) -> dict:
    """A resolved synthetic manifest; with ``cache`` also writes pinned FITS files into it."""
    fake = FakeArchive()
    record, files = vf.resolve_case(
        CASE, NOW, tap=fake.tap, header_reader=fake.header, log=lambda *_: None
    )
    for f in files:
        f["sha256"], f["size"] = None, None
    if cache is not None:
        cache.mkdir(parents=True, exist_ok=True)
        for f in files:
            path = cache / vf.safe_name(f["id"])
            fits.HDUList([fits.PrimaryHDU(header=fake.header(f["id"]))]).writeto(path)
            f["sha256"], f["size"] = vf.sha256_file(path)
    return {"schema": vf.SCHEMA, "query_date": "2026-12-03", "cases": {"synth": record},
            "files": files}  # fmt: skip


def test_mode_mismatch_names_the_keys_that_differ():
    base = dict.fromkeys(vf.MODE_KEYS, 1)
    sci = {**base, "field": "dual", "polarisation": "combined", "resolution": "LOW"}
    single = {**sci, "field": "single"}
    other = {**sci, "polarisation": "split", "resolution": "MEDIUM", "sc_dit_s": 3.0}
    facts = {"s": sci, "a": dict(sci), "b": single, "c": other}
    assert vf.mode_mismatch(["s"], ["a"], facts) == []
    assert vf.mode_mismatch(["s"], ["a", "b"], facts) == ["field"]
    assert vf.mode_mismatch(["s"], ["c"], facts) == ["polarisation", "resolution", "sc_dit_s"]


def test_resolve_records_mode_mismatch_per_pair():
    fake = FakeArchive()
    fake.headers["ADP.C2"] = make_header(sci_stem=CAL2, raw="GRAVI.2020-01-01T01:30:00.000.fits",
                                         dual=True)  # fmt: skip
    fake.headers["ADP.C2"]["ESO OBS TARG NAME"] = "CALTWO"
    record, _ = vf.resolve_case(
        CASE, NOW, tap=fake.tap, header_reader=fake.header, log=lambda *_: None
    )
    assert [p["mode_mismatch"] for p in record["pairs"]] == [["field"]]


def test_manifest_rejects_a_bad_mode_mismatch():
    m = fake_manifest()
    m["cases"]["synth"]["pairs"][0]["mode_mismatch"] = ["colour"]
    assert "mode_mismatch" in " ".join(vf.manifest_problems(m))


def test_committed_manifest_flags_the_forced_dual_field_case():
    m = _committed()
    field = {
        cid for cid, c in m["cases"].items() for p in c["pairs"] if "field" in p["mode_mismatch"]
    }
    assert field == {"c07-twa-5a"}
    files = {f["id"]: f for f in m["files"]}
    for pair in m["cases"]["c07-twa-5a"]["pairs"]:
        assert "field" in pair["mode_mismatch"]
        assert {files[c]["headers"]["field"] for c in pair["calibrators"]} == {"single", "dual"}


def test_fake_manifest_is_valid():
    assert vf.manifest_problems(fake_manifest()) == []


@pytest.mark.parametrize(
    "mutate, fragment",
    [
        (lambda m: m.update(schema="other/1"), "schema"),
        (lambda m: m.pop("files"), "missing 'files'"),
        (lambda m: m.update(query_date="yesterday"), "query_date"),
        (lambda m: m["files"][0].update(role="oracle"), "bad role"),
        (lambda m: m["files"][0].pop("headers"), "missing 'headers'"),
        (lambda m: m["files"][0].update(sha256="abc", size=5), "64 lower-case hex"),
        (lambda m: m["files"][0].update(sha256="0" * 64, size=None), "both set or both null"),
        (lambda m: m["files"][0].update(sha256="0" * 64, size=-1), "positive integer"),
        (lambda m: m["files"].append(copy.deepcopy(m["files"][0])), "duplicate"),
        (lambda m: m["files"].pop(), "is not in files"),
    ],
)
def test_manifest_problems_detects_defects(mutate, fragment):
    m = fake_manifest()
    mutate(m)
    assert fragment in " ".join(vf.manifest_problems(m))


def test_write_manifest_refuses_invalid(tmp_path):
    m = fake_manifest()
    m["schema"] = "bad"
    with pytest.raises(vf.ValidationError):
        vf.write_manifest(m, tmp_path / "m.json")
    assert not (tmp_path / "m.json").exists()


def test_manifest_round_trip(tmp_path):
    m = fake_manifest()
    vf.write_manifest(m, tmp_path / "m.json")
    assert vf.read_manifest(tmp_path / "m.json") == json.loads(json.dumps(m))


# ----------------------------------------------------------------------- check (fake cache)


def test_check_with_empty_cache_passes_unless_strict(tmp_path):
    m = fake_manifest()
    logs = []
    assert vf.check_files(m, tmp_path / "nothing", log=logs.append) == 0
    assert "4 missing" in logs[-1]
    assert vf.check_files(m, tmp_path / "nothing", strict=True, log=lambda *_: None) == 1


def test_check_verifies_a_populated_cache(tmp_path):
    m = fake_manifest(tmp_path / "cache")
    logs = []
    assert vf.check_files(m, tmp_path / "cache", strict=True, log=logs.append) == 0
    assert "4 ok, 0 missing" in logs[-1]


def test_check_reports_missing_file_without_failing(tmp_path):
    m = fake_manifest(tmp_path / "cache")
    (tmp_path / "cache" / vf.safe_name("ADP.C1")).unlink()
    logs = []
    assert vf.check_files(m, tmp_path / "cache", log=logs.append) == 0
    assert "3 ok, 1 missing" in logs[-1]
    assert vf.check_files(m, tmp_path / "cache", strict=True, log=lambda *_: None) == 1


def test_check_fails_on_corrupt_file(tmp_path):
    m = fake_manifest(tmp_path / "cache")
    with open(tmp_path / "cache" / vf.safe_name("ADP.SCI"), "ab") as f:
        f.write(b"x")
    logs = []
    assert vf.check_files(m, tmp_path / "cache", log=logs.append) == 1
    assert any("BAD ADP.SCI" in line for line in logs)


def test_check_fails_when_header_facts_differ(tmp_path):
    m = fake_manifest(tmp_path / "cache")
    next(f for f in m["files"] if f["id"] == "ADP.CAL")["headers"]["pipeline_id"] = "gravity/0.0.0"
    logs = []
    assert vf.check_files(m, tmp_path / "cache", log=logs.append) == 1
    assert any("header facts differ" in line for line in logs)


def test_check_reports_unpinned_files(tmp_path):
    m = fake_manifest(tmp_path / "cache")
    next(f for f in m["files"] if f["id"] == "ADP.SCI").update(sha256=None, size=None)
    assert vf.check_files(m, tmp_path / "cache", log=lambda *_: None) == 0
    assert vf.check_files(m, tmp_path / "cache", strict=True, log=lambda *_: None) == 1


def test_check_case_selection(tmp_path):
    m = fake_manifest(tmp_path / "cache")
    assert vf.check_files(m, tmp_path / "cache", ["synth"], strict=True, log=lambda *_: None) == 0
    with pytest.raises(vf.ValidationError):
        vf.check_files(m, tmp_path / "cache", ["nope"], log=lambda *_: None)


def test_cli_check_uses_environment_cache(tmp_path, monkeypatch, capsys):
    m = fake_manifest(tmp_path / "cache")
    vf.write_manifest(m, tmp_path / "m.json")
    monkeypatch.setenv(vf.CACHE_ENV, str(tmp_path / "cache"))
    assert vf.main(["check", "--manifest", str(tmp_path / "m.json"), "--strict"]) == 0
    assert "4 ok" in capsys.readouterr().out
    assert vf.main(["check", "--manifest", str(tmp_path / "m.json"), "--cache",
                    str(tmp_path / "empty")]) == 0  # fmt: skip
    assert vf.main(["check", "--manifest", str(tmp_path / "m.json"), "--cache",
                    str(tmp_path / "empty"), "--strict"]) == 1  # fmt: skip


def test_cache_dir_default_and_override(monkeypatch):
    monkeypatch.delenv(vf.CACHE_ENV, raising=False)
    assert vf.cache_dir() == Path("~/.cache/virgil-vlti-validation").expanduser()
    monkeypatch.setenv(vf.CACHE_ENV, "/somewhere")
    assert vf.cache_dir() == Path("/somewhere")
    assert vf.cache_dir("/flag") == Path("/flag")


# ----------------------------------------------------------------------- fetch (fake download)


def _fits_download(payload=None):
    """A fake ``download`` that writes a valid FITS file with the synthetic product's header."""
    archive, payload = FakeArchive(), {} if payload is None else payload

    def fake_download(dp_id, dest):
        if dp_id in payload:
            dest.write_bytes(payload[dp_id])
        else:
            fits.HDUList([fits.PrimaryHDU(header=archive.headers[dp_id])]).writeto(dest)
        return vf.sha256_file(dest)

    return fake_download


def _fetch(tmp_path, *extra):
    return vf.main(
        [
            "fetch",
            "--manifest",
            str(tmp_path / "m.json"),
            "--cache",
            str(tmp_path / "cache"),
            *extra,
        ]
    )


def test_fetch_pins_new_files_and_refuses_changed_ones(tmp_path, monkeypatch):
    vf.write_manifest(fake_manifest(), tmp_path / "m.json")
    payload = {}
    monkeypatch.setattr(vf, "download", _fits_download(payload))
    cache = tmp_path / "cache"
    assert _fetch(tmp_path) == 0
    pinned = vf.read_manifest(tmp_path / "m.json")
    assert all(f["sha256"] and f["size"] for f in pinned["files"])
    assert vf.main(["check", "--strict", "--manifest", str(tmp_path / "m.json"),
                    "--cache", str(cache)]) == 0  # fmt: skip
    # A second fetch finds the cached files and changes nothing.
    assert _fetch(tmp_path) == 0
    # A different archive file for a pinned identifier is refused.
    (cache / vf.safe_name("ADP.C1")).unlink()
    payload["ADP.C1"] = b"changed upstream"
    assert _fetch(tmp_path) == 1
    assert (cache / (vf.safe_name("ADP.C1") + ".mismatch")).exists()
    assert not (cache / vf.safe_name("ADP.C1")).exists()
    assert vf.read_manifest(tmp_path / "m.json")["files"] == pinned["files"]


def test_fetch_does_not_pin_a_download_that_is_not_the_product(tmp_path, monkeypatch):
    """An error page served with status 200 must not become the reference checksum."""
    vf.write_manifest(fake_manifest(), tmp_path / "m.json")
    monkeypatch.setattr(vf, "download", _fits_download({"ADP.C1": b"<html>try again</html>"}))
    assert _fetch(tmp_path) == 1
    files = {f["id"]: f for f in vf.read_manifest(tmp_path / "m.json")["files"]}
    assert files["ADP.C1"]["sha256"] is None and files["ADP.C1"]["size"] is None
    assert all(f["sha256"] for i, f in files.items() if i != "ADP.C1")
    assert (tmp_path / "cache" / (vf.safe_name("ADP.C1") + ".mismatch")).exists()
    # The next run fetches it afresh and pins the right file.
    monkeypatch.setattr(vf, "download", _fits_download())
    assert _fetch(tmp_path) == 0
    assert vf.read_manifest(tmp_path / "m.json")["files"][0]["sha256"]


def test_fetch_does_not_pin_a_cached_file_that_is_not_the_product(tmp_path, monkeypatch):
    vf.write_manifest(fake_manifest(), tmp_path / "m.json")
    cache = tmp_path / "cache"
    cache.mkdir()
    (cache / vf.safe_name("ADP.C2")).write_bytes(b"truncated")
    monkeypatch.setattr(vf, "download", _fits_download())
    assert _fetch(tmp_path) == 0  # the bad cached file was set aside and fetched afresh
    assert (cache / (vf.safe_name("ADP.C2") + ".mismatch")).read_bytes() == b"truncated"
    assert vf.main(["check", "--strict", "--manifest", str(tmp_path / "m.json"),
                    "--cache", str(cache)]) == 0  # fmt: skip


def test_fetch_survives_a_broken_stream_and_keeps_earlier_pins(tmp_path, monkeypatch):
    import http.client

    vf.write_manifest(fake_manifest(), tmp_path / "m.json")
    good = _fits_download()

    def flaky(dp_id, dest):
        if dp_id == "ADP.SCI":
            raise http.client.IncompleteRead(b"partial")
        return good(dp_id, dest)

    monkeypatch.setattr(vf, "download", flaky)
    assert _fetch(tmp_path) == 1
    files = {f["id"]: f for f in vf.read_manifest(tmp_path / "m.json")["files"]}
    assert files["ADP.SCI"]["sha256"] is None
    assert all(f["sha256"] for i, f in files.items() if i != "ADP.SCI")


def test_fetch_skips_embargoed_files(tmp_path, monkeypatch):
    m = fake_manifest()
    for f in m["files"]:
        f["public"] = f["id"] not in (
            "ADP.C1",
            "ADP.CAL",
        )  # a calibrated product follows its inputs
    vf.write_manifest(m, tmp_path / "m.json")
    monkeypatch.setattr(vf, "download", _fits_download())
    assert _fetch(tmp_path) == 1
    cache = tmp_path / "cache"
    assert not (cache / vf.safe_name("ADP.C1")).exists()
    assert not (cache / vf.safe_name("ADP.CAL")).exists()
    assert (cache / vf.safe_name("ADP.SCI")).exists()


def test_fetch_cache_hit_needs_size_and_header_as_check_does(tmp_path, monkeypatch):
    vf.write_manifest(fake_manifest(), tmp_path / "m.json")
    monkeypatch.setattr(vf, "download", _fits_download())
    assert _fetch(tmp_path) == 0
    # The cached file is the pinned bytes, but the manifest's header facts say otherwise.
    m = vf.read_manifest(tmp_path / "m.json")
    next(f for f in m["files"] if f["id"] == "ADP.SCI")["headers"]["object"] = "OTHER"
    vf.write_manifest(m, tmp_path / "m.json")
    cache = tmp_path / "cache"
    assert vf.main(["check", "--manifest", str(tmp_path / "m.json"), "--cache", str(cache)]) == 1
    assert (
        _fetch(tmp_path) == 1
    )  # fetch no longer says "have": it sets the file aside and refetches
    assert (cache / (vf.safe_name("ADP.SCI") + ".mismatch")).exists()


def test_field_of_does_not_assume_single():
    h = fits.Header()
    assert vf.field_of(h) is None
    assert vf.parse_header_facts(h)["field"] is None
    h["INSMODE"] = "DUAL,LOW,COMBINED,COMBINED"
    assert vf.field_of(h) == "dual"
    h2 = fits.Header()
    h2["HIERARCH ESO PRO CATG"] = "SINGLE_SCI_VIS_CALIBRATED"
    assert vf.field_of(h2) == "single"
    h3 = fits.Header()
    h3["HIERARCH ESO QC FIELD MODE"] = "DUAL"
    assert vf.field_of(h3) == "dual"


def test_header_facts_record_the_calibrator_matching_setup():
    h = make_header()
    h["HIERARCH ESO FT POLA MODE"] = "COMBINED"
    h["HIERARCH ESO DET2 SEQ1 DIT"] = 0.3
    h["HIERARCH ESO DET3 SEQ1 DIT"] = 0.003
    facts = vf.parse_header_facts(h)
    assert (facts["ft_polarisation"], facts["sc_dit_s"], facts["ft_dit_s"]) == (
        "COMBINED",
        0.3,
        0.003,
    )


def test_a_science_target_with_no_calibrated_product_is_refused():
    case = {**CASE, "science_targets": ["SYNTH", "TYPO"]}
    fake = FakeArchive()
    with pytest.raises(vf.ValidationError, match="TYPO"):
        vf.resolve_case(case, NOW, tap=fake.tap, header_reader=fake.header,
                        log=lambda *_: None)  # fmt: skip


def test_declared_calibrators_must_match_those_eso_used():
    fake = FakeArchive()
    args = {"tap": fake.tap, "header_reader": fake.header, "log": lambda *_: None}
    record, _ = vf.resolve_case({**CASE, "calibrators": ["CALTWO", "CALONE"]}, NOW, **args)
    assert record["calibrator_names"] == ["CALONE", "CALTWO"]
    with pytest.raises(vf.ValidationError, match="calibrators"):
        vf.resolve_case({**CASE, "calibrators": ["CALONE"]}, NOW, **args)


def test_case_problems_check_calibrators_and_binary():
    ok = {**CASE, "calibrators": ["A"], "binary": True}
    assert vf.case_problems(ok) == []
    assert any("calibrators" in p for p in vf.case_problems({**ok, "calibrators": []}))
    assert any("calibrators" in p for p in vf.case_problems({**ok, "calibrators": "A"}))
    assert any("binary" in p for p in vf.case_problems({**ok, "binary": "yes"}))


def test_stem_match_needs_a_boundary_and_roles_must_not_collide():
    row = _row("ADP.X", "uncalibrated", "T", "GR_SCVS_1_2020-01-01T01:00:00.000_A1234")
    assert vf._match_stem([row], "GR_SCVS_1_2020-01-01T01:00:00.000_A1234")["dp_id"] == "ADP.X"
    longer = _row("ADP.Y", "uncalibrated", "T", "GR_SCVS_1_2020-01-01T01:00:00.0001_A1234")
    with pytest.raises(vf.ValidationError):
        vf._match_stem([longer], "GR_SCVS_1_2020-01-01T01:00:00.000")  # prefix, not a stem
    files = {}
    vf._add_file(files, row, "science")
    vf._add_file(files, row, "science")  # the same role again is fine
    with pytest.raises(vf.ValidationError, match="both"):
        vf._add_file(files, row, "calibrator")


def test_calibrated_product_is_dated_by_its_calibrators_too():
    fake = FakeArchive()
    late = "2030-01-01T00:00:00Z"
    original = fake.tap

    def tap(adql):
        rows = original(adql)
        if "FROM dbo.raw" in adql:
            for r in rows:
                if r["dp_id"] == "GRAVI.2020-01-01T01:30:00.000":  # raw frame of calibrator 2
                    r["release_date"] = late
        return rows

    record, files = vf.resolve_case(CASE, NOW, tap=tap, header_reader=fake.header,
                                    log=lambda *_: None)  # fmt: skip
    by_id = {f["id"]: f for f in files}
    assert by_id["ADP.C2"]["public"] is False
    assert by_id["ADP.CAL"]["public"] is False  # it used that calibrator
    assert by_id["ADP.CAL"]["release_date"] == late
    assert by_id["ADP.SCI"]["public"] is True


def test_a_release_later_the_same_day_is_not_public_yet():
    """``public`` compares instants, so a release hours after the query is still embargoed."""
    release = "2026-12-03T18:00:00Z"
    args = {"header_reader": FakeArchive().header, "log": lambda *_: None}
    for now, public in ((NOW, False), (dt.datetime(2026, 12, 3, 18, 0, tzinfo=dt.UTC), True)):
        fake = FakeArchive(release=release)
        _, files = vf.resolve_case(CASE, now, tap=fake.tap, **args)
        flags = {f["id"]: f["public"] for f in files}
        assert flags == {"ADP.SCI": public, "ADP.CAL": public, "ADP.C1": True, "ADP.C2": True}, now


def test_query_time_is_optional_and_checked():
    m = fake_manifest()
    assert vf.manifest_problems(m) == []
    m["query_time"] = "2026-12-03T12:00:00Z"
    assert vf.manifest_problems(m) == []
    for bad in ("2026-12-04T12:00:00Z", "noon", 5):
        m["query_time"] = bad
        assert "query_time" in " ".join(vf.manifest_problems(m))


def test_night_window_is_the_package_convention():
    from virgil_vlti import products

    assert vf.NIGHT_START == products.NIGHT_BOUNDARY_UT_HOURS / 24
    assert vf.NIGHT_END == vf.NIGHT_START + 1


def test_a_product_matched_by_two_stem_batches_is_not_a_duplicate():
    fake = FakeArchive()
    original = fake.tap

    def tap(adql):
        rows = original(adql)
        return rows + rows if "obs_creator_did LIKE" in adql else rows  # every batch repeats

    _, files = vf.resolve_case(CASE, NOW, tap=tap, header_reader=fake.header, log=lambda *_: None)
    assert len(files) == 4


def test_resolve_carries_a_pin_only_for_unchanged_header_facts():
    new = [
        {"id": "ADP.A", "headers": {"x": 1}},
        {"id": "ADP.B", "headers": {"x": 2}},
        {"id": "ADP.C", "headers": {"x": 3}},
    ]
    old = {"files": [
        {"id": "ADP.A", "headers": {"x": 1}, "sha256": "a" * 64, "size": 5},
        {"id": "ADP.B", "headers": {"x": 1}, "sha256": "b" * 64, "size": 6},
    ]}  # fmt: skip
    vf._carry_pins(new, old)
    assert [(f["sha256"], f["size"]) for f in new] == [("a" * 64, 5), (None, None), (None, None)]


def test_fetch_never_pins_an_embargoed_file_found_in_the_cache(tmp_path, monkeypatch):
    m = fake_manifest()
    for f in m["files"]:
        f["public"] = f["id"] not in ("ADP.C1", "ADP.CAL")
    vf.write_manifest(m, tmp_path / "m.json")
    cache = tmp_path / "cache"
    cache.mkdir()
    fits.HDUList([fits.PrimaryHDU(header=FakeArchive().headers["ADP.C1"])]).writeto(
        cache / vf.safe_name("ADP.C1")
    )
    monkeypatch.setattr(vf, "download", _fits_download())
    assert _fetch(tmp_path) == 1
    pinned = {f["id"]: f for f in vf.read_manifest(tmp_path / "m.json")["files"]}
    assert pinned["ADP.C1"]["sha256"] is None


def test_manifest_problems_checks_mode_mismatch_against_the_headers_and_malformed_pairs():
    m = fake_manifest()
    pair = m["cases"]["synth"]["pairs"][0]
    pair["mode_mismatch"] = ["sc_dit_s"]  # the synthetic headers all match
    assert "differs from the headers" in " ".join(vf.manifest_problems(m))
    m = fake_manifest()
    del m["cases"]["synth"]["pairs"][0]["calibrators"]
    assert "needs calibrated" in " ".join(vf.manifest_problems(m))  # a problem, not a KeyError


def test_manifest_problems_rejects_inconsistent_pairs():
    def problems(mutate):
        m = fake_manifest()
        mutate(m)
        return " ".join(vf.manifest_problems(m))

    pair = lambda m: m["cases"]["synth"]["pairs"][0]  # noqa: E731
    byid = lambda m, i: next(f for f in m["files"] if f["id"] == i)  # noqa: E731
    assert "positive integer" in problems(
        lambda m: byid(m, "ADP.C1").update(sha256="0" * 64, size=True)
    )
    assert "needs science and calibrators" in problems(lambda m: pair(m).update(calibrators=[]))
    assert "role is" in problems(lambda m: byid(m, "ADP.C1").update(role="science"))
    assert "an input is not" in problems(lambda m: byid(m, "ADP.C1").update(public=False))


def _resolve_args(tmp_path, tap_url=None):
    import argparse

    return argparse.Namespace(cases=VALIDATION / "cases.yaml", case=["c07-twa-5a"], tap_url=tap_url,
                              manifest=tmp_path / "m.json")  # fmt: skip


def test_resolve_records_the_tap_url_actually_used(tmp_path, monkeypatch):
    fake, real = FakeArchive(), vf.resolve_case
    monkeypatch.setattr(
        vf,
        "resolve_case",
        lambda case, now, tap: real(
            CASE, now, tap=fake.tap, header_reader=fake.header, log=lambda *_: None
        ),
    )
    assert vf.cmd_resolve(_resolve_args(tmp_path, "https://tap.example/x/")) == 0
    assert vf.read_manifest(tmp_path / "m.json")["tap_url"] == "https://tap.example/x"


def test_resolve_does_not_overwrite_the_manifest_when_a_case_fails(tmp_path, monkeypatch):
    vf.write_manifest(fake_manifest(), tmp_path / "m.json")
    before = (tmp_path / "m.json").read_text()

    def boom(case, now, tap):
        raise vf.ValidationError("archive down")

    monkeypatch.setattr(vf, "resolve_case", boom)
    assert vf.cmd_resolve(_resolve_args(tmp_path)) == 1
    assert (tmp_path / "m.json").read_text() == before


# ----------------------------------------------------------------------- the committed files

MANIFEST = VALIDATION / "manifest.json"


def _committed():
    return json.loads(MANIFEST.read_text())


def test_committed_manifest_is_valid_and_matches_cases():
    m = _committed()
    assert vf.manifest_problems(m) == []
    cases = {c["id"]: c for c in vf.load_cases()}
    assert set(m["cases"]) <= set(cases)
    for cid, c in cases.items():
        if c["status"] == "verified":
            assert cid in m["cases"], f"{cid} is marked verified but is not in the manifest"
        if cid in m["cases"]:
            assert m["cases"][cid]["programme"] == c["programme"]
            assert m["cases"][cid]["night"] == str(c["night"])
            if "calibrators" in c:
                assert sorted(m["cases"][cid]["calibrator_names"]) == sorted(c["calibrators"])


def test_committed_manifest_pins_every_file_of_a_verified_case():
    """A manifest committed after ``resolve`` but before ``fetch`` would leave files unpinned."""
    m = _committed()
    verified = {c["id"] for c in vf.load_cases() if c["status"] == "verified"}
    files = {f["id"]: f for f in m["files"]}
    for cid in verified:
        for dp in vf._ids_of_record(m["cases"][cid]):
            assert files[dp]["sha256"] and files[dp]["size"], f"{cid}: {dp} is not pinned"


def test_committed_manifest_records_only_public_products():
    for f in _committed()["files"]:
        assert f["public"] is True
        assert f["release_date"] <= _committed()["query_date"] + "T23:59:59Z"


def test_committed_manifest_headers_are_complete():
    for f in _committed()["files"]:
        h = f["headers"]
        assert h["pipeline_id"], f["id"]
        assert h["resolution"] and h["polarisation"] and len(h["stations"]) == 4
        if f["role"] == "calibrated":
            assert h["viscal_recipe_index"] is not None
            assert h["recipes"][h["viscal_recipe_index"] - 1]["params"]


def test_manifest_has_no_local_paths():
    text = MANIFEST.read_text()
    for needle in (str(Path.home()), "/Users/", "/home/", "/private/", "\\Users\\", "~/"):
        assert needle not in text, needle

    def walk(x):
        if isinstance(x, dict):
            for k, v in x.items():
                yield from walk(k)
                yield from walk(v)
        elif isinstance(x, list):
            for v in x:
                yield from walk(v)
        elif isinstance(x, str):
            yield x

    for s in walk(_committed()):
        assert not s.startswith(("/", "~")), s
        assert not re.match(r"^[A-Za-z]:[\\/]", s), s


def test_committed_files_hold_no_fits_data():
    assert not list(VALIDATION.rglob("*.fits*"))
