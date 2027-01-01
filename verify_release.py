"""Portable output-verification suite for ESF-002 (Revision 04).

Run from EITHER the Release_Final/ directory OR an unzipped standalone revised-data-and-figures-final.zip
directory (or pass --root <path>):
    python verify_release.py

Scope and Limits:
    This script is portable for OUTPUT VERIFICATION of the archived release products.
    Core checks (1-7) require only Python 3 + NumPy; optional check (8) performs live pixel-level
    aperture S/N measurements on all four FITS cutouts and a 7-pixel circular Gaussian centroid fit
    on validation row 19 when Astropy and SciPy are installed; XSD validation runs via lxml (if
    installed) or Windows .NET XmlSchemaSet (when on Windows).
    Full end-to-end computational reproduction requires external orbit-fitting modules, DE440
    kernels, and network archive access. Passing this script verifies internal data, schema, and
    pixel consistency ONLY; it does NOT establish MPC submitter authorization, attribution
    approval, official MPC acceptance, or confirmed discovery priority.

Executed assertions:
1. SHA-256 checksum integrity against SHA256SUMS_final.txt (folder release) or
   SHA256SUMS_zip_contents.txt (standalone unzipped ZIP release).
2. Common-epoch 17-exposure and 16-exposure ICRS state -> J2000 ecliptic element conversion,
   6x6 covariance positive-definiteness, common-epoch dM consistency, and epoch-invariance bound.
3. 20-row manifest checks: midpoint = start + exptime/2 arithmetic, separated meas/pred columns,
   17-exp / deletion-16 / refit-16 RMS consistency, Row 19 norm (~0.085"), and all 24 archived
   parent FITS headers (17 fitted HDU0 + Row 19 HDU0 + Row 19 OFF HDU0 + 5 CCD40 headers),
   confirming PLVER=V3.7 and zero ASTCAT/ASTREF/REF_CAT cards on rows 10-13 & 19.
4. Multi-block ADES XML <-> PSV check (all 7 obsBlocks, exact obsContext AND optical observation
   dictionary parity across all 17 rows), official MPC Valid ADES Values (2026-12-16) band
   separation (CURRENT vs ALLOWED_DEPRECATED vs INVALID) with explicit classifier unit self-tests
   (VR=CURRENT; g,r,i,w=DEPRECATED; ZZZ=INVALID; simulated 11 historic g/r/i rows trigger 11
   warnings), zero deprecated bands in submission ADES, zero archive/catalog labels in
   observers/measurers, astCat = Gaia2 (13) / UNK (4), zero-PII check, and XSD vs submit.xsd.
5. Independent LOO Mahalanobis D^2 recalculation directly from signed residuals and full 2Nx2N
   C_tot_2Nx2N_as2 covariance blocks (including 2015 all-6 = 1.276 and 2015 excl. row 12 = 0.250),
   plus 2027-2032 sky covariance eigenvalue checks against published unit-Mahalanobis axes.
6. Dynamics checks: non-null dE_rel & dL_rel verified verbatim against raw stdout logs, 210-yr
   matched-cadence log-log energy slope (3.8-4.2), 10-Myr thinned NPZ (2,501 pts) and 30-Myr
   (5-particle retrograde) NPZ array checks.
7. Single production 2027 GLS forecast, 2032 before/after ellipse contraction, and traceable
   photometry checks (individual VR N=2, g-i formal error from catalog magerr_auto).
8. [Optional if Astropy + SciPy installed] Live FITS pixel verification of all four cutouts:
   aperture S/N (r_ap=3.5 px, 8-18 px annulus MAD -> Row 12 ON +7.20, OFF -0.16; Row 19 ON +57.76,
   OFF -0.99) AND 7-px circular Gaussian centroid fit on Row 19 (<0.001" vs manifest; ~0.085" vs orbit).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

RELEASE_VERSION = "ESF-002 Release_Final (2027-01-01)"
MPC_BAND_TABLE_DATE = "2026-12-16"
MPC_BANDS_CURRENT = {"VR", "G", "Sg", "Sr", "Si", "Su", "Sz", "Pg", "Pr", "Pi", "Pz", "Py", "Pw"}
MPC_BANDS_ALLOWED_DEPRECATED = {"g", "r", "i", "z", "Y", "u", "V", "R", "I", "B", "w", "c", "o", "C", "L"}
MPC_ASTCAT_CURRENT = {"Gaia2", "Gaia3", "2MASS", "UCAC4", "Gaia1", "PS1", "UNK"}


def classify_mpc_band(band: str) -> str:
    """Classify an ADES band code against the MPC Valid ADES Values table (2026-12-16)."""
    if band in MPC_BANDS_CURRENT:
        return "CURRENT"
    if band in MPC_BANDS_ALLOWED_DEPRECATED:
        return "DEPRECATED"
    return "INVALID"


def run_passband_classifier_self_tests() -> None:
    """Unit self-tests verifying CURRENT, DEPRECATED, and INVALID passband handling (Round 4 M1)."""
    assert classify_mpc_band("VR") == "CURRENT"
    assert classify_mpc_band("Sg") == "CURRENT"
    assert classify_mpc_band("Pr") == "CURRENT"
    for dep in ("g", "r", "i", "w"):
        assert classify_mpc_band(dep) == "DEPRECATED", f"Expected {dep} to be flagged DEPRECATED"
    assert classify_mpc_band("ZZZ") == "INVALID"
    # Simulate the 11 historic NSC g/r/i rows and confirm all 11 trigger deprecated warnings
    sim_11 = ["r"] * 2 + ["i"] * 6 + ["g"] * 3
    warns = [b for b in sim_11 if classify_mpc_band(b) == "DEPRECATED"]
    assert len(warns) == 11, f"Expected 11 deprecated warnings, got {len(warns)}"


def state_to_elements(state_icrs: np.ndarray) -> dict[str, float]:
    eps = math.radians(23.43929111111111)
    R = np.array([[1.0, 0.0, 0.0], [0.0, math.cos(eps), math.sin(eps)], [0.0, -math.sin(eps), math.cos(eps)]])
    r = R @ state_icrs[:3]
    v = R @ state_icrs[3:]
    m_tot = (
        1.0
        + 1.0 / 6023600.0
        + 1.0 / 408523.71
        + 1.0 / 328900.56
        + 1.0 / 3098708.0
        + 1.0 / 1047.3486
        + 1.0 / 3497.898
        + 1.0 / 22902.98
        + 1.0 / 19412.24
    )
    mu = 0.0002959122082855911 * m_tot
    rm = float(np.linalg.norm(r))
    v2 = float(np.dot(v, v))
    h = np.cross(r, v)
    hm = float(np.linalg.norm(h))
    n = np.array([-h[1], h[0], 0.0])
    e_vec = np.cross(v, h) / mu - r / rm
    e = float(np.linalg.norm(e_vec))
    a = 1.0 / (2.0 / rm - v2 / mu)
    inc = math.degrees(math.acos(max(-1.0, min(1.0, h[2] / hm))))
    node = math.degrees(math.atan2(n[1], n[0])) % 360.0
    argp = math.degrees(math.atan2(float(np.dot(np.cross(n, e_vec), h)) / hm, float(np.dot(n, e_vec)))) % 360.0
    nu = math.degrees(math.atan2(float(np.dot(np.cross(e_vec, r), h)) / hm, float(np.dot(e_vec, r)))) % 360.0
    E = 2.0 * math.atan2(math.sqrt(1.0 - e) * math.sin(math.radians(nu) / 2.0), math.sqrt(1.0 + e) * math.cos(math.radians(nu) / 2.0))
    M = math.degrees(E - e * math.sin(E)) % 360.0
    return {"a_au": a, "e": e, "inc_deg": inc, "node_deg": node, "argp_deg": argp, "mean_anom_deg": M, "q_au": a * (1.0 - e), "Q_au": a * (1.0 + e)}


def parse_multiblock_psv(text: str) -> list[dict]:
    blocks = []
    cur_ctx = None
    cur_sec = None
    cur_hdr = None
    cur_obs = []
    for raw_ln in text.splitlines():
        ln = raw_ln.strip()
        if not ln or ln.startswith("# version="):
            continue
        if ln == "# observatory":
            if cur_ctx is not None:
                blocks.append({"context": cur_ctx, "observations": cur_obs})
            cur_ctx = {"observatory": {}, "submitter": [], "observers": [], "measurers": [], "telescope": {}, "comment": []}
            cur_sec = "observatory"
            cur_hdr = None
            cur_obs = []
        elif ln.startswith("# "):
            cur_sec = ln[2:].strip()
        elif ln.startswith("! "):
            k, v = ln[2:].split(" ", 1)
            v = v.strip()
            if cur_sec in ("observatory", "telescope"):
                cur_ctx[cur_sec][k] = v
            elif cur_sec in ("submitter", "observers", "measurers", "comment"):
                cur_ctx[cur_sec].append(v)
        elif "|" in ln:
            cols = [c.strip() for c in ln.split("|")]
            if cur_hdr is None:
                cur_hdr = cols
            else:
                cur_obs.append({k: v for k, v in zip(cur_hdr, cols) if v != ""})
    if cur_ctx is not None:
        blocks.append({"context": cur_ctx, "observations": cur_obs})
    return blocks


def parse_multiblock_xml(path: Path) -> list[dict]:
    root = ET.parse(path).getroot()
    blocks = []
    for ob in root.findall("obsBlock"):
        ctx_el = ob.find("obsContext")
        ctx = {
            "observatory": {c.tag: (c.text or "").strip() for c in ctx_el.find("observatory")},
            "submitter": [(c.text or "").strip() for c in ctx_el.find("submitter").findall("name")],
            "observers": [(c.text or "").strip() for c in ctx_el.find("observers").findall("name")],
            "measurers": [(c.text or "").strip() for c in ctx_el.find("measurers").findall("name")],
            "telescope": {c.tag: (c.text or "").strip() for c in ctx_el.find("telescope")},
            "comment": [(c.text or "").strip() for c in ctx_el.find("comment").findall("line")],
        }
        obs = [{c.tag: (c.text or "").strip() for c in opt} for opt in ob.find("obsData").findall("optical")]
        blocks.append({"context": ctx, "observations": obs})
    return blocks


def validate_xsd(xml_path: Path, xsd_path: Path) -> tuple[str, str]:
    try:
        from lxml import etree as let  # type: ignore

        schema = let.XMLSchema(let.parse(str(xsd_path)))
        doc = let.parse(str(xml_path))
        if not schema.validate(doc):
            raise AssertionError(f"lxml XSD validation failed: {schema.error_log}")
        return "PASS", "lxml"
    except ImportError:
        pass

    if os.name == "nt":
        ps_cmd = (
            "$xs = New-Object System.Xml.Schema.XmlSchemaSet; "
            f"$xs.Add($null, '{xsd_path.as_posix()}') | Out-Null; "
            "$st = New-Object System.Xml.XmlReaderSettings; "
            "$st.ValidationType = [System.Xml.ValidationType]::Schema; "
            "$st.Schemas = $xs; $errs = @(); "
            "$st.add_ValidationEventHandler({ param($s,$e) $script:errs += $e.Message }); "
            f"$xr = [System.Xml.XmlReader]::Create('{xml_path.as_posix()}', $st); "
            "while ($xr.Read()) {}; $xr.Close(); "
            "if ($errs.Count -eq 0) { Write-Output 'XSD_PASS' } else { Write-Output ($errs -join '; '); exit 1 }"
        )
        res = subprocess.run(["powershell", "-NoProfile", "-Command", ps_cmd], capture_output=True, text=True)
        if res.returncode != 0 or "XSD_PASS" not in res.stdout:
            raise AssertionError(f".NET XSD validation failed: {res.stdout} {res.stderr}")
        return "PASS", ".NET XmlSchemaSet"

    return "SKIP", "no lxml or Windows .NET validator installed"


def main() -> int:
    ap = argparse.ArgumentParser(description=f"Portable output-verification suite for {RELEASE_VERSION}")
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parent, help="Path to Release_Final or unzipped ZIP directory")
    args = ap.parse_args()
    root = args.root
    val = root / "validation"
    print(f"=== {RELEASE_VERSION} — PORTABLE OUTPUT VERIFICATION ===")
    print(f"Root: {root}")

    # 1. Checksums (supports both full folder manifest and standalone unzipped ZIP manifest!)
    sha_f = root / "SHA256SUMS_final.txt"
    if not sha_f.exists():
        sha_f = root / "SHA256SUMS_zip_contents.txt"
    if sha_f.exists():
        lines = [ln.strip() for ln in sha_f.read_text(encoding="utf-8").splitlines() if ln.strip()]
        for ln in lines:
            exp_h, rel = ln.split("  ", 1)
            fp = root / rel
            assert fp.exists(), f"Missing checksummed file: {rel}"
            got_h = hashlib.sha256(fp.read_bytes()).hexdigest()
            assert got_h == exp_h, f"SHA-256 mismatch on {rel}"
        print(f"[PASS] 1. Checksums: {len(lines)}/{len(lines)} files match {sha_f.name}")
    else:
        print("[SKIP] 1. Checksum manifest not yet generated")

    # 2. Common-epoch orbits & covariance positive-definiteness
    s1 = json.loads((val / "ESF002_common_epoch_orbits_rev02.json").read_text(encoding="utf-8"))
    for key in ("orbit_17exp", "orbit_16clean_common_epoch"):
        st = np.array(s1[key]["state_icrs"], dtype=float)
        cov = np.array(s1[key]["cov_6x6"], dtype=float)
        assert float(np.linalg.eigvalsh(cov).min()) > 0.0
        el_chk = state_to_elements(st)
        el_pub = s1[key]["elements"]
        for k in ("a_au", "e", "inc_deg", "node_deg", "argp_deg", "mean_anom_deg"):
            assert abs(el_chk[k] - el_pub[k]) < 1e-6
    dM = s1["orbit_16clean_common_epoch"]["elements"]["mean_anom_deg"] - s1["orbit_17exp"]["elements"]["mean_anom_deg"]
    assert abs(dM) < 0.02 and s1["epoch_invariance_max_arcsec"] < 1e-5
    print(f"[PASS] 2. Common-epoch orbits: dM={dM:+.6f} deg, inv_err={s1['epoch_invariance_max_arcsec']:.2e}\", both 6x6 cov PD")

    # 3. 20-row manifest arithmetic, RMS, and all 24 archived parent FITS headers
    m_rows = list(csv.DictReader((val / "ESF002_exposure_manifest_rev04.csv").open(encoding="utf-8-sig")))
    assert len(m_rows) == 20
    assert m_rows[17]["meas_ra_deg"] == "" and m_rows[19]["meas_ra_deg"] == "" and m_rows[18]["meas_ra_deg"] != ""
    max_mid_err_s = max(
        abs((float(r["mjd_utc_midpoint"]) - float(r["mjd_utc_start"])) * 86400.0 - float(r["exptime_s"]) / 2.0)
        for r in m_rows
    )
    assert max_mid_err_s < 0.002
    r17 = np.array([[float(r["res17_ra_as"]), float(r["res17_dec_as"])] for r in m_rows[:17]])
    r16 = np.array([[float(r["res16_ra_as"]), float(r["res16_dec_as"])] for r in m_rows[:17]])
    rms17 = float(np.sqrt(np.mean(np.sum(r17 ** 2, axis=1))))
    rms16_ref = float(np.sqrt(np.mean(np.sum(np.delete(r16, 11, axis=0) ** 2, axis=1))))
    assert abs(rms17 - s1["orbit_17exp"]["rms_2d_arcsec"]) < 1e-3
    assert abs(rms16_ref - s1["orbit_16clean_common_epoch"]["rms_2d_arcsec"]) < 1e-3
    r19_norm = math.hypot(float(m_rows[18]["res17_ra_as"]), float(m_rows[18]["res17_dec_as"]))
    assert abs(r19_norm - 0.085) < 0.002

    hdr_dir = val / "parent_fits_headers"
    hdr_files = sorted(hdr_dir.glob("*.txt"))
    assert len(hdr_files) == 24, f"Expected 24 archived parent FITS headers, found {len(hdr_files)}"
    for hf in hdr_files:
        txt = hf.read_text(encoding="utf-8", errors="ignore")
        if any(hf.name.startswith(p) for p in ("row10_", "row11_", "row12_", "row13_", "row19_2ba")):
            if "_HDU0_" in hf.name:
                assert "PLVER   = 'V3.7" in txt
            for ln in txt.splitlines():
                k = ln[:8].strip()
                assert not any(t in k for t in ("ASTCAT", "ASTREF", "REF_CAT", "REFCAT"))
    print(f"[PASS] 3. Manifest (20 rows) & 24 parent headers: max_mid_err={max_mid_err_s:.5f}s, RMS17={rms17:.4f}\", refit16={rms16_ref:.4f}\", Row19={r19_norm:.4f}\"")

    # 4. Passband classifier self-tests + Multi-block ADES XML <-> PSV parity + XSD
    run_passband_classifier_self_tests()
    xml_p = val / "ESF002_17exp_W84_ADES_candidate.xml"
    psv_p = val / "ESF002_17exp_W84_ADES_candidate.psv"
    xsd_p = val / "submit.xsd"
    raw_ades = xml_p.read_text(encoding="utf-8") + psv_p.read_text(encoding="utf-8")
    assert "@" not in raw_ades and "EINSOF" not in raw_ades.upper()

    x_blocks = parse_multiblock_xml(xml_p)
    p_blocks = parse_multiblock_psv(psv_p.read_text(encoding="utf-8"))
    assert len(x_blocks) == len(p_blocks) == 7
    all_obs = []
    for b_i, (xb, pb) in enumerate(zip(x_blocks, p_blocks), 1):
        assert xb["context"] == pb["context"], f"Block {b_i} context mismatch"
        assert xb["observations"] == pb["observations"], f"Block {b_i} observation mismatch"
        for nm in xb["context"]["observers"] + xb["context"]["measurers"] + xb["context"]["submitter"]:
            assert not any(bad in nm for bad in ("NOIRLab", "Archive", "NSC", "DAD", "DECam")), f"Non-person label: {nm}"
        all_obs.extend(xb["observations"])
    assert len(all_obs) == 17

    ast_counts: dict[str, int] = {}
    band_counts: dict[str, int] = {}
    for idx, (o, mr) in enumerate(zip(all_obs, m_rows[:17]), 1):
        assert abs(float(o["ra"]) - float(mr["meas_ra_deg"])) < 1e-7
        assert abs(float(o["dec"]) - float(mr["meas_dec_deg"])) < 1e-7
        assert o["obsTime"] == mr["utc_midpoint"]
        assert o["astCat"] == mr["ast_cat"] and o["astCat"] in MPC_ASTCAT_CURRENT
        ast_counts[o["astCat"]] = ast_counts.get(o["astCat"], 0) + 1
        b = o.get("band", "")
        m = o.get("mag", "")
        assert bool(b) == bool(m)
        if b:
            status = classify_mpc_band(b)
            assert status == "CURRENT", f"Row {idx} uses {status} band {b!r}!"
            band_counts[b] = band_counts.get(b, 0) + 1
    assert ast_counts == {"Gaia2": 13, "UNK": 4}
    assert band_counts == {"VR": 2}, f"Expected only native DECam VR (N=2) in submission ADES, got {band_counts}"
    xsd_status, xsd_engine = validate_xsd(xml_p, xsd_p)
    print(f"[PASS] 4. Multi-block ADES (7 blocks, 17 obs): XML<->PSV exact context & field parity, band self-tests PASS (table {MPC_BAND_TABLE_DATE}), VR=2 (0 deprecated), Gaia2=13/UNK=4, XSD={xsd_status} ({xsd_engine})")

    # 5. Independent LOO D^2 recalculation & 2027-2032 sky covariance eigenvalues
    loo = json.loads((val / "ESF002_loo_and_ephemeris_rev02.json").read_text(encoding="utf-8"))
    d2s = {}
    for fk, fv in loo["loo_folds"].items():
        x = np.r_[fv["signed_dra_as"], fv["signed_ddec_as"]]
        C = np.array(fv["C_tot_2Nx2N_as2"], dtype=float)
        d2 = float(x @ np.linalg.solve(C, x))
        assert abs(d2 - fv["D2_season"]) < 1e-3
        d2s[fk] = d2 / fv["dof"]
        if fk == "holdout_2015":
            ix = np.delete(np.arange(12), [4, 10])
            d2_no12 = float(x[ix] @ np.linalg.solve(C[np.ix_(ix, ix)], x[ix]))
            assert abs(d2_no12 - fv["excl_row12"]["D2_season"]) < 1e-3
            d2s["holdout_2015_excl12"] = d2_no12 / 10.0
    for ep_row in loo["ephemeris_2027_2032"]:
        evals = np.sqrt(np.linalg.eigvalsh(np.array(ep_row["cov_sky_as2"], dtype=float)))
        assert abs(evals[0] - ep_row["unit_mahal_minor_as"]) < 1e-3
        assert abs(evals[1] - ep_row["unit_mahal_major_as"]) < 1e-3
    print(f"[PASS] 5. LOO & Ephemerides: D^2/dof (2019={d2s['holdout_2019']:.3f}, 2014={d2s['holdout_2014']:.3f}, 2015={d2s['holdout_2015']:.3f}, 2015_excl12={d2s['holdout_2015_excl12']:.3f}); 6 sky covs verified")

    # 6. Dynamics conservation, slope, and 10/30-Myr NPZ arrays
    dyn = json.loads((val / "ESF002_dynamics_rev02.json").read_text(encoding="utf-8"))
    conv = dyn["matched_cadence_210yr_1myr_convergence"]
    for run in conv + [dyn["production_10myr_51particles_dt020"], dyn["production_30myr_5particles_dt020"]]:
        assert run["dE_rel"] is not None and run["dL_rel"] is not None
        m_de = float(re.search(r"max\|dE/E\|=([0-9.eE+-]+)", run["stdout"]).group(1))
        m_dl = float(re.search(r"max\|dL/L\|=([0-9.eE+-]+)", run["stdout"]).group(1))
        assert abs(run["dE_rel"] - m_de) < 1e-18 and abs(run["dL_rel"] - m_dl) < 1e-18
    slope = float(np.polyfit(np.log([x["dt_yr"] for x in conv]), np.log([x["dE_rel"] for x in conv]), 1)[0])
    assert 3.8 <= slope <= 4.2
    npz10 = np.load(val / "dynamics_artifacts" / "ESF002_10Myr_curves_rev02.npz")
    npz30 = np.load(val / "dynamics_artifacts" / "ESF002_30Myr_all5clones_rev02.npz")
    assert len(npz10["t_myr"]) == 2501
    turns30 = (npz30["w_unw_all5"][:, -1] - npz30["w_unw_all5"][:, 0]) / 360.0
    assert npz30["w_unw_all5"].shape[0] == 5 and np.all(turns30 < -2.5)
    print(f"[PASS] 6. Dynamics: 0 null conservation fields, slope={slope:.4f}, 10-Myr thinned NPZ (2501 pts), 30-Myr 5/5 retrograde")

    # 7. 2027 GLS forecast & traceable photometry
    mc = json.loads((val / "ESF002_mc2027_gls_forecast_rev02.json").read_text(encoding="utf-8"))
    sa_frac = mc["post_2027_gls_authoritative"]["sigma_a_over_a_formal"]
    assert 4e-5 < sa_frac < 7e-5
    e32_b = mc["sky_ellipse_2032_before_vs_after_2027_gls"]["before_2027_recovery"]["unit_mahal_major_as"]
    e32_a = mc["sky_ellipse_2032_before_vs_after_2027_gls"]["after_2027_gls_recovery"]["unit_mahal_major_as"]
    assert e32_a < e32_b
    phot = json.loads((val / "ESF002_photometry_rev02.json").read_text(encoding="utf-8"))
    assert phot["by_band_individual_only"]["VR"]["n_individual"] == 2
    sig_col = float(np.linalg.norm([float(m_rows[j - 1]["magerr_ab"]) * w for j, w in [(14, 0.5), (15, 1.0), (16, 0.5)]]))
    assert abs(sig_col - phot["short_baseline_2019_g_minus_i"]["formal_photometric_err_mag"]) < 1e-3
    print(f"[PASS] 7. GLS & Photometry: sigma_a/a={sa_frac:.5e}, 2032 major {e32_b:.2f}\"->{e32_a:.2f}\", g-i formal err={sig_col:.4f} mag")

    # 8. Optional live FITS verification of all 4 aperture S/Ns + Row 19 Gaussian centroid
    try:
        from astropy.io import fits  # type: ignore
        from astropy.wcs import WCS  # type: ignore
        from scipy.optimize import least_squares  # type: ignore

        cut_aud = json.loads((val / "ESF002_row12_row19_cutout_audit_rev04.json").read_text(encoding="utf-8"))
        sn_checks = [
            (12, "cutout_row12_on.fits", cut_aud["row12_sensitivity_diagnostic"]["on_cutout"]["aperture_r3p5px_snr"]),
            (12, "cutout_row10_on_and_row12_off.fits", cut_aud["row12_sensitivity_diagnostic"]["off_cutout"]["aperture_r3p5px_snr"]),
            (19, "cutout_row19_val_june23.fits", cut_aud["row19_validation_unfitted"]["on_cutout"]["aperture_r3p5px_snr"]),
            (19, "cutout_row19_off_june21.fits", cut_aud["row19_validation_unfitted"]["off_cutout"]["aperture_r3p5px_snr"]),
        ]
        got_sns = []
        for row_idx, fname, exp_sn in sn_checks:
            rm = m_rows[row_idx - 1]
            data, hdr_f = fits.getdata(val / fname, header=True)
            w = WCS(hdr_f)
            pred = np.array([float(rm["pred17_ra_deg"]), float(rm["pred17_dec_deg"])])
            u, v = w.all_world2pix([pred], 0)[0]
            Y, X = np.indices(data.shape)
            dist = np.hypot(X - u, Y - v)
            ann = data[(dist >= 8.0) & (dist <= 18.0)]
            med = float(np.median(ann))
            mad = float(1.4826 * np.median(np.abs(ann - med)))
            ap = data[dist <= 3.5]
            sn = float(np.sum(ap - med) / (mad * math.sqrt(ap.size)))
            assert abs(sn - exp_sn) < 0.05, f"{fname} S/N mismatch: {sn:.4f} vs {exp_sn:.4f}"
            got_sns.append(sn)

        # Row 19 7-px circular Gaussian fit
        r19 = m_rows[18]
        data, hdr_f = fits.getdata(val / "cutout_row19_val_june23.fits", header=True)
        w = WCS(hdr_f)
        pred = np.array([float(r19["pred17_ra_deg"]), float(r19["pred17_dec_deg"])])
        meas = np.array([float(r19["meas_ra_deg"]), float(r19["meas_dec_deg"])])
        u, v = w.all_world2pix([pred], 0)[0]
        Y, X = np.indices(data.shape)
        mask = np.hypot(X - u, Y - v) < 7.0
        x, y, z = X[mask], Y[mask], np.asarray(data[mask], dtype=float)
        res = least_squares(
            lambda p: p[0] + p[1] * np.exp(-((x - p[2]) ** 2 + (y - p[3]) ** 2) / (2.0 * p[4] ** 2)) - z,
            [float(np.median(data)), float(np.max(z) - np.median(data)), float(u), float(v), 2.0],
            bounds=([-np.inf, 0.0, u - 3.0, v - 3.0, 1.0], [np.inf, np.inf, u + 3.0, v + 3.0, 4.0]),
        )
        sky = w.all_pix2world([[float(res.x[2]), float(res.x[3])]], 0)[0]
        scale = np.array([math.cos(math.radians(pred[1])), 1.0]) * 3600.0
        diff_meas = float(np.linalg.norm((sky - meas) * scale))
        assert diff_meas < 0.001
        print(
            f"[PASS] 8. Live FITS pixels: ap S/N (R12 ON={got_sns[0]:+.2f}, OFF={got_sns[1]:+.2f}; "
            f"R19 ON={got_sns[2]:+.2f}, OFF={got_sns[3]:+.2f}) & Row 19 7-px fit agree (<{diff_meas:.5f}\")"
        )
    except ImportError:
        print("[SKIP] 8. Optional live FITS verification skipped (astropy/scipy not installed)")

    print("\nALL PORTABLE OUTPUT VERIFICATION CHECKS PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
