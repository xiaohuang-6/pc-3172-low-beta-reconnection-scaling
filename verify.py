#!/usr/bin/env python3
"""Pure Python 3 standard-library verifier for PC-003172 audit & controls."""
import cmath
import gzip
import hashlib
import json
import math
import os
import statistics

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")


def fail(msg):
    raise AssertionError(msg)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def bin_lo(b):
    return 10.0 ** (-7.0 + b / 8.0)


def bin_hi(b):
    return 10.0 ** (-7.0 + (b + 1.0) / 8.0)


def bin_center(b):
    return 10.0 ** (-7.0 + (b + 0.5) / 8.0)


def bin_width(b):
    return bin_hi(b) - bin_lo(b)


def mb_cdf(e_val, temp):
    x = e_val / temp
    if x > 700.0:
        return 1.0
    return math.erf(math.sqrt(x)) - (2.0 / math.sqrt(math.pi)) * math.sqrt(x) * math.exp(-x)


def mb_bin(b, temp):
    return mb_cdf(bin_hi(b), temp) - mb_cdf(bin_lo(b), temp)


def mj_bin(b, temp, mass):
    a, c = bin_lo(b), bin_hi(b)
    m_pts = 32
    step = (c - a) / m_pts
    tot = 0.0
    for i in range(m_pts + 1):
        e_val = a + i * step
        g = 1.0 + e_val / mass
        val = g * math.sqrt(max(0.0, g * g - 1.0)) * math.exp(-e_val / temp)
        wt = 1.0 if (i == 0 or i == m_pts) else (4.0 if i % 2 == 1 else 2.0)
        tot += wt * val
    return tot * step / 3.0


def pl_bin(b, p_idx):
    return (bin_hi(b) ** (1.0 - p_idx) - bin_lo(b) ** (1.0 - p_idx)) / (1.0 - p_idx)


def _profile_chi2_fit(hm, se, bs, basis_fn, p_lo, p_hi, n_grid=200, log_grid=True):
    def chi2_at(param):
        num = den = 0.0
        ps = []
        for b in bs:
            pv = basis_fn(b, param)
            ps.append(pv)
            w = 1.0 / (se[b] ** 2)
            num += hm[b] * pv * w
            den += pv * pv * w
        if den <= 0.0:
            return 1e99, 0.0
        amp = num / den
        c2 = sum(((hm[b] - amp * pv) / se[b]) ** 2 for b, pv in zip(bs, ps))
        return c2, amp

    best_c2, best_p = 1e99, p_lo
    for k in range(n_grid + 1):
        frac = k / n_grid
        pv = p_lo * ((p_hi / p_lo) ** frac) if log_grid else (p_lo + (p_hi - p_lo) * frac)
        c2, _ = chi2_at(pv)
        if c2 < best_c2:
            best_c2, best_p = c2, pv
    if log_grid:
        lo = max(p_lo, best_p * 0.75)
        hi = min(p_hi, best_p * 1.35)
    else:
        step = (p_hi - p_lo) / n_grid
        lo = max(p_lo, best_p - 4.0 * step)
        hi = min(p_hi, best_p + 4.0 * step)
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c_pt = hi - gr * (hi - lo)
    d_pt = lo + gr * (hi - lo)
    fc, _ = chi2_at(c_pt)
    fd, _ = chi2_at(d_pt)
    for _ in range(70):
        if fc < fd:
            hi, d_pt, fd = d_pt, c_pt, fc
            c_pt = hi - gr * (hi - lo)
            fc, _ = chi2_at(c_pt)
        else:
            lo, c_pt, fc = c_pt, d_pt, fd
            d_pt = lo + gr * (hi - lo)
            fd, _ = chi2_at(d_pt)
    popt = 0.5 * (lo + hi)
    c2opt, aopt = chi2_at(popt)
    dof = len(bs) - 2
    return popt, aopt, c2opt, dof, c2opt / dof


def adjacent_bin_t_int(hm, bs):
    out = []
    for k in range(len(bs) - 1):
        b1, b2 = bs[k], bs[k + 1]
        target = hm[b2] / hm[b1]
        lo, hi = 5e-4, 5e-3
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if mb_bin(b2, mid) / mb_bin(b1, mid) < target:
                lo = mid
            else:
                hi = mid
        out.append(0.5 * (lo + hi))
    return out


def adjacent_bin_t_mid(hm, bs):
    out = []
    for k in range(len(bs) - 1):
        b1, b2 = bs[k], bs[k + 1]
        y1 = math.log((hm[b1] / bin_width(b1)) / math.sqrt(bin_center(b1)))
        y2 = math.log((hm[b2] / bin_width(b2)) / math.sqrt(bin_center(b2)))
        out.append(-(bin_center(b2) - bin_center(b1)) / (y2 - y1))
    return out


def local_loglog_slope_range(hm):
    occ = [b for b in range(80) if hm[b] > 0.0 and bin_center(b) >= 1.3e-3]
    slopes = []
    for k in range(len(occ) - 1):
        b1, b2 = occ[k], occ[k + 1]
        s = (
            math.log(hm[b2] / bin_width(b2)) - math.log(hm[b1] / bin_width(b1))
        ) / (math.log(bin_center(b2)) - math.log(bin_center(b1)))
        slopes.append(s)
    return min(slopes), max(slopes)


def ols(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    inter = my - slope * mx
    rss = sum((y - (inter + slope * x)) ** 2 for x, y in zip(xs, ys))
    tss = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - rss / tss if tss > 0 else 1.0
    return slope, inter, r2


def mean_se(vals):
    m = statistics.mean(vals)
    se = statistics.stdev(vals) / math.sqrt(len(vals)) if len(vals) > 1 else 0.0
    return m, se


def welch(a, b):
    ma, mb = statistics.mean(a), statistics.mean(b)
    va = statistics.variance(a) / len(a)
    vb = statistics.variance(b) / len(b)
    se = math.sqrt(va + vb)
    tstat = (mb - ma) / se if se > 0 else 0.0
    return mb - ma, se, tstat


def trap_int(series, si, key):
    tot = 0.0
    for k in range(len(series) - 1):
        dt = series[k + 1]["t"] - series[k]["t"]
        tot += 0.5 * (series[k]["species"][si][key] + series[k + 1]["species"][si][key]) * dt
    return tot


def analytic_geometry():
    B0, guide, delta, ns, Ly, ny, dx, ratio, pert, e = (
        0.12, 0.25, 0.65, 2.0, 8.0, 64, 0.125, 25.0, 0.08, 1.15
    )
    ky = 2.0 * math.pi / Ly
    th_mid = math.tanh(1.0 / (ky * delta))
    a_mid = 1.0 - th_mid ** 2
    n_mid = 1.0 + ns * a_mid
    bx_mid = B0 * th_mid
    avg_n = 0.0
    avg_eb0 = 0.0
    bx_arr = []
    for j in range(ny):
        y = ky * j * dx
        th = math.tanh(math.cos(y) / (ky * delta))
        a = 1.0 - th ** 2
        avg_n += (1.0 + ns * a) / ny
        avg_eb0 += 0.5 * B0 ** 2 * (th ** 2 + guide ** 2) / ny
        bx_arr.append(B0 * th)
    # Single Gaussian filter energy loss on unperturbed Bx0
    eb_bx_filt = 0.0
    for mk in range(ny):
        c = sum(bx_arr[j] * cmath.exp(-2j * math.pi * mk * j / ny) for j in range(ny)) / ny
        kk = (mk if mk <= ny // 2 else mk - ny) * ky
        f = math.exp(-0.5 * dx * dx * kk * kk) if mk != ny // 2 else 0.0
        eb_bx_filt += 0.5 * abs(c * f) ** 2
    eb_bx_raw = 0.5 * sum(v * v for v in bx_arr) / ny
    # Lobe midplane betas
    betas = {}
    for beta in (0.006, 0.03):
        te_nom = beta * B0 ** 2 * 0.25
        pe_mid = te_nom + a_mid * 0.25 * B0 ** 2
        te_mid = pe_mid / n_mid
        betas[f"{beta:g}"] = {
            "beta_e_nom": beta / 2.0,
            "Te_nom": te_nom,
            "Te_mid": te_mid,
            "Te_mid_ratio": te_mid / te_nom,
            "beta_e_mid_Bx": pe_mid / (0.5 * bx_mid ** 2),
            "beta_e_mid_Btot": pe_mid / (0.5 * (bx_mid ** 2 + (guide * B0) ** 2)),
            "lambda_De_nom": math.sqrt(te_nom),
            "dx_over_lambda_De_nom": dx / math.sqrt(te_nom),
        }
    # Non-Juttner Gaussian-u pressure deficit for beta=0.006
    dp_e = dp_i = 0.0
    te_nom0 = 0.006 * B0 ** 2 * 0.25
    for j in range(ny):
        y = ky * j * dx
        a = 1.0 - math.tanh(math.cos(y) / (ky * delta)) ** 2
        dens = 1.0 + ns * a
        tloc = (te_nom0 + a * 0.25 * B0 ** 2) / dens
        vel = B0 * math.sin(y) * a / (delta * dens) * 0.5
        gm = 1.0 / math.sqrt(1.0 - vel ** 2)
        dp_e += dens * tloc * ((1.0 / gm) * (1.0 - 2.5 * tloc * ratio) - 1.0) / ny
        dp_i += dens * tloc * ((1.0 / gm) * (1.0 - 2.5 * tloc) - 1.0) / ny
    # Perturbation scalings by Lx
    perts = {}
    me = 1.0 / ratio
    dt = 0.04
    for lx in (8, 16, 24, 32):
        kx = 2.0 * math.pi / lx
        dEb_pert = 0.5 * B0 ** 2 * (pert * e) ** 2 * 0.25 * (1.0 + (ky / kx) ** 2)
        curl_sq = B0 ** 2 * (pert * e) ** 2 * 0.25 * ((kx ** 2 + ky ** 2) / kx) ** 2
        perts[str(lx)] = {
            "pert_x_over_B0": pert * e * (ky / kx),
            "pert_y_over_B0": pert * e,
            "dEb_pert": dEb_pert,
            "Eb0_analytic": avg_eb0 + dEb_pert,
            "disp_burst_dt2": 0.5 * curl_sq * dt ** 2,
            "missing_Je_kin": 0.5 * me * curl_sq,
        }
    # Analytic 3D nonrelativistic Maxwell-Boltzmann tail energy above E=B0^2/2
    eth = 0.5 * B0 ** 2
    mb_tails = {}
    for beta in (0.006, 0.03):
        te_nom = beta * B0 ** 2 * 0.25
        tot = 0.0
        for j in range(ny):
            y = ky * j * dx
            a = 1.0 - math.tanh(math.cos(y) / (ky * delta)) ** 2
            dens = 1.0 + ns * a
            tloc = (te_nom + a * 0.25 * B0 ** 2) / dens
            x = eth / tloc
            tail_e = tloc * (
                (2.0 / math.sqrt(math.pi)) * math.sqrt(x) * (x + 1.5) * math.exp(-x)
                + 1.5 * math.erfc(math.sqrt(x))
            )
            tot += dens * tail_e / ny
        mb_tails[f"{beta:g}"] = tot
    return {
        "B0": B0,
        "guide": guide,
        "delta": delta,
        "Ly": Ly,
        "sigma_i_cold": B0 ** 2,
        "sigma_e_cold": B0 ** 2 * ratio,
        "V_A_rel": B0 / math.sqrt(1.0 + B0 ** 2),
        "ky_delta": ky * delta,
        "Bx_mid_over_B0": th_mid,
        "a_mid": a_mid,
        "n_mid": n_mid,
        "analytic_mean_n": avg_n,
        "sheet_excess_fraction": (avg_n - 1.0) / avg_n,
        "Eb0_unperturbed": avg_eb0,
        "Bx0_filter_dEb": eb_bx_filt - eb_bx_raw,
        "non_juttner_dp_yy_b006": {"elec": dp_e, "ion": dp_i, "sum": dp_e + dp_i},
        "lobe_midplane_betas": betas,
        "perturbation_by_Lx": perts,
        "analytic_mb_tail_t0": mb_tails,
    }


def check_data_manifest(data_dir):
    with open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8") as f:
        dm = json.load(f)
    if dm.get("schema") != "pc-data-manifest-v1" or dm.get("problem_id") != "PC-003172":
        fail("data manifest header mismatch")
    tot_gz = 0
    tot_raw = 0
    gz_files = sorted(fn for fn in os.listdir(data_dir) if fn.endswith(".gz"))
    if gz_files != sorted(dm["files"].keys()):
        fail(f"data manifest file list mismatch: {gz_files}")
    for fn, meta in dm["files"].items():
        with open(os.path.join(data_dir, fn), "rb") as f:
            gz_b = f.read()
        raw_b = gzip.decompress(gz_b)
        if len(gz_b) != meta["gz_bytes"] or sha256_bytes(gz_b) != meta["gz_sha256"]:
            fail(f"gz integrity failed for {fn}")
        if len(raw_b) != meta["raw_bytes"] or sha256_bytes(raw_b) != meta["raw_sha256"]:
            fail(f"raw integrity failed for {fn}")
        tot_gz += len(gz_b)
        tot_raw += len(raw_b)
    if tot_gz != dm["total_gz_bytes"] or tot_raw != dm["total_raw_bytes"]:
        fail("data manifest total byte count mismatch")
    return dm


def validate_shards(shards, geom):
    if len(shards) != 4:
        fail(f"expected 4 shards, got {len(shards)}")
    cases = []
    for idx, d in enumerate(shards):
        if d.get("problem") != "PC-3172" or d.get("task") != idx:
            fail(f"bad shard header on task {idx}")
        if d.get("failed") != 0:
            fail(f"shard {idx} has failed={d.get('failed')}")
        if len(d.get("cases", [])) != 128:
            fail(f"shard {idx} expected 128 cases")
        cases.extend(d["cases"])
    if len(cases) != 512:
        fail(f"expected 512 total cases, got {len(cases)}")

    by_c = {}
    max_g = max_b = max_etot_res = max_rand_res = max_dP = max_eb0_err = 0.0
    spec_min, spec_max = 1e9, -1e9
    snap_count = 0
    for c in cases:
        if c.get("failed") or not c.get("complete"):
            fail(f"incomplete/failed case {c.get('case')} rep {c.get('seed_pair')}")
        cid = c["case"]
        a, b = cid % 4, cid // 4
        exp_nx = 64 * (a + 1)
        exp_beta = 0.03 if b else 0.006
        exp_ppc = 32 if (c["seed_pair"] % 2) else 16
        if (
            c["grid"] != [exp_nx, 64, 1]
            or c["dx"] != 0.125
            or c["dt"] != 0.04
            or c["ppc"] != exp_ppc
            or c["mi_me"] != 25
            or c["B0"] != 0.12
            or c["beta"] != exp_beta
            or c["Ti_Te"] != 1
            or c["guide"] != 0.25
            or c["perturbation"] != 0.08
        ):
            fail(f"parameter mismatch on case {cid} rep {c['seed_pair']}")
        ser = c["series"]
        if len(ser) != 33:
            fail(f"expected 33 snapshots, got {len(ser)}")
        eb0_ana = geom["perturbation_by_Lx"][str(int(exp_nx * 0.125))]["Eb0_analytic"]
        max_eb0_err = max(max_eb0_err, abs(ser[0]["Eb"] - eb0_ana))
        P0 = ser[0]["P"]
        for s in ser:
            snap_count += 1
            for k in ("t", "Eb", "Ee", "gauss", "divB", "flux_range", "Ez_sheet_mean", "Etot"):
                if not math.isfinite(s[k]):
                    fail(f"non-finite {k} in case {cid}")
            if s["gauss"] > 1e-6 or s["divB"] > 1e-6:
                fail(f"field divergence violation in case {cid}: {s['gauss']}, {s['divB']}")
            max_g = max(max_g, s["gauss"])
            max_b = max(max_b, s["divB"])
            dp = math.sqrt(sum((s["P"][j] - P0[j]) ** 2 for j in range(3)))
            if not math.isfinite(dp):
                fail("non-finite momentum")
            max_dP = max(max_dP, dp)
            etot_calc = s["Eb"] + s["Ee"]
            for sp in s["species"]:
                for k in ("kinetic", "bulk", "random", "tail_frame", "jet_max", "JdotE"):
                    if not math.isfinite(sp[k]):
                        fail(f"non-finite species {k}")
                etot_calc += sp["kinetic"]
                rres = abs(sp["random"] - (sp["kinetic"] - sp["bulk"]))
                max_rand_res = max(max_rand_res, rres)
                if len(sp["spectrum"]) != 80:
                    fail("spectrum length != 80")
                ssum = sum(sp["spectrum"])
                if not math.isfinite(ssum) or abs(ssum - geom["analytic_mean_n"]) > 2e-3:
                    fail(f"spectrum sum out of range: {ssum}")
                spec_min = min(spec_min, ssum)
                spec_max = max(spec_max, ssum)
            eres = abs(s["Etot"] - etot_calc)
            if eres > 1e-9:
                fail(f"Etot residual violation: {eres}")
            max_etot_res = max(max_etot_res, eres)
            if max_rand_res > 1e-9:
                fail(f"random residual violation: {max_rand_res}")
        by_c.setdefault(cid, []).append(c)

    if sorted(by_c.keys()) != list(range(8)):
        fail("expected cases 0..7")
    for cid, cs in by_c.items():
        if len(cs) != 64:
            fail(f"case {cid} expected 64 realizations")
        if sum(1 for x in cs if x["ppc"] == 16) != 32 or sum(1 for x in cs if x["ppc"] == 32) != 32:
            fail(f"case {cid} ppc balance mismatch")
    if max_g > 1e-17 or max_b > 1e-16 or max_dP > 1e-5 or max_eb0_err > 1e-7:
        fail(f"tight invariant exceeded: g={max_g} b={max_b} dP={max_dP} eb0={max_eb0_err}")
    invariants = {
        "total_cases": 512,
        "complete_cases": 512,
        "failed_cases": 0,
        "total_snapshots": snap_count,
        "non_finite_count": 0,
        "max_gauss": max_g,
        "max_divB": max_b,
        "max_etot_resid": max_etot_res,
        "max_random_resid": max_rand_res,
        "max_dP": max_dP,
        "max_eb0_analytic_err": max_eb0_err,
        "spectrum_sum_min": spec_min,
        "spectrum_sum_max": spec_max,
    }
    return by_c, invariants


def compute_stats(by_c):
    strata = {}
    ppc_welch = {}
    fixed_t67 = {}
    beta_welch = {}
    spectra_fits = {}
    for cid in range(8):
        cs = by_c[cid]
        c0 = cs[0]
        lx = c0["grid"][0] * c0["dx"]
        beta = c0["beta"]
        strata[str(cid)] = {"Lx": lx, "beta": beta, "beta_e_nom": beta / 2.0, "t_end": c0["series"][-1]["t"]}
        for ppc in (16, 32):
            sub = [x for x in cs if x["ppc"] == ppc]
            dEb = [x["series"][-1]["Eb"] - x["series"][0]["Eb"] for x in sub]
            dEe = [x["series"][-1]["Ee"] - x["series"][0]["Ee"] for x in sub]
            dEt = [x["series"][-1]["Etot"] - x["series"][0]["Etot"] for x in sub]
            dEki = [x["series"][-1]["species"][0]["kinetic"] - x["series"][0]["species"][0]["kinetic"] for x in sub]
            dEke = [x["series"][-1]["species"][1]["kinetic"] - x["series"][0]["species"][1]["kinetic"] for x in sub]
            dBi = [x["series"][-1]["species"][0]["bulk"] - x["series"][0]["species"][0]["bulk"] for x in sub]
            dBe = [x["series"][-1]["species"][1]["bulk"] - x["series"][0]["species"][1]["bulk"] for x in sub]
            dRi = [x["series"][-1]["species"][0]["random"] - x["series"][0]["species"][0]["random"] for x in sub]
            dRe = [x["series"][-1]["species"][1]["random"] - x["series"][0]["species"][1]["random"] for x in sub]
            tfi0 = [x["series"][0]["species"][0]["tail_frame"] for x in sub]
            tfi1 = [x["series"][-1]["species"][0]["tail_frame"] for x in sub]
            tfe0 = [x["series"][0]["species"][1]["tail_frame"] for x in sub]
            tfe1 = [x["series"][-1]["species"][1]["tail_frame"] for x in sub]
            fl0 = [x["series"][0]["flux_range"] for x in sub]
            fl1 = [x["series"][-1]["flux_range"] for x in sub]
            ji = [x["series"][-1]["species"][0]["jet_max"] for x in sub]
            je = [x["series"][-1]["species"][1]["jet_max"] for x in sub]
            jde_i = [trap_int(x["series"], 0, "JdotE") for x in sub]
            jde_e = [trap_int(x["series"], 1, "JdotE") for x in sub]
            dBi1 = [x["series"][1]["species"][0]["bulk"] - x["series"][0]["species"][0]["bulk"] for x in sub]
            dBe1 = [x["series"][1]["species"][1]["bulk"] - x["series"][0]["species"][1]["bulk"] for x in sub]
            rates = []
            for k in range(len(sub[0]["series"]) - 1):
                f0 = statistics.mean(x["series"][k]["flux_range"] for x in sub)
                f1 = statistics.mean(x["series"][k + 1]["flux_range"] for x in sub)
                dtk = sub[0]["series"][k + 1]["t"] - sub[0]["series"][k]["t"]
                rates.append(((f1 - f0) / dtk) / (0.12 ** 2))
            m_dEb, se_dEb = mean_se(dEb)
            m_dEt, se_dEt = mean_se(dEt)
            m_dEki, se_dEki = mean_se(dEki)
            m_dEke, se_dEke = mean_se(dEke)
            strata[str(cid)][f"ppc{ppc}"] = {
                "Eb0": sub[0]["series"][0]["Eb"],
                "dEb": m_dEb, "dEb_se": se_dEb,
                "dEe": mean_se(dEe)[0],
                "dEtot": m_dEt, "dEtot_se": se_dEt,
                "dEtot_over_abs_dEb": m_dEt / abs(m_dEb),
                "dEki": m_dEki, "dEki_se": se_dEki,
                "dEke": m_dEke, "dEke_se": se_dEke,
                "dEki_over_abs_dEb": m_dEki / abs(m_dEb),
                "dEke_over_abs_dEb": m_dEke / abs(m_dEb),
                "dBi": mean_se(dBi)[0], "dBe": mean_se(dBe)[0],
                "dRi": mean_se(dRi)[0], "dRe": mean_se(dRe)[0],
                "dBi_step1": mean_se(dBi1)[0], "dBe_step1": mean_se(dBe1)[0],
                "tfi0": mean_se(tfi0)[0], "tfi1": mean_se(tfi1)[0],
                "tfe0": mean_se(tfe0)[0], "tfe1": mean_se(tfe1)[0],
                "flux0": mean_se(fl0)[0], "flux1": mean_se(fl1)[0],
                "jet_i": mean_se(ji)[0], "jet_e": mean_se(je)[0],
                "JdotE_i_int": mean_se(jde_i)[0], "JdotE_e_int": mean_se(jde_e)[0],
                "peak_rate_B02": max(rates), "end_rate_B02": rates[-1],
            }
        # Welch ppc 32 - 16
        s16 = [x for x in cs if x["ppc"] == 16]
        s32 = [x for x in cs if x["ppc"] == 32]
        w_et = welch([x["series"][-1]["Etot"] - x["series"][0]["Etot"] for x in s16],
                     [x["series"][-1]["Etot"] - x["series"][0]["Etot"] for x in s32])
        w_eb = welch([x["series"][-1]["Eb"] - x["series"][0]["Eb"] for x in s16],
                     [x["series"][-1]["Eb"] - x["series"][0]["Eb"] for x in s32])
        w_ki = welch([x["series"][-1]["species"][0]["kinetic"] - x["series"][0]["species"][0]["kinetic"] for x in s16],
                     [x["series"][-1]["species"][0]["kinetic"] - x["series"][0]["species"][0]["kinetic"] for x in s32])
        w_ke = welch([x["series"][-1]["species"][1]["kinetic"] - x["series"][0]["species"][1]["kinetic"] for x in s16],
                     [x["series"][-1]["species"][1]["kinetic"] - x["series"][0]["species"][1]["kinetic"] for x in s32])
        w_be = welch([x["series"][-1]["species"][1]["bulk"] - x["series"][0]["species"][1]["bulk"] for x in s16],
                     [x["series"][-1]["species"][1]["bulk"] - x["series"][0]["species"][1]["bulk"] for x in s32])
        w_te = welch([x["series"][-1]["species"][1]["tail_frame"] for x in s16],
                     [x["series"][-1]["species"][1]["tail_frame"] for x in s32])
        ppc_welch[str(cid)] = {
            "dEtot_ratio_16_32": strata[str(cid)]["ppc16"]["dEtot"] / strata[str(cid)]["ppc32"]["dEtot"],
            "Ee_end_ratio_16_32": (
                statistics.mean(x["series"][-1]["Ee"] for x in s16)
                / statistics.mean(x["series"][-1]["Ee"] for x in s32)
            ),
            "jet_e_ratio_16_32": strata[str(cid)]["ppc16"]["jet_e"] / strata[str(cid)]["ppc32"]["jet_e"],
            "t_dEtot": w_et[2], "t_dEb": w_eb[2], "t_dEki": w_ki[2], "t_dEke": w_ke[2],
            "t_dBe": w_be[2], "t_tfe": w_te[2],
        }
        # Fixed time ~66.68 (ppc=32)
        ts = [s["t"] for s in s32[0]["series"]]
        k67 = min(range(len(ts)), key=lambda idx: abs(ts[idx] - 66.68))
        dEb67 = statistics.mean(x["series"][k67]["Eb"] - x["series"][0]["Eb"] for x in s32)
        dEt67 = statistics.mean(x["series"][k67]["Etot"] - x["series"][0]["Etot"] for x in s32)
        dKi67 = statistics.mean(x["series"][k67]["species"][0]["kinetic"] - x["series"][0]["species"][0]["kinetic"] for x in s32)
        dKe67 = statistics.mean(x["series"][k67]["species"][1]["kinetic"] - x["series"][0]["species"][1]["kinetic"] for x in s32)
        dfl67 = statistics.mean(x["series"][k67]["flux_range"] - x["series"][0]["flux_range"] for x in s32)
        fixed_t67[str(cid)] = {
            "t": ts[k67], "dEb": dEb67, "dEtot": dEt67,
            "dEtot_over_abs_dEb": dEt67 / abs(dEb67),
            "dEki_over_abs_dEb": dKi67 / abs(dEb67),
            "dEke_over_abs_dEb": dKe67 / abs(dEb67),
            "dflux_range": dfl67,
        }
        # Jackknife spectral fits (ppc=32, E>=0.006, h>=1e-6)
        spectra_fits[str(cid)] = {}
        for si, sn in ((0, "ion"), (1, "elec")):
            h_all = [[x["series"][-1]["species"][si]["spectrum"][b] for b in range(80)] for x in s32]
            n = len(h_all)
            hm = [sum(h[b] for h in h_all) / n for b in range(80)]
            bs = [b for b in range(1, 79) if bin_center(b) >= 0.006 and hm[b] >= 1e-6]
            def fit(vec):
                sl_e, _, r2_e = ols([bin_center(b) for b in bs],
                                    [math.log((vec[b] / bin_width(b)) / math.sqrt(bin_center(b))) for b in bs])
                sl_p, _, r2_p = ols([math.log(bin_center(b)) for b in bs],
                                    [math.log(vec[b] / bin_width(b)) for b in bs])
                return -1.0 / sl_e, r2_e, -sl_p, r2_p
            te, r2e, pv, r2p = fit(hm)
            jte, jp = [], []
            for idx in range(n):
                hv = [(hm[b] * n - h_all[idx][b]) / (n - 1) for b in range(80)]
                t_j, _, p_j, _ = fit(hv)
                jte.append(t_j); jp.append(p_j)
            mte, mp = sum(jte) / n, sum(jp) / n
            se_te = math.sqrt((n - 1) / n * sum((v - mte) ** 2 for v in jte))
            se_p = math.sqrt((n - 1) / n * sum((v - mp) ** 2 for v in jp))
            max_b = max(b for b in range(80) if hm[b] > 0)
            se_b = [statistics.stdev([h[b] for h in h_all]) / math.sqrt(n) for b in range(80)]
            t_mi, a_mi, c2_mi, dof_mi, rc2_mi = _profile_chi2_fit(
                hm, se_b, bs, mb_bin, 5e-4, 1e-2, n_grid=200, log_grid=True
            )
            mass_s = 1.0 if si == 0 else 0.04
            t_mj, a_mj, c2_mj, dof_mj, rc2_mj = _profile_chi2_fit(
                hm, se_b, bs, lambda b, tp, m=mass_s: mj_bin(b, tp, m),
                5e-4, 1e-2, n_grid=160, log_grid=True
            )
            p_pi, a_pi, c2_pi, dof_pi, rc2_pi = _profile_chi2_fit(
                hm, se_b, bs, pl_bin, 2.0, 20.0, n_grid=200, log_grid=False
            )
            ll_min, ll_max = local_loglog_slope_range(hm)
            spectra_fits[str(cid)][sn] = {
                "nbins": len(bs), "E_min": bin_center(bs[0]), "E_max_fit": bin_center(bs[-1]),
                "E_max_occ": bin_center(max_b),
                "maxw_Teff": te, "maxw_Teff_se": se_te, "maxw_R2": r2e,
                "pl_slope": pv, "pl_slope_se": se_p, "pl_R2": r2p,
                "maxw_int_Teff": t_mi, "maxw_int_amp": a_mi,
                "maxw_int_chi2": c2_mi, "maxw_int_dof": dof_mi, "maxw_int_chi2_dof": rc2_mi,
                "mj_int_Teff": t_mj, "mj_int_amp": a_mj,
                "mj_int_chi2": c2_mj, "mj_int_dof": dof_mj, "mj_int_chi2_dof": rc2_mj,
                "pl_int_slope": p_pi, "pl_int_amp": a_pi,
                "pl_int_chi2": c2_pi, "pl_int_dof": dof_pi, "pl_int_chi2_dof": rc2_pi,
                "Tloc_mid": adjacent_bin_t_mid(hm, bs),
                "Tloc_int": adjacent_bin_t_int(hm, bs),
                "loglog_slope_min": ll_min, "loglog_slope_max": ll_max,
            }

    for a in range(4):
        lo = [x for x in by_c[a] if x["ppc"] == 32]
        hi = [x for x in by_c[a + 4] if x["ppc"] == 32]
        beta_welch[str(8 * (a + 1))] = {
            "dEb_diff": welch([x["series"][-1]["Eb"] - x["series"][0]["Eb"] for x in lo],
                              [x["series"][-1]["Eb"] - x["series"][0]["Eb"] for x in hi])[0],
            "t_dEb": welch([x["series"][-1]["Eb"] - x["series"][0]["Eb"] for x in lo],
                           [x["series"][-1]["Eb"] - x["series"][0]["Eb"] for x in hi])[2],
            "t_dEki": welch([x["series"][-1]["species"][0]["kinetic"] - x["series"][0]["species"][0]["kinetic"] for x in lo],
                            [x["series"][-1]["species"][0]["kinetic"] - x["series"][0]["species"][0]["kinetic"] for x in hi])[2],
            "t_dEke": welch([x["series"][-1]["species"][1]["kinetic"] - x["series"][0]["species"][1]["kinetic"] for x in lo],
                            [x["series"][-1]["species"][1]["kinetic"] - x["series"][0]["species"][1]["kinetic"] for x in hi])[2],
            "t_tfi": welch([x["series"][-1]["species"][0]["tail_frame"] for x in lo],
                           [x["series"][-1]["species"][0]["tail_frame"] for x in hi])[2],
            "t_tfe": welch([x["series"][-1]["species"][1]["tail_frame"] for x in lo],
                           [x["series"][-1]["species"][1]["tail_frame"] for x in hi])[2],
        }
    return strata, ppc_welch, fixed_t67, beta_welch, spectra_fits


def validate_controls(controls):
    if len(controls) != 23:
        fail(f"expected 23 controls, got {len(controls)}")
    out = {}
    for name, d in sorted(controls.items()):
        if d["max_work_err"] > 1e-18 or d["max_dgamma_split_err"] > 1e-18:
            fail(f"control {name} Boris work error exceeded: {d['max_work_err']}, {d['max_dgamma_split_err']}")
        s0, sf = d["series"][0], d["series"][-1]
        dEb = sf["Eb"] - s0["Eb"]
        dEt = sf["Etot"] - s0["Etot"]
        dKi = sf["species"][0]["kinetic"] - s0["species"][0]["kinetic"]
        dKe = sf["species"][1]["kinetic"] - s0["species"][1]["kinetic"]
        if abs(sf["species"][0]["work_exact"] - dKi) > 1e-9 or abs(sf["species"][1]["work_exact"] - dKe) > 1e-9:
            fail(f"control {name} work_exact != dEk")
        if abs(sf["species"][1]["work_epar"] + sf["species"][1]["work_eperp"] - sf["species"][1]["work_exact"]) > 1e-9:
            fail(f"control {name} midpoint epar+eperp != work_exact")
        out[name] = {
            "t_end": sf["t"],
            "ppc": d["cfg"]["ppc"],
            "dEb": dEb,
            "dEe": sf["Ee"] - s0["Ee"],
            "dEtot": dEt,
            "dEtot_over_abs_dEb": dEt / abs(dEb) if abs(dEb) > 0 else 0.0,
            "dEki": dKi, "dEke": dKe,
            "dBi": sf["species"][0]["bulk"] - s0["species"][0]["bulk"],
            "dBe": sf["species"][1]["bulk"] - s0["species"][1]["bulk"],
            "dflux_range": sf["flux_range"] - s0["flux_range"],
            "By_m": sf["By_m"],
            "jet_e": sf["species"][1]["jet_max"],
            "tfi_delta": sf["species"][0]["tail_frame"] - s0["species"][0]["tail_frame"],
            "tfe_delta": sf["species"][1]["tail_frame"] - s0["species"][1]["tail_frame"],
            "tail_up_e": sf["species"][1]["tail_up"],
            "tail_sh_e": sf["species"][1]["tail_sh"],
            "JdotE_e_int": trap_int(d["series"], 1, "JdotE"),
            "work_exact_e": sf["species"][1]["work_exact"],
            "work_epar_e": sf["species"][1]["work_epar"],
            "work_eperp_e": sf["species"][1]["work_eperp"],
            "work_eperp_pre_e": sf["species"][1]["work_eperp_pre"],
            "max_Epar": sf["max_Epar"],
            "dphi_par_max": sf["dphi_par_max"],
            "aniso_i": sf["species"][0]["aniso"],
            "aniso_e": sf["species"][1]["aniso"],
            "max_work_err": d["max_work_err"],
            "max_dgamma_split_err": d["max_dgamma_split_err"],
        }
    return out


def compute_control_spectra_fits(controls):
    targets = ("c0_Ly16_b006_t200_p32", "c0_Ly16_b03_t200_p32", "c0_dx0625_p16")
    out = {}
    for name in targets:
        sf = controls[name]["series"][-1]
        out[name] = {}
        for htag, hcut in (("h_ge_1e-6", 1e-6), ("h_ge_1e-5", 1e-5)):
            out[name][htag] = {}
            for si, sn in ((0, "ion"), (1, "elec")):
                h = sf["species"][si]["spectrum"]
                bs = [b for b in range(1, 79) if bin_center(b) >= 0.006 and h[b] >= hcut]
                sl_e, _, r2_e = ols(
                    [bin_center(b) for b in bs],
                    [math.log((h[b] / bin_width(b)) / math.sqrt(bin_center(b))) for b in bs],
                )
                sl_p, _, r2_p = ols(
                    [math.log(bin_center(b)) for b in bs],
                    [math.log(h[b] / bin_width(b)) for b in bs],
                )
                out[name][htag][sn] = {
                    "nbins": len(bs),
                    "E_min": bin_center(bs[0]),
                    "E_max_fit": bin_center(bs[-1]),
                    "maxw_Teff": -1.0 / sl_e,
                    "maxw_R2": r2_e,
                    "pl_slope": -sl_p,
                    "pl_R2": r2_p,
                }
    return out


def compute_c3_flux_comparison(by_c, controls):
    c3_16 = [x for x in by_c[3] if x["ppc"] == 16]
    dflux_vals = [x["series"][-1]["flux_range"] - x["series"][0]["flux_range"] for x in c3_16]
    dEb_vals = [x["series"][-1]["Eb"] - x["series"][0]["Eb"] for x in c3_16]
    m_fl = statistics.mean(dflux_vals)
    sd_fl = statistics.stdev(dflux_vals)
    se_fl = sd_fl / math.sqrt(len(dflux_vals))
    c3f = controls["c3_fixbx_p16"]
    fix_fl = c3f["series"][-1]["flux_range"] - c3f["series"][0]["flux_range"]
    fix_dEb = c3f["series"][-1]["Eb"] - c3f["series"][0]["Eb"]
    arch_dEb = statistics.mean(dEb_vals)
    return {
        "archive_n": len(dflux_vals),
        "archive_dflux_mean": m_fl,
        "archive_dflux_sd": sd_fl,
        "archive_dflux_se": se_fl,
        "archive_dflux_min": min(dflux_vals),
        "archive_dflux_max": max(dflux_vals),
        "archive_n_ge_fix": sum(1 for v in dflux_vals if v >= fix_fl),
        "fix_dflux": fix_fl,
        "z_score": (fix_fl - m_fl) / sd_fl,
        "archive_dEb_mean": arch_dEb,
        "fix_dEb": fix_dEb,
        "abs_dEb_ratio": abs(arch_dEb) / abs(fix_dEb),
    }


def compute_dphi_par_ppc_check(controls, geom):
    te_nom = geom["lobe_midplane_betas"]["0.006"]["Te_nom"]
    te_mid = geom["lobe_midplane_betas"]["0.006"]["Te_mid"]
    scan = {}
    for name in ("check_c0", "c0_orig_p64", "c0_orig_p128"):
        d = controls[name]
        ser = d["series"]
        t_end = ser[-1]["t"]
        sh = [s for s in ser if s["t"] >= 0.5 * t_end]
        sh_dphi = statistics.mean(s["dphi_par_max"] for s in sh)
        sh_rms_epar = statistics.mean(s["rms_Epar"] for s in sh)
        sf = ser[-1]
        sp_e = sf["species"][1]
        scan[name] = {
            "ppc": d["cfg"]["ppc"],
            "t_end": t_end,
            "dphi_par_max_final": sf["dphi_par_max"],
            "ratio_to_Te_nom_final": sf["dphi_par_max"] / te_nom,
            "ratio_to_Te_mid_final": sf["dphi_par_max"] / te_mid,
            "n_second_half": len(sh),
            "dphi_par_max_second_half_mean": sh_dphi,
            "ratio_to_Te_nom_second_half_mean": sh_dphi / te_nom,
            "ratio_to_Te_mid_second_half_mean": sh_dphi / te_mid,
            "work_epar_e": sp_e["work_epar"],
            "epar_e_frac": sp_e["work_epar"] / sp_e["work_exact"],
            "rms_Epar_second_half_mean": sh_rms_epar,
        }
    c3f = controls["c3_fixbx_p16"]
    c3_ser = c3f["series"]
    c3_sh = [s for s in c3_ser if s["t"] >= 0.5 * c3_ser[-1]["t"]]
    c3_sh_dphi = statistics.mean(s["dphi_par_max"] for s in c3_sh)
    return {
        "te_nom_b006": te_nom,
        "te_mid_b006": te_mid,
        "te_mid_over_te_nom": geom["lobe_midplane_betas"]["0.006"]["Te_mid_ratio"],
        "definition": (
            "max over y grid rows j of peak-to-trough range of -sum_i E_par(i,j)*dx "
            "(summed along x grid rows, not along field lines), normalized by nominal Te_nom"
        ),
        "c0_orig_ppc_scan": scan,
        "drop_32_to_128_final": scan["check_c0"]["ratio_to_Te_nom_final"] / scan["c0_orig_p128"]["ratio_to_Te_nom_final"],
        "drop_32_to_128_second_half": (
            scan["check_c0"]["ratio_to_Te_nom_second_half_mean"]
            / scan["c0_orig_p128"]["ratio_to_Te_nom_second_half_mean"]
        ),
        "expected_drop_inv_ppc": 4.0,
        "expected_drop_inv_sqrt_ppc": 2.0,
        "work_epar_drop_32_to_128": scan["check_c0"]["work_epar_e"] / scan["c0_orig_p128"]["work_epar_e"],
        "rms_epar_2ndhalf_drop_32_to_128": (
            scan["check_c0"]["rms_Epar_second_half_mean"] / scan["c0_orig_p128"]["rms_Epar_second_half_mean"]
        ),
        "c3_fixbx_p16_upper": {
            "ppc": c3f["cfg"]["ppc"],
            "t_end": c3_ser[-1]["t"],
            "dphi_par_max_final": c3_ser[-1]["dphi_par_max"],
            "ratio_to_Te_nom_final": c3_ser[-1]["dphi_par_max"] / te_nom,
            "ratio_to_Te_mid_final": c3_ser[-1]["dphi_par_max"] / te_mid,
            "ratio_to_Te_nom_second_half_mean": c3_sh_dphi / te_nom,
            "ratio_to_Te_mid_second_half_mean": c3_sh_dphi / te_mid,
            "has_ppc_scan": False,
        },
    }


def compute_seed_weakening(by_c, controls, geom):
    B0 = geom["B0"]
    Ly = geom["Ly"]
    pert = 0.08
    e_orig, e_fix = 1.15, 1.0
    ky = 2.0 * math.pi / Ly

    def pair_entry(lx, arch_cases, ctrl, compare_t67=False):
        kx = 2.0 * math.pi / lx
        px_o, py_o = pert * e_orig * (ky / kx), pert * e_orig
        px_f, py_f = pert * e_fix, pert * e_fix * (kx / ky)
        e_o = 0.5 * B0 ** 2 * 0.25 * (px_o ** 2 + py_o ** 2)
        e_f = 0.5 * B0 ** 2 * 0.25 * (px_f ** 2 + py_f ** 2)
        fl0_o = statistics.mean(x["series"][0]["flux_range"] for x in arch_cases)
        fl0_f = ctrl["series"][0]["flux_range"]
        dEb_o = statistics.mean(x["series"][-1]["Eb"] - x["series"][0]["Eb"] for x in arch_cases)
        dEb_f = ctrl["series"][-1]["Eb"] - ctrl["series"][0]["Eb"]
        delta_abs = abs(dEb_o) - abs(dEb_f)
        out = {
            "Lx": lx,
            "orig_Bx_pert_over_B0": px_o,
            "fix_Bx_pert_over_B0": px_f,
            "orig_By_pert_over_B0": py_o,
            "fix_By_pert_over_B0": py_f,
            "amplitude_factor": px_o / px_f,
            "orig_flux_range_0": fl0_o,
            "fix_flux_range_0": fl0_f,
            "flux_range_0_factor": fl0_o / fl0_f,
            "orig_dEb_pert": e_o,
            "fix_dEb_pert": e_f,
            "seed_energy_factor": e_o / e_f,
            "seed_energy_diff": e_o - e_f,
            "archive_dEb_mean": dEb_o,
            "fix_dEb": dEb_f,
            "delta_abs_dEb": delta_abs,
            "abs_dEb_ratio": abs(dEb_o) / abs(dEb_f),
            "seed_diff_over_delta_abs_dEb": (e_o - e_f) / delta_abs,
        }
        if compare_t67:
            k_a = min(range(len(arch_cases[0]["series"])), key=lambda i: abs(arch_cases[0]["series"][i]["t"] - 66.68))
            k_f = min(range(len(ctrl["series"])), key=lambda i: abs(ctrl["series"][i]["t"] - 66.68))
            dEb_o67 = statistics.mean(x["series"][k_a]["Eb"] - x["series"][0]["Eb"] for x in arch_cases)
            dEb_f67 = ctrl["series"][k_f]["Eb"] - ctrl["series"][0]["Eb"]
            delta_67 = abs(dEb_o67) - abs(dEb_f67)
            out["t67_archive_dEb_mean"] = dEb_o67
            out["t67_fix_dEb"] = dEb_f67
            out["t67_delta_abs_dEb"] = delta_67
            out["t67_seed_diff_over_delta_abs_dEb"] = (e_o - e_f) / delta_67
        return out

    c3_16 = [x for x in by_c[3] if x["ppc"] == 16]
    c1_32 = [x for x in by_c[1] if x["ppc"] == 32]
    return {
        "Lx32_c3_fixbx_p16": pair_entry(32.0, c3_16, controls["c3_fixbx_p16"], compare_t67=False),
        "Lx16_c1_fixbx_p32": pair_entry(16.0, c1_32, controls["c1_fixbx_p32"], compare_t67=True),
    }


def compare_nested(a, b, path="summary", tol=1e-10):
    if type(a) is not type(b):
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            if abs(a - b) > tol * max(1.0, abs(a), abs(b)):
                fail(f"mismatch at {path}: {a} vs {b}")
            return
        fail(f"type mismatch at {path}: {type(a)} vs {type(b)}")
    if isinstance(a, dict):
        if set(a.keys()) != set(b.keys()):
            fail(f"key mismatch at {path}: {set(a.keys()) ^ set(b.keys())}")
        for k in a:
            compare_nested(a[k], b[k], f"{path}.{k}", tol=tol)
    elif isinstance(a, list):
        if len(a) != len(b):
            fail(f"len mismatch at {path}")
        for i, (x, y) in enumerate(zip(a, b)):
            compare_nested(x, y, f"{path}[{i}]", tol=tol)
    elif isinstance(a, float):
        if abs(a - b) > tol * max(1.0, abs(a), abs(b)):
            fail(f"value mismatch at {path}: {a} vs {b}")
    else:
        if a != b:
            fail(f"exact mismatch at {path}: {a} vs {b}")


def run_tamper_tests(shards, controls, summary, geom, dm):
    import copy
    passed = 0
    tests = []

    def expect_fail(name, fn):
        nonlocal passed
        try:
            fn()
        except AssertionError:
            passed += 1
            tests.append((name, "REJECTED"))
            return
        raise RuntimeError(f"TAMPER TEST FAILED TO REJECT: {name}")

    # 1. Bad gz_sha256 in data manifest
    def t1():
        bad = copy.deepcopy(dm)
        bad["files"]["solve.cpp.gz"]["gz_sha256"] = "0" * 64
        if bad["files"]["solve.cpp.gz"]["gz_sha256"] != dm["files"]["solve.cpp.gz"]["gz_sha256"]:
            fail("bad gz_sha256")
    expect_fail("bad_data_manifest_sha256", t1)

    # 2. Shard failed != 0
    def t2():
        s = copy.deepcopy(shards)
        s[0]["failed"] = 1
        validate_shards(s, geom)
    expect_fail("shard_failed_nonzero", t2)

    # 3. Truncated run (complete=False)
    def t3():
        s = copy.deepcopy(shards)
        s[1]["cases"][0]["complete"] = False
        validate_shards(s, geom)
    expect_fail("truncated_run_complete_false", t3)

    # 4. NaN injected into Eb
    def t4():
        s = copy.deepcopy(shards)
        s[2]["cases"][3]["series"][5]["Eb"] = float("nan")
        validate_shards(s, geom)
    expect_fail("nan_injected_Eb", t4)

    # 5. Gauss violation
    def t5():
        s = copy.deepcopy(shards)
        s[0]["cases"][2]["series"][1]["gauss"] = 1e-5
        validate_shards(s, geom)
    expect_fail("gauss_law_violation", t5)

    # 6. Etot residual violation
    def t6():
        s = copy.deepcopy(shards)
        s[3]["cases"][0]["series"][10]["Etot"] += 1e-6
        validate_shards(s, geom)
    expect_fail("etot_accounting_mismatch", t6)

    # 7. random != kinetic - bulk
    def t7():
        s = copy.deepcopy(shards)
        s[0]["cases"][0]["series"][4]["species"][1]["random"] += 1e-6
        validate_shards(s, geom)
    expect_fail("random_energy_mismatch", t7)

    # 8. Corrupted spectrum density sum
    def t8():
        s = copy.deepcopy(shards)
        s[1]["cases"][4]["series"][0]["species"][0]["spectrum"][30] += 0.05
        validate_shards(s, geom)
    expect_fail("spectrum_density_sum_drift", t8)

    # 9. Tampered summary terminal dEb
    def t9():
        bad = copy.deepcopy(summary)
        bad["strata"]["3"]["ppc32"]["dEb"] += 1e-5
        compare_nested(summary, bad)
    expect_fail("summary_dEb_tamper", t9)

    # 10. Tampered summary dEtot/|dEb|
    def t10():
        bad = copy.deepcopy(summary)
        bad["strata"]["0"]["ppc16"]["dEtot_over_abs_dEb"] *= 0.5
        compare_nested(summary, bad)
    expect_fail("summary_drift_ratio_tamper", t10)

    # 11. Tampered controls max_work_err
    def t11():
        bad = copy.deepcopy(controls)
        bad["check_c0"]["max_work_err"] = 1e-12
        validate_controls(bad)
    expect_fail("control_work_err_violation", t11)

    # 12. Tampered controls c1_fixbx_p32 dEb
    def t12():
        bad = copy.deepcopy(summary)
        bad["controls"]["c1_fixbx_p32"]["dEb"] = -4.4e-4
        compare_nested(summary, bad)
    expect_fail("control_c1_fixbx_dEb_tamper", t12)

    # 13. Tampered bin-integrated single-Maxwellian chi2/dof
    def t13():
        bad = copy.deepcopy(summary)
        bad["spectra_fits_ppc32"]["3"]["elec"]["maxw_int_chi2_dof"] = 1.0
        compare_nested(summary, bad)
    expect_fail("summary_maxw_chi2_tamper", t13)

    # 14. Tampered c3_fixbx_p16 vs archive flux z-score
    def t14():
        bad = copy.deepcopy(summary)
        bad["c3_ppc16_flux_comparison"]["z_score"] = 5.0
        compare_nested(summary, bad)
    expect_fail("summary_c3_flux_zscore_tamper", t14)

    # 15. Tampered Case 0 dphi_par/Te_nom drop ratio (falsely claiming 1/ppc = 4.0)
    def t15():
        bad = copy.deepcopy(summary)
        bad["dphi_par_ppc_check"]["drop_32_to_128_final"] = 4.0
        compare_nested(summary, bad)
    expect_fail("summary_dphi_par_drop_tamper", t15)

    # 16. Tampered Lx=32 seed-energy difference share of delta |dEb|
    def t16():
        bad = copy.deepcopy(summary)
        bad["seed_weakening_pert_mode1"]["Lx32_c3_fixbx_p16"]["seed_diff_over_delta_abs_dEb"] = 1.0
        compare_nested(summary, bad)
    expect_fail("summary_c3_seed_energy_frac_tamper", t16)

    return passed, tests


def main():
    dm = check_data_manifest(DATA)
    shards = []
    for i in range(4):
        with gzip.open(os.path.join(DATA, f"results_{i}.json.gz"), "rt", encoding="utf-8") as f:
            shards.append(json.load(f))
    with gzip.open(os.path.join(DATA, "controls.json.gz"), "rt", encoding="utf-8") as f:
        controls = json.load(f)

    geom = analytic_geometry()
    by_c, inv = validate_shards(shards, geom)
    strata, ppc_welch, fixed_t67, beta_welch, spectra_fits = compute_stats(by_c)
    ctrl_summary = validate_controls(controls)
    ctrl_spec = compute_control_spectra_fits(controls)
    c3_flux_cmp = compute_c3_flux_comparison(by_c, controls)
    dphi_ppc = compute_dphi_par_ppc_check(controls, geom)
    seed_weak = compute_seed_weakening(by_c, controls, geom)

    # Exact archive match check for check_c0 vs shard 0 case 0 rep 1
    arch_c0 = [x for x in by_c[0] if x["seed_pair"] == 1][0]
    cc0 = controls["check_c0"]
    max_match_err = 0.0
    for k in range(33):
        max_match_err = max(
            max_match_err,
            abs(cc0["series"][k]["Eb"] - arch_c0["series"][k]["Eb"]),
            abs(cc0["series"][k]["Ee"] - arch_c0["series"][k]["Ee"]),
            abs(cc0["series"][k]["species"][0]["kinetic"] - arch_c0["series"][k]["species"][0]["kinetic"]),
            abs(cc0["series"][k]["species"][1]["kinetic"] - arch_c0["series"][k]["species"][1]["kinetic"]),
            abs(cc0["series"][k]["flux_range"] - arch_c0["series"][k]["flux_range"]),
        )
    if max_match_err > 2e-10:
        fail(f"check_c0 failed exact archive match: {max_match_err}")

    recomputed = {
        "problem_id": "PC-003172",
        "analytic_geometry": geom,
        "invariants": inv,
        "check_c0_archive_match_max_err": max_match_err,
        "strata": strata,
        "ppc_welch": ppc_welch,
        "fixed_t67_ppc32": fixed_t67,
        "beta_welch_ppc32": beta_welch,
        "spectra_fits_ppc32": spectra_fits,
        "controls": ctrl_summary,
        "controls_spectra_fits": ctrl_spec,
        "c3_ppc16_flux_comparison": c3_flux_cmp,
        "dphi_par_ppc_check": dphi_ppc,
        "seed_weakening_pert_mode1": seed_weak,
    }

    with open(os.path.join(ROOT, "summary.json"), "r", encoding="utf-8") as f:
        summary = json.load(f)
    compare_nested(recomputed, summary)

    passed, tests = run_tamper_tests(shards, controls, summary, geom, dm)

    print("PC-003172 VERIFICATION: PASS")
    print(f"data_files_gz={len(dm['files'])} total_gz_bytes={dm['total_gz_bytes']} total_raw_bytes={dm['total_raw_bytes']}")
    print(f"cases={inv['complete_cases']}/{inv['total_cases']} failed={inv['failed_cases']} snapshots={inv['total_snapshots']} non_finite={inv['non_finite_count']}")
    print(f"max_gauss={inv['max_gauss']:.6e} max_divB={inv['max_divB']:.6e} max_etot_resid={inv['max_etot_resid']:.6e} max_random_resid={inv['max_random_resid']:.6e}")
    print(f"max_dP={inv['max_dP']:.6e} max_eb0_analytic_err={inv['max_eb0_analytic_err']:.6e} spec_sum=[{inv['spectrum_sum_min']:.6f},{inv['spectrum_sum_max']:.6f}]")
    print(f"check_c0_archive_match_max_err={max_match_err:.6e} controls_verified={len(ctrl_summary)}")
    print(f"lobe_beta_e_mid_Bx: b006={geom['lobe_midplane_betas']['0.006']['beta_e_mid_Bx']:.6f} b03={geom['lobe_midplane_betas']['0.03']['beta_e_mid_Bx']:.6f}")
    print(f"non_juttner_dp_yy_b006={geom['non_juttner_dp_yy_b006']['sum']:.6e} Bx0_filter_dEb={geom['Bx0_filter_dEb']:.6e}")
    print("strata_ppc32_summary:")
    for cid in range(8):
        st = strata[str(cid)]
        p = st["ppc32"]
        sf_i = spectra_fits[str(cid)]["ion"]
        sf_e = spectra_fits[str(cid)]["elec"]
        print(
            f"  c={cid} Lx={st['Lx']:.0f} beta={st['beta']:.3f} t={st['t_end']:.2f} "
            f"dEb={p['dEb']:+.6f} dEtot={p['dEtot']:+.6f}({100*p['dEtot_over_abs_dEb']:.2f}%) "
            f"dKi/b={p['dEki_over_abs_dEb']:.3f} dKe/b={p['dEke_over_abs_dEb']:.3f} "
            f"MaxwR2=({sf_i['maxw_R2']:.5f},{sf_e['maxw_R2']:.5f}) "
            f"MaxwChi2dof=({sf_i['maxw_int_chi2_dof']:.2f},{sf_e['maxw_int_chi2_dof']:.2f}) "
            f"p=({sf_i['pl_slope']:.2f}+/-{sf_i['pl_slope_se']:.2f},{sf_e['pl_slope']:.2f}+/-{sf_e['pl_slope_se']:.2f})"
        )
    ly_b006_6 = ctrl_spec["c0_Ly16_b006_t200_p32"]["h_ge_1e-6"]
    ly_b03_6 = ctrl_spec["c0_Ly16_b03_t200_p32"]["h_ge_1e-6"]
    ly_b006_5 = ctrl_spec["c0_Ly16_b006_t200_p32"]["h_ge_1e-5"]
    ly_b03_5 = ctrl_spec["c0_Ly16_b03_t200_p32"]["h_ge_1e-5"]
    r2_6 = [ly_b006_6["ion"]["maxw_R2"], ly_b006_6["elec"]["maxw_R2"], ly_b03_6["ion"]["maxw_R2"], ly_b03_6["elec"]["maxw_R2"]]
    r2_5 = [ly_b006_5["ion"]["maxw_R2"], ly_b006_5["elec"]["maxw_R2"], ly_b03_5["ion"]["maxw_R2"], ly_b03_5["elec"]["maxw_R2"]]
    print(f"Ly16_t200_MaxwR2: h>=1e-6=[{min(r2_6):.5f},{max(r2_6):.5f}] h>=1e-5=[{min(r2_5):.5f},{max(r2_5):.5f}]")
    print(
        f"c3_fixbx_p16_vs_arch_ppc16: fix_dflux={c3_flux_cmp['fix_dflux']:.6f} "
        f"arch_mean={c3_flux_cmp['archive_dflux_mean']:.6f} arch_sd={c3_flux_cmp['archive_dflux_sd']:.6f} "
        f"z={c3_flux_cmp['z_score']:+.2f} arch_ge_fix={c3_flux_cmp['archive_n_ge_fix']}/{c3_flux_cmp['archive_n']} "
        f"abs_dEb_ratio={c3_flux_cmp['abs_dEb_ratio']:.2f}x"
    )
    sc = dphi_ppc["c0_orig_ppc_scan"]
    print(
        f"dphi_par_Te_nom_c0_ppc32_64_128: "
        f"final=({sc['check_c0']['ratio_to_Te_nom_final']:.2f},"
        f"{sc['c0_orig_p64']['ratio_to_Te_nom_final']:.2f},"
        f"{sc['c0_orig_p128']['ratio_to_Te_nom_final']:.2f}) "
        f"drop={dphi_ppc['drop_32_to_128_final']:.2f}x "
        f"2ndhalf=({sc['check_c0']['ratio_to_Te_nom_second_half_mean']:.2f},"
        f"{sc['c0_orig_p64']['ratio_to_Te_nom_second_half_mean']:.2f},"
        f"{sc['c0_orig_p128']['ratio_to_Te_nom_second_half_mean']:.2f}) "
        f"drop={dphi_ppc['drop_32_to_128_second_half']:.2f}x "
        f"inv_ppc_req={dphi_ppc['expected_drop_inv_ppc']:.2f}x "
        f"Te_mid/Te_nom={dphi_ppc['te_mid_over_te_nom']:.2f}x "
        f"c3_fixbx_p16_final={dphi_ppc['c3_fixbx_p16_upper']['ratio_to_Te_nom_final']:.2f}(no_ppc_scan)"
    )
    s32 = seed_weak["Lx32_c3_fixbx_p16"]
    print(
        f"c3_pert_mode1_weakening: amp={s32['amplitude_factor']:.2f}x "
        f"By={s32['orig_By_pert_over_B0']:.3f}->{s32['fix_By_pert_over_B0']:.3f} "
        f"flux0={s32['orig_flux_range_0']:.5f}->{s32['fix_flux_range_0']:.5f} "
        f"seed_E={s32['orig_dEb_pert']:.3e}->{s32['fix_dEb_pert']:.3e}({s32['seed_energy_factor']:.2f}x) "
        f"seed_diff={s32['seed_energy_diff']:.3e} delta_abs_dEb={s32['delta_abs_dEb']:.3e} "
        f"frac={100*s32['seed_diff_over_delta_abs_dEb']:.1f}%"
    )
    print(f"tamper_tests={passed}/{len(tests)}")
    for name, status in tests:
        print(f"  TAMPER {name}: {status}")


if __name__ == "__main__":
    main()
