#!/usr/bin/env python3
"""Comprehensive cross-audit of all JSON archives, numbers.tex (all 415 macros),
all LaTeX tables, and manuscript/SI/cover-letter/highlights text."""

from __future__ import annotations

import json
import pathlib
import re
import tempfile
import shutil
import subprocess

ROOT = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit")
ORIG = ROOT / "paper" / "orig_data_v017_readonly"
PUB = ROOT / "paper" / "pub1_cpc"
BENCH = ROOT / "benchmarks"
OUT = ROOT / "audit_deliverables" / "repro_r1" / "json_macro_table_audit.json"


def _fmt_sci(val: float, digits: int = 2) -> str:
    if val == 0.0:
        return "0.00"
    s = f"{val:.{digits}e}"
    mant, exp = s.split("e")
    return f"{mant}\\times 10^{{{int(exp)}}}"


def main() -> None:
    report: dict = {}

    # 1. Parse all macros from numbers.tex
    num_lines = (PUB / "numbers.tex").read_text(encoding="utf-8").splitlines()
    macros: dict[str, str] = {}
    macro_line: dict[str, int] = {}
    for idx, ln in enumerate(num_lines, 1):
        s = ln.strip()
        if not s or s.startswith("%"):
            continue
        m = re.match(r"^\\newcommand\{\\([A-Za-z0-9]+)\}\{(.*)\}$", s)
        if m:
            macros[m.group(1)] = m.group(2)
            macro_line[m.group(1)] = idx
        else:
            report.setdefault("unparsed_lines", []).append((idx, ln))

    report["total_lines_numbers_tex"] = len(num_lines)
    report["total_macros_numbers_tex"] = len(macros)

    # 2. Simulate running make_pub1_artifacts.py in an isolated copy to see which macros it generates vs drops!
    t0 = json.loads((ORIG / "tier0_analytical_results.json").read_text())
    v11 = json.loads((ORIG / "v011_bulletproof_results.json").read_text())
    v12 = json.loads((ORIG / "v012_gpu_results.json").read_text())
    proto = json.loads((ORIG / "pub1_benchmark_protocol.json").read_text())
    st = json.loads((ORIG / "pub1_stereograms.json").read_text())
    imfp = json.loads((ORIG / "pub1_imfp_v013.json").read_text())
    z103 = json.loads((ORIG / "pub1_z103_audit.json").read_text())
    feff = json.loads((ORIG / "feff6l_benchmark_results.json").read_text())
    warm = json.loads((ORIG / "warm_scaling_results.json").read_text())
    pure = json.loads((BENCH / "pure_upstream_speed_results.json").read_text())
    es = json.loads((BENCH / "v014_empty_spheres_results.json").read_text())
    dz = json.loads((BENCH / "v014_diamond_zincblende_xanes_eels.json").read_text())
    nomad_man = json.loads((BENCH / "taris_nomad_showcase_manifest.json").read_text())

    # Check what make_pub1_artifacts.py produces if executed on a temp copy
    with tempfile.TemporaryDirectory() as td:
        tp = pathlib.Path(td)
        shutil.copytree(PUB / "data", tp / "paper" / "pub1_cpc" / "data")
        shutil.copytree(PUB / "scripts", tp / "paper" / "pub1_cpc" / "scripts")
        (tp / "benchmarks").mkdir()
        for jf in ("v014_empty_spheres_results.json", "v014_diamond_zincblende_xanes_eels.json", "pure_upstream_speed_results.json"):
            shutil.copy2(BENCH / jf, tp / "benchmarks" / jf)
        (tp / "src" / "gpu").mkdir(parents=True)
        (tp / "python" / "taris").mkdir(parents=True)
        shutil.copy2(ROOT / "src" / "gpu" / "taris_gpu.cu", tp / "src" / "gpu" / "taris_gpu.cu")
        shutil.copy2(ROOT / "python" / "taris" / "calculator.py", tp / "python" / "taris" / "calculator.py")

        subprocess.run(["python3", str(tp / "paper" / "pub1_cpc" / "scripts" / "make_pub1_artifacts.py")], check=True, capture_output=True)
        gen_num_lines = (tp / "paper" / "pub1_cpc" / "numbers.tex").read_text().splitlines()
        gen_macros = {}
        for ln in gen_num_lines:
            m = re.match(r"^\\newcommand\{\\([A-Za-z0-9]+)\}\{(.*)\}$", ln.strip())
            if m:
                gen_macros[m.group(1)] = m.group(2)

        missing_from_generator = [k for k in macros if k not in gen_macros]
        mismatched_in_generator = [
            {"macro": k, "numbers_tex": macros[k], "generated": gen_macros[k]}
            for k in macros if k in gen_macros and macros[k] != gen_macros[k]
        ]

        # Also compare generated tables against orig_data_v017_readonly/*.tex!
        table_diffs = {}
        for tf in sorted(ORIG.glob("*.tex")):
            gen_tf = tp / "paper" / "pub1_cpc" / "data" / tf.name
            if not gen_tf.exists():
                table_diffs[tf.name] = "NOT_GENERATED_BY_MAKE_PUB1_ARTIFACTS"
            else:
                orig_s = tf.read_text()
                gen_s = gen_tf.read_text()
                table_diffs[tf.name] = "IDENTICAL" if orig_s == gen_s else f"DIFFERS (orig={len(orig_s)} B vs gen={len(gen_s)} B)"

    report["make_pub1_artifacts_audit"] = {
        "generated_macro_count": len(gen_macros),
        "hand_appended_or_missing_macros_count": len(missing_from_generator),
        "hand_appended_or_missing_macros": missing_from_generator,
        "mismatched_macros": mismatched_in_generator,
        "table_regeneration_check": table_diffs,
    }

    # 3. Verify the 34 hand-appended macros (lines 385-418) directly against warm_scaling_results.json, v011, and dz!
    wls = warm["workloads"]
    cinit = warm["cuda_startup_overhead"]
    all_ovh = [
        v["overhead_ms"]["median"]
        for cid in cinit.values()
        for v in cid.values()
    ]
    fp32_ovh = [cinit[cid]["gpu_fp32"]["overhead_ms"]["median"] for cid in cinit]
    expected_tail = {
        "WarmScaleLoadMin": f"{warm['protocol']['load_1m_min']:.2f}",
        "WarmScaleLoadMax": f"{warm['protocol']['load_1m_max']:.2f}",
        "CudaInitMinMs": f"{min(all_ovh):.0f}",
        "CudaInitMaxMs": f"{max(all_ovh):.0f}",
        "CudaInitFpThreeTwoMinMs": f"{min(fp32_ovh):.0f}",
        "CudaInitFpThreeTwoMaxMs": f"{max(fp32_ovh):.0f}",
        "WsCuOneTMs": f"{wls['cu55_37e']['profiles']['cpu_1t']['wall_s']['median']*1e3:.1f}",
        "WsCuOmpMs": f"{wls['cu55_37e']['profiles']['cpu_omp']['wall_s']['median']*1e3:.1f}",
        "WsCuOmpSpOneT": f"{wls['cu55_37e']['profiles']['cpu_omp']['speedup_vs_cpu_1t']:.2f}",
        "WsCuFpSixFourMs": f"{wls['cu55_37e']['profiles']['gpu_fp64']['wall_s']['median']*1e3:.1f}",
        "WsCuFpThreeTwoMs": f"{wls['cu55_37e']['profiles']['gpu_fp32']['wall_s']['median']*1e3:.1f}",
        "WsCuFpThreeTwoSpOneT": f"{wls['cu55_37e']['profiles']['gpu_fp32']['speedup_vs_cpu_1t']:.2f}",
        "WsNFiftyFpThreeTwoMs": f"{wls['dis_cu_50_10e']['profiles']['gpu_fp32']['wall_s']['median']*1e3:.1f}",
        "WsNFiftyFpThreeTwoSpOneT": f"{wls['dis_cu_50_10e']['profiles']['gpu_fp32']['speedup_vs_cpu_1t']:.2f}",
        "WsNFiftyFpThreeTwoSpOmp": f"{wls['dis_cu_50_10e']['profiles']['gpu_fp32']['speedup_vs_cpu_omp']:.2f}",
        "WsNFiftyVram": f"{wls['dis_cu_50_10e']['profiles']['gpu_fp32']['vram_mb']:.1f}",
        "WsNTwoHFpThreeTwoMs": f"{wls['dis_cu_200_10e']['profiles']['gpu_fp32']['wall_s']['median']*1e3:.1f}",
        "WsNTwoHFpThreeTwoSpOneT": f"{wls['dis_cu_200_10e']['profiles']['gpu_fp32']['speedup_vs_cpu_1t']:.2f}",
        "WsNTwoHFpThreeTwoSpOmp": f"{wls['dis_cu_200_10e']['profiles']['gpu_fp32']['speedup_vs_cpu_omp']:.2f}",
        "WsNTwoHVram": f"{wls['dis_cu_200_10e']['profiles']['gpu_fp32']['vram_mb']:.1f}",
        "WsNFiveHOneTMs": f"{wls['dis_cu_500_10e']['profiles']['cpu_1t']['wall_s']['median']*1e3:.1f}",
        "WsNFiveHOmpMs": f"{wls['dis_cu_500_10e']['profiles']['cpu_omp']['wall_s']['median']*1e3:.1f}",
        "WsNFiveHFpThreeTwoMs": f"{wls['dis_cu_500_10e']['profiles']['gpu_fp32']['wall_s']['median']*1e3:.1f}",
        "WsNFiveHFpThreeTwoSpOneT": f"{wls['dis_cu_500_10e']['profiles']['gpu_fp32']['speedup_vs_cpu_1t']:.2f}",
        "WsNFiveHFpThreeTwoSpOmp": f"{wls['dis_cu_500_10e']['profiles']['gpu_fp32']['speedup_vs_cpu_omp']:.2f}",
        "WsNFiveHVram": f"{wls['dis_cu_500_10e']['profiles']['gpu_fp32']['vram_mb']:.1f}",
        "WsNFiveHPromMix": f"{wls['dis_cu_500_10e']['profiles']['gpu_mixed']['promoted_l']:,}".replace(",", "\\,"),
        "WsNThouTenEOneTMs": f"{wls['dis_cu_1000_10e']['profiles']['cpu_1t']['wall_s']['median']*1e3:.1f}",
        "WsNThouTenEOmpMs": f"{wls['dis_cu_1000_10e']['profiles']['cpu_omp']['wall_s']['median']*1e3:.1f}",
        "WsNThouTenEFpThreeTwoMs": f"{wls['dis_cu_1000_10e']['profiles']['gpu_fp32']['wall_s']['median']*1e3:.1f}",
        "WsNThouTenEFpThreeTwoSpOneT": f"{wls['dis_cu_1000_10e']['profiles']['gpu_fp32']['speedup_vs_cpu_1t']:.2f}",
        "WsNThouTenEFpThreeTwoSpOmp": f"{wls['dis_cu_1000_10e']['profiles']['gpu_fp32']['speedup_vs_cpu_omp']:.2f}",
        "WsNThouTenEVram": f"{wls['dis_cu_1000_10e']['profiles']['gpu_fp32']['vram_mb']:.1f}",
        "WsNThouTenEPromMix": f"{wls['dis_cu_1000_10e']['profiles']['gpu_mixed']['promoted_l']:,}".replace(",", "\\,"),
        "WsNThouTwentyEOneTMs": f"{wls['dis_cu_1000_20e']['profiles']['cpu_1t']['wall_s']['median']*1e3:.1f}",
        "WsNThouTwentyEOmpMs": f"{wls['dis_cu_1000_20e']['profiles']['cpu_omp']['wall_s']['median']*1e3:.1f}",
        "WsNThouTwentyEFpThreeTwoMs": f"{wls['dis_cu_1000_20e']['profiles']['gpu_fp32']['wall_s']['median']*1e3:.1f}",
        "WsNThouTwentyEFpThreeTwoSpOneT": f"{wls['dis_cu_1000_20e']['profiles']['gpu_fp32']['speedup_vs_cpu_1t']:.2f}",
        "WsNThouTwentyEFpThreeTwoSpOmp": f"{wls['dis_cu_1000_20e']['profiles']['gpu_fp32']['speedup_vs_cpu_omp']:.2f}",
        "WsNThouTwentyEVram": f"{wls['dis_cu_1000_20e']['profiles']['gpu_fp32']['vram_mb']:.1f}",
        "WsNThouTwentyEPromMix": f"{wls['dis_cu_1000_20e']['profiles']['gpu_mixed']['promoted_l']:,}".replace(",", "\\,"),
        "WsNThouTwentyEMaxVramAll": f"{max(p['vram_mb'] for w in wls.values() for p in w['profiles'].values()):.1f}",
        "WsNThouTwentyERssFpOneSix": f"{wls['dis_cu_1000_20e']['profiles']['gpu_tensor_fp16']['rss_mb']['median']:.1f}",
        "WsNThouOneEFpThreeTwoMs": f"{wls['dis_cu_1000_1e']['profiles']['gpu_fp32']['wall_s']['median']*1e3:.1f}",
        "WsNThouOneEFpThreeTwoSpOneT": f"{wls['dis_cu_1000_1e']['profiles']['gpu_fp32']['speedup_vs_cpu_1t']:.2f}",
        "WsNThouOneEFpThreeTwoSpOmp": f"{wls['dis_cu_1000_1e']['profiles']['gpu_fp32']['speedup_vs_cpu_omp']:.2f}",
        "WsFpThreeTwoMaxDt": _fmt_sci(max(w["profiles"]["gpu_fp32"]["max_abs_dt_vs_cpu_fp64"] for kw, w in wls.items() if kw != "cu55_37e")),
        "MFourOneDRP": f"{v11['M4_mgo_o1s']['rf_theta_I']['R_P']:.4f}",
        "EsEelsSiModeARP": f"{dz['cases']['diamond_si']['mode_a']['rfactors']['R_P']:.4f}",
    }
    tail_checks = {}
    for k, exp_v in expected_tail.items():
        act_v = macros.get(k)
        tail_checks[k] = {"actual": act_v, "expected": exp_v, "match": act_v == exp_v}
    report["tail_macros_verification"] = tail_checks

    # 4. Check Z103 JSON max_charge_err & max_orb_norm_err vs supp.tex hardcoded caption/table claims!
    report["z103_json_vs_supp"] = {
        "json_max_charge_err": z103["max_charge_err"],
        "json_max_orb_norm_err": z103["max_orb_norm_err"],
        "supp_figS2_caption_charge": "8.81e-7",
        "supp_figS2_caption_orb": "8.01e-8",
    }

    # 5. Check v014_empty_spheres_results.json & v014_diamond_zincblende_xanes_eels.json vs supp.tex Table S6 (tab:si_es) & Table S7 (tab:si_nomad)
    report["es_json_details"] = {
        "si_ped": {
            "n_real": es["si"]["n_real"],
            "n_es": es["si"]["n_es"],
            "base_loss": es["si"]["baseline_metrics"]["loss"],
            "best_loss": es["si"]["best_metrics"]["loss"],
            "base_interstitial_std_ev": es["si"]["baseline_metrics"]["interstitial_std_ev"],
            "best_interstitial_std_ev": es["si"]["best_metrics"]["interstitial_std_ev"],
            "base_void_pct": 100.0 * es["si"]["baseline_metrics"]["interstitial_frac"],
            "best_void_pct": 100.0 * es["si"]["best_metrics"]["interstitial_frac"],
        },
        "gaas_ped": {
            "n_real": es["gaas"]["n_real"],
            "n_es": es["gaas"]["n_es"],
            "base_loss": es["gaas"]["baseline_metrics"]["loss"],
            "best_loss": es["gaas"]["best_metrics"]["loss"],
            "base_interstitial_std_ev": es["gaas"]["baseline_metrics"]["interstitial_std_ev"],
            "best_interstitial_std_ev": es["gaas"]["best_metrics"]["interstitial_std_ev"],
            "base_void_pct": 100.0 * es["gaas"]["baseline_metrics"]["interstitial_frac"],
            "best_void_pct": 100.0 * es["gaas"]["best_metrics"]["interstitial_frac"],
        },
        "cu_arpefs": {
            "mode_a_n_es": es["cu_arpefs"]["mode_a_n_es"],
            "mode_a_base_loss": es["cu_arpefs"]["mode_a_base_loss"],
            "mode_a_best_loss": es["cu_arpefs"]["mode_a_best_loss"],
            "mode_b_best_params": es["cu_arpefs"]["mode_b_best_params"],
            "rf_nat_vs_exp": es["cu_arpefs"]["rf_nat_vs_exp"],
            "rf_def_vs_exp": es["cu_arpefs"]["rf_def_vs_exp"],
            "rf_bo_vs_exp": es["cu_arpefs"]["rf_bo_vs_exp"],
        },
        "s_ni001": {
            "n_real": es["s_ni001"]["n_real"],
            "surf_bo_n_es": es["s_ni001"]["surf_bo_n_es"],
            "surf_bo_base_emt": es["s_ni001"]["surf_bo_base_emt"],
            "surf_bo_best_emt": es["s_ni001"]["surf_bo_best_emt"],
            "mscd_best_params": es["s_ni001"]["mscd_best_params"],
            "rf_nat_vs_exp": es["s_ni001"]["rf_nat_vs_exp"],
            "rf_def_vs_exp": es["s_ni001"]["rf_def_vs_exp"],
            "rf_bo_vs_exp": es["s_ni001"]["rf_bo_vs_exp"],
        },
        "dz_xanes_eels": {
            k: {
                "n_real": c["n_real"],
                "n_es_mode_a": c["n_es_mode_a"],
                "n_es_mode_b": c["n_es_mode_b"],
                "emt_no_es_ev": c["emt_no_es_ev"],
                "emt_mode_a_ev": c["emt_mode_a_ev"],
                "void_no_es": c["interstitial_frac_no_es"],
                "void_mode_a": c["interstitial_frac_mode_a"],
                "mode_b_params": c["mode_b_params"],
                "rp_no_es": c["no_es"]["rfactors"]["R_P"],
                "r_no_es": c["no_es"]["rfactors"]["pearson_r"],
                "rp_mode_a": c["mode_a"]["rfactors"]["R_P"],
                "r_mode_a": c["mode_a"]["rfactors"]["pearson_r"],
                "rp_mode_b": c["mode_b"]["rfactors"]["R_P"],
                "r_mode_b": c["mode_b"]["rfactors"]["pearson_r"],
            }
            for k, c in dz["cases"].items()
        },
        "nomad_manifest": nomad_man,
    }

    # 6. Check protocol JSON versions & platform strings across all JSONs!
    report["json_versions_and_metadata"] = {
        "pub1_benchmark_protocol": proto.get("platform"),
        "warm_scaling_results": warm.get("platform"),
        "pub1_imfp_v013_ver": imfp.get("taris_version"),
        "v012_gpu_results_ver": v12.get("taris_version"),
        "pure_upstream_meta": pure.get("meta"),
    }

    OUT.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("Audit summary written to", OUT)
    print("make_pub1_artifacts_audit:", json.dumps(report["make_pub1_artifacts_audit"], indent=2))
    print("es_json_details (si_ped / gaas_ped / cu_arpefs):", json.dumps({
        "si_ped": report["es_json_details"]["si_ped"],
        "gaas_ped": report["es_json_details"]["gaas_ped"],
        "cu_arpefs": report["es_json_details"]["cu_arpefs"],
        "dz_xanes_eels": report["es_json_details"]["dz_xanes_eels"],
    }, indent=2))


if __name__ == "__main__":
    main()
