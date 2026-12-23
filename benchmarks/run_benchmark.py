"""Run out-of-sample benchmark without fixed seed; log master entropy."""
from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from huboak import (
    ALL_SCENARIOS,
    OAKQ,
    OAKS,
    SIMULATED_SCENARIOS,
    ad_stat,
    central_err,
    fit_bc,
    fit_orq,
    fit_shash,
    fit_yj,
    generate_scenario,
    roundtrip_rel_err,
    shapiro_p,
)


def main():
    parser = argparse.ArgumentParser(description="huboak Python benchmark runner")
    parser.add_argument("--reps", type=int, default=25)
    parser.add_argument("--m-test", type=int, default=200)
    parser.add_argument("--include-synthetic", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    scenarios = ALL_SCENARIOS if args.include_synthetic else SIMULATED_SCENARIOS
    ns = [100, 500]

    seed_seq = np.random.SeedSequence()
    master_entropy = seed_seq.entropy
    children = iter(seed_seq.spawn(len(scenarios) * len(ns) * args.reps))

    methods = {
        "YJ": fit_yj,
        "BoxCox": fit_bc,
        "ORQ": fit_orq,
        "SHASH": fit_shash,
        "OAK-Q (f(0)=0)": lambda tr: OAKQ(tr, star=False),
        "OAK-Q* (1+f)": lambda tr: OAKQ(tr, star=True),
        "OAK-S (K=9)": lambda tr: OAKS(tr),
    }

    rows = []
    rt_rows = []
    t0 = time.time()

    for sc in scenarios:
        for n in ns:
            for rep in range(args.reps):
                rng = np.random.default_rng(next(children))
                tr = generate_scenario(sc, n, rng)
                te = generate_scenario(sc, args.m_test, rng)

                for mname, fit_fn in methods.items():
                    try:
                        tfm = fit_fn(tr)
                        z = np.asarray(tfm(te), dtype=float)
                        if not np.all(np.isfinite(z)):
                            raise ValueError("nonfinite output")
                        rows.append(
                            (
                                master_entropy,
                                sc,
                                n,
                                rep,
                                mname,
                                central_err(z),
                                ad_stat(z),
                                shapiro_p(z),
                                0,
                            )
                        )
                    except Exception:
                        rows.append(
                            (
                                master_entropy,
                                sc,
                                n,
                                rep,
                                mname,
                                np.nan,
                                np.nan,
                                np.nan,
                                1,
                            )
                        )

                for star in (False, True):
                    q = OAKQ(tr, star=star)
                    xs = te[: min(50, len(te))]
                    back = q.inverse(q(xs))
                    rt_rows.append((master_entropy, sc, n, rep, star, roundtrip_rel_err(xs, back)))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    df_res = pd.DataFrame(
        rows,
        columns=["entropy", "cenario", "n", "rep", "metodo", "erro_central", "AD", "shapiro_p", "falha"],
    )
    df_rt = pd.DataFrame(
        rt_rows,
        columns=["entropy", "cenario", "n", "rep", "star", "erro_rel_max_ida_volta"],
    )
    df_res.to_csv(args.out_dir / "resultados_simulacao.csv", index=False)
    df_rt.to_csv(args.out_dir / "ida_volta_oakq.csv", index=False)
    print(f"entropy={master_entropy} elapsed={time.time() - t0:.2f}s rows={len(df_res)}")


if __name__ == "__main__":
    main()
