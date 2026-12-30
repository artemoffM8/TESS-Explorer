"""One row per system, comparing four timing-only criteria on the same data."""
from scoring import save
from sensitivity import results
from test20 import load


def main():
    orbits = {r["tic"]: r for r in load("orbits")}
    clock = load("timing")
    data = []
    for r in results("recheck21"):
        if r["count_in_family"] != "1":
            continue
        tic = r["tic"]
        o = orbits[tic]
        bins = [v for v in clock if v["tic"] == tic and v["secondary"] == "0"]
        improvement = float(r["held_gaia"]) < float(r["held_linear"])
        outputs = dict(
            tic=tic,
            gaia_dr4_id=o["source_id"],
            period_tdb_d=o["period_tdb_d"],
            n_primary=sum(int(v["n"]) for v in bins),
            n_bins=len(bins),
            n_sectors=len({v["sector"] for v in bins}),
            n_seasons=len({v["group"] for v in bins}),
            linear_fit_s=r["rms_linear"],
            orbit_fit_s=r["rms_gaia"],
            linear_held_s=r["held_linear"],
            orbit_held_s=r["held_gaia"],
            held_improves=int(improvement),
            phase_rotations=r["rotations"],
        )
        for field, column in (
            ("far_sine", "frac_far"),
            ("all_sine", "frac_all"),
            ("kepler_fit", "full_kepler_fraction"),
            ("kepler_held", "held_kepler_fraction"),
        ):
            outputs[field+"_fraction"] = r[column]
            outputs[field+"_passes"] = int(float(r[column]) <= .05)
            outputs[field+"_and_improves"] = int(improvement and float(r[column]) <= .05)
        assert outputs["far_sine_and_improves"] == int(r["both_pass"])
        data.append(outputs)

    assert len(data) == len({r["tic"] for r in data}) == 20
    assert sum(r["n_primary"] for r in data) == 3453
    save("results/timing20.csv", data)


if __name__ == "__main__":
    main()
