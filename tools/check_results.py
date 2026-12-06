"""Verify the reported comparisons from the released aggregate CSVs."""
import csv
from math import isclose
from pathlib import Path
from statistics import mean

RESULTS = Path(__file__).resolve().parents[1] / "results"


def rows(name):
    with (RESULTS / name).open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    per_date = rows("per_date.csv")
    date_errors = {}
    expected = {"ridge": 1.208, "idw": 1.210, "rf_full": 1.250, "rf_no_idw": 1.280}
    summary = rows("model_summary.csv")
    require({r["model"] for r in summary} == set(expected), "Unexpected model set")
    for model in summary:
        name = model["model"]
        daily = [row for row in per_date if row["model"] == name]
        errors = {row["date"]: float(row["mae_c"]) for row in daily}
        date_errors[name] = errors
        require(len(daily) == len(errors) == 4, f"{name}: expected four distinct dates")
        require(sum(int(row["gaps"]) for row in daily) == 94, f"{name}: gap count")
        require(sum(int(row["targets"]) for row in daily) == 21008, f"{name}: target count")
        require(all(int(row["predicted"]) == int(row["common_pixels"]) == int(row["targets"])
                    for row in daily), f"{name}: coverage")
        mae = mean(errors.values())
        require(isclose(mae, float(model["mae_c"]), abs_tol=1e-10), f"{name}: MAE differs")
        require(round(mae, 3) == expected[name], f"{name}: headline MAE differs")
        print(f"{name:10s} {mae:.3f} degrees C")
    baseline = date_errors["idw"]
    require(all(errors.keys() == baseline.keys() for errors in date_errors.values()), "Dates differ")
    require(sum(date_errors["ridge"][d] < err for d, err in baseline.items()) == 2
            and sum(date_errors["ridge"][d] > err for d, err in baseline.items()) == 2,
            "Ridge and IDW should each win twice")
    require(all(baseline[d] < date_errors["rf_full"][d] < date_errors["rf_no_idw"][d]
                for d in baseline), "Forest comparisons differ")
    print("Verified four dates, 94 gaps, 21,008 targets and the paired comparisons.")


if __name__ == "__main__":
    main()
