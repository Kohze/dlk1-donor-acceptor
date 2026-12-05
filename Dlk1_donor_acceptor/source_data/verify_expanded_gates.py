"""Estimate common odds ratios and central exact intervals within untreated single-cell libraries."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import softmax
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parent


def conditional(counts):
    null = np.array([1.0])
    offset = observed = informative = 0
    for a, b, c, d in counts:
        if min(a + b, c + d, a + c, b + d) == 0:
            continue
        total, row, column = a + b + c + d, a + b, a + c
        lo, hi = max(0, row + column - total), min(row, column)
        marginal = hypergeom.pmf(np.arange(lo, hi + 1), total, column, row)
        null = np.convolve(null, marginal)
        offset += lo
        observed += a
        informative += 1
    assert np.isclose(null.sum(), 1)
    index = np.arange(len(null))
    z = observed - offset
    def weights(log_odds):
        return softmax(np.log(null) + index * log_odds)
    def solve(func):
        return np.exp(brentq(func, -25, 25))
    return (informative, solve(lambda v: weights(v) @ index - z),
            solve(lambda v: weights(v)[z:].sum() - .025),
            solve(lambda v: weights(v)[:z + 1].sum() - .025))


if __name__ == "__main__":
    cells = pd.read_table(ROOT / "fetal_sorted_liver_counts.tsv", keep_default_na=False)
    cells = cells[(cells.platform == "GPL17021") & cells.treatment.str.casefold().eq("na")
                  & cells["culture time"].str.casefold().eq("na")]
    assert cells.geo_accession.is_unique
    expected = {"P1 gate, DLK+": (251, 65, 48, 3.81, 1.13),
                "P2 gate, EpCAM+": (196, 45, 29, 3.07, 1.87),
                "both": (447, 110, 77, 3.47, 1.33)}
    for gate in ["P1 gate, DLK+", "P2 gate, EpCAM+", "both"]:
        sub = cells[cells.sorting.isin(["P1 gate, DLK+", "P2 gate, EpCAM+"])]
        if gate != "both":
            sub = sub[sub.sorting == gate]
        far = np.column_stack((sub.D + sub.D2, sub.D_042 + sub.D_045,
                               sub.C + sub.C2, sub.C_042 + sub.C_045))
        within = sub[["D2", "D", "C2", "C"]].to_numpy()
        pair, last = conditional(far), conditional(within)
        assert (len(sub), pair[0], last[0], round(pair[1], 2), round(last[1], 2)) == expected[gate]
        print(gate, len(sub), "far versus near", pair, "last within far", last)
