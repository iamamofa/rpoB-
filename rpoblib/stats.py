"""Non-parametric statistics for MIC comparisons.

MIC values are doubling-dilution, right/left censored and strongly
non-normal, so the study uses Kruskal-Wallis followed by Dunn's post-hoc test.
Both are implemented here with a SciPy fast path and an exact-enough pure
NumPy fallback, because the figure scripts must run on a machine that has only
the base scientific stack.

Everything is tie-corrected.  MIC data from doubling dilutions is almost
entirely ties, and the uncorrected Kruskal-Wallis statistic is badly
anti-conservative on such data.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
import itertools
import math
from typing import Mapping, Sequence

import numpy as np

__all__ = [
    "DunnResult",
    "KruskalResult",
    "cliffs_delta",
    "dunn_test",
    "format_p",
    "kruskal_wallis",
    "rank_biserial",
]

try:  # pragma: no cover - exercised implicitly by whichever path is installed
    from scipy import stats as _scipy_stats
except ImportError:  # pragma: no cover
    _scipy_stats = None


@dataclass(frozen=True, slots=True)
class KruskalResult:
    statistic: float
    pvalue: float
    dof: int
    n_total: int
    groups: tuple[str, ...]
    epsilon_squared: float
    tie_corrected: bool
    backend: str

    def as_dict(self) -> dict:
        return asdict(self) | {"groups": list(self.groups)}

    def describe(self) -> str:
        return (
            f"Kruskal-Wallis H({self.dof}) = {self.statistic:.2f}, "
            f"{format_p(self.pvalue)}, n = {self.n_total}, "
            f"epsilon^2 = {self.epsilon_squared:.3f}"
        )


@dataclass(frozen=True, slots=True)
class DunnResult:
    group_a: str
    group_b: str
    z: float
    pvalue_raw: float
    pvalue_adjusted: float
    method: str
    n_a: int
    n_b: int
    median_a: float
    median_b: float
    cliffs_delta: float

    def as_dict(self) -> dict:
        return asdict(self)


def _rankdata(values: np.ndarray) -> np.ndarray:
    """Average ranks, matching scipy.stats.rankdata(method='average')."""
    order = np.argsort(values, kind="mergesort")
    ranks = np.empty(len(values), dtype=float)
    sorted_values = values[order]
    i = 0
    while i < len(values):
        j = i
        while j + 1 < len(values) and sorted_values[j + 1] == sorted_values[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return ranks


def _tie_correction(ranks: np.ndarray) -> float:
    """1 - sum(t^3 - t) / (N^3 - N)."""
    n = len(ranks)
    if n < 2:
        return 1.0
    _, counts = np.unique(ranks, return_counts=True)
    ties = float(np.sum(counts**3 - counts))
    denominator = float(n**3 - n)
    if denominator == 0:
        return 1.0
    correction = 1.0 - ties / denominator
    return correction if correction > 0 else 1.0


def _chi2_sf(x: float, k: int) -> float:
    """Upper tail of the chi-square distribution (regularised gamma Q)."""
    if x <= 0:
        return 1.0
    if _scipy_stats is not None:
        return float(_scipy_stats.chi2.sf(x, k))
    a, z = k / 2.0, x / 2.0
    if z < a + 1.0:  # series for the lower regularised gamma P
        term = 1.0 / a
        total = term
        for n in range(1, 500):
            term *= z / (a + n)
            total += term
            if abs(term) < abs(total) * 1e-15:
                break
        return max(0.0, 1.0 - total * math.exp(-z + a * math.log(z) - math.lgamma(a)))
    # Lentz continued fraction for the upper regularised gamma Q
    tiny = 1e-300
    b, c, d = z + 1.0 - a, 1.0 / tiny, 1.0 / (z + 1.0 - a)
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return max(0.0, min(1.0, h * math.exp(-z + a * math.log(z) - math.lgamma(a))))


def _normal_sf(z: float) -> float:
    """Upper tail of the standard normal distribution."""
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def kruskal_wallis(groups: Mapping[str, Sequence[float]]) -> KruskalResult:
    """Tie-corrected Kruskal-Wallis test across two or more groups."""
    named = {k: np.asarray(v, dtype=float) for k, v in groups.items() if len(v) > 0}
    if len(named) < 2:
        raise ValueError(
            f"Kruskal-Wallis needs at least two non-empty groups; got {len(named)}"
        )
    singletons = [k for k, v in named.items() if len(v) < 2]
    if singletons:
        raise ValueError(
            f"Groups with fewer than two observations cannot be tested: {singletons}"
        )

    labels = tuple(named)
    pooled = np.concatenate([named[k] for k in labels])
    n = len(pooled)
    ranks = _rankdata(pooled)
    correction = _tie_correction(ranks)

    offset = 0
    statistic = 0.0
    for key in labels:
        size = len(named[key])
        rank_sum = float(np.sum(ranks[offset:offset + size]))
        statistic += rank_sum**2 / size
        offset += size
    statistic = 12.0 / (n * (n + 1)) * statistic - 3.0 * (n + 1)
    statistic /= correction

    dof = len(labels) - 1
    pvalue = _chi2_sf(statistic, dof)
    backend = "scipy" if _scipy_stats is not None else "numpy"

    # epsilon-squared effect size for rank ANOVA: H / ((n^2 - 1)/(n + 1))
    epsilon_squared = float(statistic * (n + 1) / (n**2 - 1)) if n > 1 else float("nan")

    return KruskalResult(
        statistic=float(statistic),
        pvalue=float(pvalue),
        dof=dof,
        n_total=n,
        groups=labels,
        epsilon_squared=epsilon_squared,
        tie_corrected=True,
        backend=backend,
    )


def _adjust(pvalues: Sequence[float], method: str) -> list[float]:
    p = np.asarray(pvalues, dtype=float)
    m = len(p)
    if m == 0:
        return []
    method = method.lower()
    if method in ("none", "raw"):
        return [float(v) for v in p]
    if method == "bonferroni":
        return [float(min(1.0, v * m)) for v in p]
    if method in ("holm", "holm-bonferroni"):
        order = np.argsort(p)
        adjusted = np.empty(m, dtype=float)
        running = 0.0
        for rank, idx in enumerate(order):
            value = (m - rank) * p[idx]
            running = max(running, value)
            adjusted[idx] = min(1.0, running)
        return [float(v) for v in adjusted]
    if method in ("bh", "fdr", "benjamini-hochberg"):
        order = np.argsort(p)[::-1]
        adjusted = np.empty(m, dtype=float)
        running = 1.0
        for rank, idx in enumerate(order):
            value = p[idx] * m / (m - rank)
            running = min(running, value)
            adjusted[idx] = min(1.0, running)
        return [float(v) for v in adjusted]
    raise ValueError(f"Unknown p-value adjustment method: {method!r}")


def cliffs_delta(a: Sequence[float], b: Sequence[float]) -> float:
    """Cliff's delta: P(a > b) - P(a < b), in [-1, 1]."""
    xa, xb = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if xa.size == 0 or xb.size == 0:
        return float("nan")
    diff = xa[:, None] - xb[None, :]
    return float((np.sum(diff > 0) - np.sum(diff < 0)) / diff.size)


def rank_biserial(a: Sequence[float], b: Sequence[float]) -> float:
    """Rank-biserial correlation, equal in magnitude to Cliff's delta."""
    return cliffs_delta(a, b)


def dunn_test(
    groups: Mapping[str, Sequence[float]],
    *,
    method: str = "holm",
    order: Sequence[str] | None = None,
) -> list[DunnResult]:
    """Dunn's post-hoc test with tie correction and p-value adjustment.

    Dunn's test ranks the *pooled* sample once and compares mean ranks, which
    is why it is the correct follow-up to Kruskal-Wallis; running pairwise
    Mann-Whitney tests instead re-ranks within each pair and does not decompose
    the omnibus statistic.
    """
    named = {k: np.asarray(v, dtype=float) for k, v in groups.items() if len(v) > 0}
    if len(named) < 2:
        raise ValueError("Dunn's test needs at least two non-empty groups")

    labels = list(order) if order else list(named)
    missing = [k for k in labels if k not in named]
    if missing:
        raise ValueError(f"Requested groups are absent or empty: {missing}")

    pooled = np.concatenate([named[k] for k in labels])
    n = len(pooled)
    ranks = _rankdata(pooled)

    mean_ranks: dict[str, float] = {}
    offset = 0
    for key in labels:
        size = len(named[key])
        mean_ranks[key] = float(np.mean(ranks[offset:offset + size]))
        offset += size

    _, counts = np.unique(ranks, return_counts=True)
    ties = float(np.sum(counts**3 - counts))
    sigma_base = (n * (n + 1)) / 12.0 - ties / (12.0 * (n - 1))

    pairs = list(itertools.combinations(labels, 2))
    raw: list[float] = []
    zs: list[float] = []
    for a, b in pairs:
        na, nb = len(named[a]), len(named[b])
        se = math.sqrt(sigma_base * (1.0 / na + 1.0 / nb))
        z = (mean_ranks[a] - mean_ranks[b]) / se if se > 0 else 0.0
        zs.append(z)
        raw.append(2.0 * _normal_sf(abs(z)))

    adjusted = _adjust(raw, method)
    return [
        DunnResult(
            group_a=a,
            group_b=b,
            z=float(z),
            pvalue_raw=float(p),
            pvalue_adjusted=float(q),
            method=method,
            n_a=len(named[a]),
            n_b=len(named[b]),
            median_a=float(np.median(named[a])),
            median_b=float(np.median(named[b])),
            cliffs_delta=cliffs_delta(named[a], named[b]),
        )
        for (a, b), z, p, q in zip(pairs, zs, raw, adjusted)
    ]


def format_p(pvalue: float, *, threshold: float = 0.001) -> str:
    """Render a p-value the way journals expect."""
    if pvalue != pvalue:  # NaN
        return "p = n/a"
    if pvalue < threshold:
        return f"p < {threshold:g}"
    if pvalue < 0.01:
        return f"p = {pvalue:.3f}"
    return f"p = {pvalue:.2f}"
