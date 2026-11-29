"""D6': retrieval of known drug-target pairs held out from training.

This is the product's quality claim, and the design document is explicit about
what it is *not*: recovering a drug's known target does not show the drug
works in a new disease. The claim is **retrieval of annotated positives**, and
three things are fixed in advance because the metric means whatever the pool
means.

**The pool is filtered.** For a held-out positive (drug, target), the drug is
scored against every target in the dataset *except its own other known
targets*. Leaving those in would let a drug's remaining training targets
outrank the held-out one -- which is not a mistake by the model and would
deflate the metric for a reason that has nothing to do with retrieval. This is
the standard filtered protocol in link prediction, and it is the stricter
choice in the one way that matters: it cannot inflate the score, because
removing competitors that the model ranks *below* the positive changes
nothing, while removing ones it ranks above would have been the inflating
move only if those were the right answer -- and they are known, so the user
would never be shown them as a hypothesis.

**Ties take the mean rank.** A model that predicts the same number for every
target ties everything, and the mean rank then lands exactly on the random
expectation `(N+1)/2`. Taking the best rank among ties would hand a constant
predictor rank 1; taking the worst would hand it rank N. Neither is what a
constant predictor deserves, and this project has already measured that the
constant predictor is hard to beat (K59), so the treatment of ties is not a
detail here.

**"Recall@1%", never "enrichment".** There are no true inactives in the data:
an unmeasured pair is unknown, not negative. The word "enrichment" implies the
rest of the pool is negative and makes the number look stronger than it is
(K52). Every metric here measures only how well *annotated positives* are
recovered.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class RetrievalMetrics:
    """Retrieval quality over a set of single-positive queries."""

    n_queries: int
    recall_at_1pct: float
    mrr: float
    ndcg_at_20: float
    median_rank: float
    median_pool: float

    def as_dict(self) -> dict[str, float]:
        return {
            "n_queries": float(self.n_queries),
            "recall_at_1pct": self.recall_at_1pct,
            "mrr": self.mrr,
            "ndcg_at_20": self.ndcg_at_20,
            "median_rank": self.median_rank,
            "median_pool": self.median_pool,
        }


def mean_rank(scores: np.ndarray, positive: int) -> float:
    """1-based rank of `positive` when scores are sorted high to low.

    Ties share the mean of the ranks they span, so a constant scorer lands on
    `(N+1)/2` -- the random expectation -- rather than on 1 or on N.
    """
    scores = np.asarray(scores, dtype=np.float64)
    value = scores[positive]
    above = int((scores > value).sum())
    tied = int((scores == value).sum())
    # Ranks above+1 .. above+tied are shared; their mean is the rank reported.
    return above + (tied + 1) / 2.0


def recall_at_percent(
    ranks: np.ndarray, pool_sizes: np.ndarray, percent: float = 1.0
) -> float:
    """Share of positives inside the top `percent` of their own pool.

    The cut is per query, because pools differ in size: a drug with many known
    targets has a smaller pool once they are filtered out. Rounded up, so a
    560-target pool at 1% means the top 6 and never the top 0.
    """
    ranks = np.asarray(ranks, dtype=np.float64)
    cut = np.ceil(np.asarray(pool_sizes, dtype=np.float64) * percent / 100.0)
    return float((ranks <= np.maximum(cut, 1.0)).mean())


def reciprocal_rank(ranks: np.ndarray) -> float:
    return float(np.mean(1.0 / np.asarray(ranks, dtype=np.float64)))


def ndcg_at_k(ranks: np.ndarray, k: int = 20) -> float:
    """NDCG with one relevant item per query.

    With a single positive the ideal DCG is 1, so the score is
    `1 / log2(rank + 1)` when the positive is inside the top `k` and 0
    otherwise. A fractional tied rank is used as it is -- it already expresses
    where the positive sits on average among its ties.
    """
    ranks = np.asarray(ranks, dtype=np.float64)
    gains = np.where(ranks <= k, 1.0 / np.log2(ranks + 1.0), 0.0)
    return float(gains.mean())


def summarise(ranks: np.ndarray, pool_sizes: np.ndarray) -> RetrievalMetrics:
    ranks = np.asarray(ranks, dtype=np.float64)
    pool_sizes = np.asarray(pool_sizes, dtype=np.float64)
    if ranks.size == 0:
        nan = float("nan")
        return RetrievalMetrics(0, nan, nan, nan, nan, nan)
    return RetrievalMetrics(
        n_queries=int(ranks.size),
        recall_at_1pct=recall_at_percent(ranks, pool_sizes, 1.0),
        mrr=reciprocal_rank(ranks),
        ndcg_at_20=ndcg_at_k(ranks, 20),
        median_rank=float(np.median(ranks)),
        median_pool=float(np.median(pool_sizes)),
    )


def random_expectation(pool_sizes: np.ndarray) -> RetrievalMetrics:
    """What a uniformly random ranking would score on the same queries.

    Computed rather than quoted: Recall@1% is not exactly 1% once the per-query
    cut is rounded up, and MRR for a random rank is the harmonic number over
    the pool size, which is far from 1/N.
    """
    pool_sizes = np.asarray(pool_sizes, dtype=np.float64)
    if pool_sizes.size == 0:
        nan = float("nan")
        return RetrievalMetrics(0, nan, nan, nan, nan, nan)

    recalls, mrrs, ndcgs = [], [], []
    for size in pool_sizes:
        n = int(size)
        ranks = np.arange(1, n + 1, dtype=np.float64)
        cut = max(np.ceil(n / 100.0), 1.0)
        recalls.append(float((ranks <= cut).mean()))
        mrrs.append(float(np.mean(1.0 / ranks)))
        ndcgs.append(
            float(np.mean(np.where(ranks <= 20, 1.0 / np.log2(ranks + 1.0), 0.0)))
        )
    return RetrievalMetrics(
        n_queries=int(pool_sizes.size),
        recall_at_1pct=float(np.mean(recalls)),
        mrr=float(np.mean(mrrs)),
        ndcg_at_20=float(np.mean(ndcgs)),
        median_rank=float(np.median((pool_sizes + 1) / 2.0)),
        median_pool=float(np.median(pool_sizes)),
    )


def hold_out_positives(
    pair_drug: np.ndarray,
    fraction: float,
    seed: int,
    min_remaining_per_drug: int = 1,
) -> np.ndarray:
    """Pick positives to remove from training, keeping each drug in training.

    A drug whose every known target were held out would leave the model with no
    reason to have learnt anything about it, and the query would then measure
    cold-start behaviour rather than retrieval. So each drug keeps at least
    `min_remaining_per_drug` of its targets, and a drug with only that many is
    never drawn from.
    """
    rng = np.random.default_rng(seed)
    chosen: list[int] = []
    for drug in np.unique(pair_drug):
        rows = np.flatnonzero(pair_drug == drug)
        n_holdable = len(rows) - min_remaining_per_drug
        if n_holdable < 1:
            continue
        wanted = min(n_holdable, max(1, int(round(len(rows) * fraction))))
        chosen.extend(rng.choice(rows, size=wanted, replace=False).tolist())
    return np.sort(np.asarray(chosen, dtype=np.int64))


def novelty_bucket(similarity: float, edges: tuple[float, float]) -> str:
    """Which chemical-novelty bucket a maximum training similarity falls in.

    Edges are fixed in the config before the run; `0.4` is the same cutoff the
    R2/R4b splits and the chemical-novelty flag already use, so the buckets are
    not a new threshold invented for this table.
    """
    low, high = edges
    if similarity >= high:
        return f"tanıdık (≥{high})"
    if similarity >= low:
        return f"ilişkili ({low}–{high})"
    return f"yeni (<{low})"
